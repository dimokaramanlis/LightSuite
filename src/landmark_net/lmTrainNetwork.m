function model = lmTrainNetwork(datasetdir, outdir, varargin)
%LMTRAINNETWORK Train the landmark heatmap network on slices of a dataset.
%
%   MODEL = LMTRAINNETWORK(DATASETDIR, OUTDIR) trains the 2D network of
%   LMBUILDNETWORK on the training volumes written by LMBUILDDATASET and saves
%   the result as OUTDIR/landmark_net.mat (variable 'model'). MODEL.net is the
%   dlnetwork; LMDETECTLANDMARKS applies it to images and volumes.
%
%   What it learns
%     For every pixel of a slice, how likely a user is to place a landmark
%     there. Users place landmarks on slices, so the network is trained on
%     slices: planes cut from the volumes along the three atlas planes
%     (coronal, horizontal, sagittal), which are the views the control point
%     GUI shows.
%
%   How the labels are used
%     One user's landmarks are a small sample of the places that make a good
%     landmark: a brain gets a few hundred clicks, and the next user clicks
%     the same structures at other points. Trained on a sample's own clicks
%     alone, a network sees almost every good landmark site labelled as
%     background and learns little beyond "edges". So the target is built
%     from all users:
%       - a sample's own landmarks are full positives, a Gaussian a few voxels
%         wide around each (a click stands for the piece of edge it sits on);
%       - the landmarks of all other users, carried into the sample through
%         the atlas, form a density underneath (see 'WeakAmplitude'). Where
%         many users mark a structure the target is high, where one did it
%         is low. This is what teaches the network which structures count;
%       - on the atlas volumes that density is known exactly and is the
%         whole target;
%       - right around other users' landmarks nothing counts as a negative.
%     A landmark that lies a little off the plane of a slice contributes the
%     value its Gaussian has in the plane, so the target of a slice is the
%     cut through the 3D target.
%
%   Sections
%     A 'section' sample (a sectioned brain, see LMBUILDDATASET) is a stack of
%     unrelated physical sections, not a volume: a slice of it is always one
%     whole page, never a plane through several. Its own landmarks are on
%     the page; the other users' landmarks were put on the nearest section
%     with their distance dz to its plane, and are rendered with the value
%     their Gaussian has at that distance, as for a volume. The page is
%     turned into atlas coronal orientation with the section's own rotation
%     (secA) and augmented in its plane only: mirror, rotation, zoom,
%     stretch (a section cannot be tilted after the fact).
%
%   Augmentation, applied to every slice
%     geometry   every slice is cut in atlas orientation, using the rotation
%                of the sample's own registration (see LMSAMPLEORIENTATION),
%                so the network always sees anatomy the same way round. On
%                top of that: a left-right mirror for brains, a rotation of
%                up to 'MaxRotation' degrees about a random axis (which both
%                turns the slice in its plane and tilts the plane; samples
%                are never mounted or cut exactly straight), an overall zoom
%                and a small independent stretch per axis. Landmarks go
%                through the same transform exactly.
%     intensity  gain, gamma, a smooth multiplicative shading field, additive
%                noise and, for a quarter of the slices, a slight blur.
%
%   Name-value options
%     'PatchSize'     side of the square slices in voxels, divisible by 32
%                     (default 384, large enough to hold most of a section)
%     'BatchSize'     slices per iteration (default 8)
%     'Iterations'    training iterations (default 6000)
%     'LearnRate'     peak learning rate; 200 warm-up iterations, then a
%                     cosine decay to 1% of the peak (default 3e-4)
%     'Pretrained'    start the encoder from ImageNet weights if they are
%                     installed (default true)
%     'Sigma'         width of the Gaussian around a sample's own landmarks,
%                     voxels (default 2.5)
%     'PosWeight'     weight of the positive term of the loss (default 3)
%     'IgnoreRadius'  voxels; [brain cord] (default [6 4]); sections use
%                     the brain value
%     'PosFraction'   fraction of slices that pass through a landmark, the
%                     rest pass through random tissue (default 0.6)
%     'KindWeights'   how often each kind of volume is drawn:
%                     [brain brainatlas cord cordatlas section] (default
%                     [.6 .22 .13 .05 .15]); kinds absent from the dataset
%                     are dropped and the rest renormalized, so without
%                     section samples the default draws exactly as the
%                     earlier [.6 .22 .13 .05]. A 4-element vector is
%                     accepted and means no sections.
%     'MaxRotation'   degrees (default 25)
%     'ZoomRange'     [min max] zoom (default [0.8 1.25])
%     'WeakAmplitude' what one landmark of ANOTHER user adds to the target of
%                     a sample (default 0.1). Those landmarks are carried into
%                     the sample through the atlas (the 'ignore' points of
%                     LMBUILDDATASET) and rendered as a density: Gaussians of
%                     this height, summed and capped at 1, so the target
%                     says how many users mark a place. On the atlases, where
%                     all users' landmarks are known exactly, this density is
%                     the whole target. 0 switches it off: other users'
%                     landmarks then merely do not count as negatives.
%     'WeakSigma'     width of those Gaussians, voxels (default 4.5, about
%                     the accuracy of carrying a landmark over)
%     'ValEvery'      iterations between validation passes (default 250)
%     'Seed'          random seed (default 1)
%     'Resume'        continue from OUTDIR/checkpoint.mat if present (default true)
%
%   See also LMBUILDDATASET, LMBUILDNETWORK, LMMAKEPATCH, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'PatchSize', 384, @(x) isscalar(x) && mod(x, 32) == 0);
addParameter(ip, 'BatchSize', 8, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'Iterations', 6000, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'LearnRate', 3e-4, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Pretrained', true, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'Sigma', 2.5, @isscalar);
addParameter(ip, 'PosWeight', 3, @(x) isscalar(x) && x > 0);
addParameter(ip, 'IgnoreRadius', [6 4], @(x) numel(x) == 2);
addParameter(ip, 'PosFraction', 0.6, @isscalar);
addParameter(ip, 'KindWeights', [0.6 0.22 0.13 0.05 0.15], @(x) any(numel(x) == [4 5]));
addParameter(ip, 'MaxRotation', 25, @isscalar);
addParameter(ip, 'ZoomRange', [0.8 1.25], @(x) numel(x) == 2);
addParameter(ip, 'WeakAmplitude', 0.1, @(x) isscalar(x) && x >= 0 && x <= 1);
addParameter(ip, 'WeakSigma', 4.5, @(x) isscalar(x) && x > 0);
addParameter(ip, 'ValEvery', 250, @isscalar);
addParameter(ip, 'Seed', 1, @isscalar);
addParameter(ip, 'Resume', true, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;

if ~exist(outdir, 'dir')
    mkdir(outdir);
end
P     = opt.PatchSize;
kinds = {'brain', 'brainatlas', 'cord', 'cordatlas', 'section'};
if numel(opt.KindWeights) == 4
    opt.KindWeights(5) = 0;
end
%==========================================================================
% data in memory
L     = load(fullfile(datasetdir, 'index.mat'));
index = L.index;
fprintf('Loading training volumes... '); tic;
itrain = find(strcmp(index.split, 'train'));
ival   = find(strcmp(index.split, 'val'));
Dtrain = loadVolumes(index(itrain, :), opt);
Dval   = loadVolumes(index(ival, :), opt);
fprintf('%d training, %d validation volumes, %.0f s.\n', numel(Dtrain), numel(Dval), toc);
if isempty(Dval)
    % no validation samples (click-level split): monitor on fixed slices of
    % every fifth training volume instead
    Dval = Dtrain(1:5:end);
end

% The density counts how many users marked a place, so its level depends on
% how many users there are. 'WeakAmplitude' is defined for the 31 brains the
% network was first developed on; with more or fewer users the amplitude is
% scaled so that "this fraction of users mark this" keeps the same target
% value. Brains and sectioned brains share the brain atlas, where each user
% counts twice (mirrored); cords have their own, unmirrored.
nref   = 31;
nbrain = nnz(ismember({Dtrain.kind}, {'brain', 'section'}));
ncord  = nnz(strcmp({Dtrain.kind}, 'cord'));
for ii = 1:numel(Dtrain)
    Dtrain(ii).weakscale = kindScale(Dtrain(ii).kind, nref, nbrain, ncord);
end
for ii = 1:numel(Dval)
    Dval(ii).weakscale = kindScale(Dval(ii).kind, nref, nbrain, ncord);
end
fprintf('Density scale: brains %.2f (%d users), cords %.1f (%d users).\n', ...
    kindScale('brain', nref, nbrain, ncord), nbrain, kindScale('cord', nref, nbrain, ncord), ncord);

kindid  = cellfun(@(k) find(strcmp(kinds, k)), {Dtrain.kind});
kw      = opt.KindWeights(:)';
kw(~ismember(1:5, kindid)) = 0;
kw      = kw / sum(kw);
%==========================================================================
% fixed validation slices: straight cuts, the three planes in turn, half
% through landmarks and half through random tissue
rs     = RandStream('mt19937ar', 'Seed', 12345);
nvalp  = 12 * numel(Dval);
valset = cell(nvalp, 1);
for k = 1:nvalp
    D   = Dval(mod(k - 1, numel(Dval)) + 1);
    if strcmp(D.kind, 'section')
        [X, T, W] = sectionPatch(D, P, opt, rs, mod(k, 2) == 0, false);
    else
        A   = D.R0 * planeFrame(mod(k - 1, 3) + 1);
        ctr = pickPlaneCentre(D, P, A, mod(k, 2) == 0, rs);
        [X, T, W] = lmMakePatch(D, ctr, A, [P P], patchArgs(D, opt));
    end
    valset{k} = {gather(X), gather(T), gather(W)};
end
%==========================================================================
[net, pretrained] = lmBuildNetwork('Pretrained', opt.Pretrained);
avgG  = []; avgSqG = [];
it0   = 0;
log   = struct('iter', [], 'loss', [], 'valiter', [], 'valloss', [], 'lr', []);
ckpt  = fullfile(outdir, 'checkpoint.mat');
if opt.Resume && exist(ckpt, 'file')
    C = load(ckpt);
    net = C.net; avgG = C.avgG; avgSqG = C.avgSqG; it0 = C.iter; log = C.log;
    fprintf('Resuming from iteration %d.\n', it0);
end
rs = RandStream('mt19937ar', 'Seed', opt.Seed + it0);
gpurng(opt.Seed + it0);
%==========================================================================
fprintf('Training for %d iterations, slices of %d, batch %d, encoder %s.\n', ...
    opt.Iterations, P, opt.BatchSize, ternary(pretrained, 'pretrained', 'from scratch'));
tstart  = tic;
runloss = NaN;
for it = it0 + 1:opt.Iterations
    X = zeros(P, P, 1, opt.BatchSize, 'single', 'gpuArray');
    T = X; W = X;
    for b = 1:opt.BatchSize
        kk   = find(rand(rs) <= cumsum(kw), 1);
        cand = find(kindid == kk);
        D    = Dtrain(cand(randi(rs, numel(cand))));
        if kk == 5
            [x, t, w] = sectionPatch(D, P, opt, rs, rand(rs) < opt.PosFraction, true);
        else
            A    = randomAffine(rs, opt, D) * planeFrame(randi(rs, 3));
            ctr  = pickPlaneCentre(D, P, A, rand(rs) < opt.PosFraction, rs);
            [x, t, w] = lmMakePatch(D, ctr, A, [P P], patchArgs(D, opt));
        end
        X(:, :, 1, b) = augmentIntensity(x, rs);
        T(:, :, 1, b) = t;
        W(:, :, 1, b) = w;
    end
    lr = learnRate(it, opt);
    [loss, grad, state] = dlfeval(@modelLoss, net, dlarray(X, 'SSCB'), T, W, opt.PosWeight);
    net.State = state;                       % running statistics of the batch normalization layers
    grad = clipGradients(grad, 5);
    [net, avgG, avgSqG] = adamupdate(net, grad, avgG, avgSqG, it, lr);

    loss = double(gather(extractdata(loss)));
    if isnan(runloss), runloss = loss; else, runloss = 0.98 * runloss + 0.02 * loss; end
    log.iter(end+1) = it; log.loss(end+1) = loss; log.lr(end+1) = lr;

    if mod(it, opt.ValEvery) == 0 || it == opt.Iterations
        vl = 0;
        for k = 1:nvalp
            v  = valset{k};
            vl = vl + double(gather(extractdata(valLoss(net, ...
                dlarray(gpuArray(v{1}), 'SSCB'), gpuArray(v{2}), gpuArray(v{3}), opt.PosWeight))));
        end
        vl = vl / max(nvalp, 1);
        log.valiter(end+1) = it; log.valloss(end+1) = vl;
        el = toc(tstart);
        fprintf('iter %5d  loss %.4f  val %.4f  lr %.2g  %.2f s/iter  ETA %.0f min\n', ...
            it, runloss, vl, lr, el / (it - it0), el / (it - it0) * (opt.Iterations - it) / 60);
    end
    if mod(it, 500) == 0
        iter = it; %#ok<NASGU>
        save(ckpt, 'net', 'avgG', 'avgSqG', 'iter', 'log', '-v7.3');
    end
end
%==========================================================================
model           = struct();
model.net       = net;
model.trainopts = opt;
model.pretrained = pretrained;
model.log       = log;
model.voxelsize_um = 20;
model.split     = struct('train', {index.name(itrain)}, 'val', {index.name(ival)}, ...
    'test', {index.name(strcmp(index.split, 'test'))});
model.detect    = struct('Threshold', NaN, 'MinE', NaN, 'MinDist', 4);
save(fullfile(outdir, 'landmark_net.mat'), 'model', '-v7.3');
fprintf('Saved %s.\n', fullfile(outdir, 'landmark_net.mat'));
end

%==========================================================================
function D = loadVolumes(tab, opt)
D = struct('name', {}, 'kind', {}, 'R0', {}, 'xq', {}, 'pos', {}, 'ign', {}, 'weak', {}, ...
    'weakscale', {}, 'centres', {}, 'ignradius', {}, 'tissueq', {}, 'secA', {});
for ii = 1:height(tab)
    S = load(tab.file{ii}, 'xq', 'snap', 'issnapped', 'pts', 'ignore');
    % landmarks held out for validation or testing (click-level split) are
    % neither positives nor negatives here
    istrain = true(size(S.pts, 1), 1);
    if ismember('clicksplit', who('-file', tab.file{ii}))
        O       = load(tab.file{ii}, 'clicksplit');
        istrain = O.clicksplit == 1;
    end
    use  = S.issnapped & istrain;       % positives: on an edge, and for training
    d = struct();
    d.name = tab.name{ii};
    d.kind = tab.kind{ii};
    d.R0   = eye(3);                    % atlas offset -> volume offset
    if ismember('R0', who('-file', tab.file{ii}))
        O    = load(tab.file{ii}, 'R0');
        d.R0 = O.R0;
    end
    d.secA = [];
    d.xq   = S.xq;
    d.weak = S.ignore;                  % other users' landmarks only
    if strcmp(d.kind, 'section')
        % [x y k dz]: pixel, section, distance from the section's plane
        O      = load(tab.file{ii}, 'secA');
        d.secA = O.secA;
        d.pos  = [S.snap(use, :), zeros(nnz(use), 1)];
        d.ign  = [S.ignore; S.pts(~use, :), zeros(nnz(~use), 1)];
    else
        d.pos  = S.snap(use, :);
        % landmarks with no edge in reach are left out of the loss altogether
        d.ign  = [S.ignore; S.pts(~use, :)];
    end
    d.weakscale = 1;                    % set per kind of sample once all are loaded
    d.centres = d.pos;                  % where landmark-centred slices are drawn
    if opt.WeakAmplitude > 0 && endsWith(d.kind, 'atlas')
        % an atlas holds the landmarks of all users at their exact place:
        % there the density is the whole target
        d.weak = d.pos;
        d.pos  = zeros(0, 3);
    end
    if startsWith(d.kind, 'brain') || strcmp(d.kind, 'section')
        d.ignradius = opt.IgnoreRadius(1);
    else
        d.ignradius = opt.IgnoreRadius(2);
    end
    d.tissueq = lmNetInput(0.3, 'quantize');
    D(end+1) = d; %#ok<AGROW>
end
end

%--------------------------------------------------------------------------
function [X, T, W] = sectionPatch(D, P, opt, rs, onlandmark, augment)
% a slice of a section sample: one page, in its own plane only. Through a
% landmark (offset within the page) or through a random tissue pixel.
Nsec = size(D.xq, 3);
if onlandmark && ~isempty(D.pos)
    j = randi(rs, size(D.pos, 1));
    k = D.pos(j, 3);
else
    k = randi(rs, Nsec);
end
A2 = D.secA(:, :, k);                       % atlas coronal [ML DV] -> section [x y]
if augment
    if rand(rs) < 0.5
        A2 = A2 * diag([-1 1]);             % mirror mediolateral
    end
    ang  = deg2rad(opt.MaxRotation) * (2 * rand(rs) - 1);
    zoom = exp(log(opt.ZoomRange(1)) + rand(rs) * log(opt.ZoomRange(2) / opt.ZoomRange(1)));
    A2   = A2 * [cos(ang) -sin(ang); sin(ang) cos(ang)] * diag(zoom * exp(0.06 * randn(rs, 1, 2)));
end
A = [A2 zeros(2, 1); 0 0 1];
if onlandmark && ~isempty(D.pos)
    off = (rand(rs, 1, 2) - 0.5) * (P / 2);
    ctr = [D.pos(j, 1:2) + off * A2', 1];
else
    page = D.xq(:, :, k);
    ctr  = [size(page, 2), size(page, 1)] / 2;
    for tries = 1:200
        c = [randi(rs, size(page, 2)) randi(rs, size(page, 1))];
        if page(c(2), c(1)) > D.tissueq
            ctr = double(c);
            break
        end
    end
    ctr = [ctr, 1];
end
% the page alone, with an empty page behind it (LMMAKEPATCH interpolates
% between two pages; the plane sits exactly on the first)
E = struct();
E.xq   = cat(3, D.xq(:, :, k), zeros(size(D.xq, [1 2]), 'like', D.xq));
E.pos  = onPage(D.pos, k);
E.ign  = onPage(D.ign, k);
E.weak = onPage(D.weak, k);
E.weakscale = D.weakscale;
[X, T, W] = lmMakePatch(E, ctr, A, [P P], patchArgs(D, opt));
end

function q = onPage(p, k)
% [x y k dz] rows of section k -> [x y 1+dz] on the page
if isempty(p)
    q = zeros(0, 3);
    return
end
s = p(:, 3) == k;
q = [p(s, 1:2), 1 + p(s, 4)];
end

%--------------------------------------------------------------------------
function s = kindScale(kind, nref, nbrain, ncord)
if startsWith(kind, 'cord')
    s = 2 * nref / max(ncord, 1);
else
    s = nref / max(nbrain, 1);
end
end

%--------------------------------------------------------------------------
function args = patchArgs(D, opt)
args = struct('Sigma', opt.Sigma, 'IgnoreRadius', D.ignradius, ...
    'WeakAmplitude', opt.WeakAmplitude, 'WeakSigma', opt.WeakSigma);
end

%--------------------------------------------------------------------------
function ctr = pickPlaneCentre(D, P, A, onlandmark, rs)
% centre of a slice. Through a landmark: offset within the plane (and by
% less than a voxel across it), so the plane passes through the landmark.
% Otherwise a random tissue voxel.
if onlandmark && ~isempty(D.centres)
    k   = randi(rs, size(D.centres, 1));
    off = [(rand(rs, 1, 2) - 0.5) * (P / 2), rand(rs) - 0.5];     % slice [x y normal]
    ctr = D.centres(k, :) + off * A';
    return
end
sz = size(D.xq);
for tries = 1:200
    c = [randi(rs, sz(2)) randi(rs, sz(1)) randi(rs, sz(3))];
    if D.xq(c(2), c(1), c(3)) > D.tissueq
        break
    end
end
ctr = double(c);
end

%--------------------------------------------------------------------------
function A = randomAffine(rs, opt, D)
% maps offsets in the atlas-oriented frame to volume offsets, [x y z]:
% atlas orientation (D.R0), mirrored left-right half the time for a brain,
% rotated by up to MaxRotation about a random axis, zoomed and stretched
Q = D.R0;
if startsWith(D.kind, 'brain') && rand(rs) < 0.5
    Q = Q * diag([1 1 -1]);                % atlas z is mediolateral; the brain is symmetric
end
ax  = randn(rs, 3, 1);  ax = ax / norm(ax);
ang = deg2rad(opt.MaxRotation) * (2 * rand(rs) - 1);
K   = [0 -ax(3) ax(2); ax(3) 0 -ax(1); -ax(2) ax(1) 0];
R   = eye(3) + sin(ang) * K + (1 - cos(ang)) * (K * K);
zoom = exp(log(opt.ZoomRange(1)) + rand(rs) * log(opt.ZoomRange(2) / opt.ZoomRange(1)));
S   = diag(zoom * exp(0.06 * randn(rs, 1, 3)));
A   = Q * R * S;
end

%--------------------------------------------------------------------------
function C = planeFrame(k)
% offsets of a slice, [x y z] = [col row normal], as offsets in the
% atlas-oriented volume when the slice is perpendicular to dimension k: its
% rows and columns run along the two remaining dimensions, in order, exactly
% like squeeze(vol(i, :, :)), squeeze(vol(:, i, :)) and vol(:, :, i). This is
% how LMPREDICTHEATMAP slices a volume, so training and use agree.
ab = setdiff(1:3, k);
Cd = zeros(3);                             % [row col normal] -> [dim1 dim2 dim3]
Cd(ab(1), 1) = 1;
Cd(ab(2), 2) = 1;
Cd(k, 3)     = 1;
X  = [0 1 0; 1 0 0; 0 0 1];
C  = X * Cd * X;
end

%--------------------------------------------------------------------------
function x = augmentIntensity(x, rs)
P    = size(x, 1);
gain = exp(log(0.7) + rand(rs) * log(1.4 / 0.7));
gam  = exp(log(0.7) + rand(rs) * log(1.5 / 0.7));
x    = gain * (x / 3).^gam * 3;
coarse = single(exp(0.2 * randn(rs, 4, 4)));             % smooth shading
x      = x .* gpuArray(imresize(coarse, [P P], 'bicubic'));
if rand(rs) < 0.25
    x = imgaussfilt(x, 0.5 + 0.7 * rand(rs));
end
x = x + (0.06 * rand(rs)) * randn(size(x), 'single', 'gpuArray');
x = max(x, 0);
end

%--------------------------------------------------------------------------
function lr = learnRate(it, opt)
warm = 200;
if it <= warm
    lr = opt.LearnRate * it / warm;
else
    f  = (it - warm) / max(opt.Iterations - warm, 1);
    lr = opt.LearnRate * (0.01 + 0.99 * 0.5 * (1 + cos(pi * f)));
end
end

%--------------------------------------------------------------------------
function [loss, grad, state] = modelLoss(net, X, T, W, wpos)
[Z, state] = forward(net, X);
loss = heatmapLoss(Z, T, W, wpos);
grad = dlgradient(loss, net.Learnables);
end

function loss = valLoss(net, X, T, W, wpos)
loss = heatmapLoss(predict(net, X), T, W, wpos);
end

function loss = heatmapLoss(Z, T, W, wpos)
% cross-entropy between the logits Z and the soft target T, per voxel:
%   wpos * T * -log(p)  +  W * (1 - T) * -log(1 - p)
% W is 0 where a voxel must not count as a negative.
Z    = stripdims(Z);
Z    = reshape(Z, size(T));
sp   = max(Z, 0) + log(1 + exp(-abs(Z)));          % softplus(Z) = -log(1 - p)
loss = mean(wpos * T .* (sp - Z) + W .* (1 - T) .* sp, 'all');
end

%--------------------------------------------------------------------------
function grad = clipGradients(grad, maxnorm)
n2 = 0;
for k = 1:height(grad)
    n2 = n2 + sum(grad.Value{k}.^2, 'all');
end
gn = sqrt(double(gather(extractdata(n2))));
if gn > maxnorm
    grad = dlupdate(@(g) g * (maxnorm / gn), grad);
end
end

%--------------------------------------------------------------------------
function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
