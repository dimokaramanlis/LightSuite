function model = lmTrainNetwork(datasetdir, outdir, varargin)
%LMTRAINNETWORK Train the landmark heatmap network on a dataset of volumes.
%
%   MODEL = LMTRAINNETWORK(DATASETDIR, OUTDIR) trains the network of
%   LMBUILDNETWORK on the training volumes written by LMBUILDDATASET and saves
%   the result as OUTDIR/landmark_net.mat (variable 'model'). MODEL.net is the
%   dlnetwork; LMDETECTLANDMARKS applies it.
%
%   What it learns
%     For every voxel, the probability that a user would put a landmark
%     there. The positives are the user landmarks after they have been moved
%     onto the nearest edge (LMSNAPTOEDGE); landmarks with no edge in reach
%     are neither positives nor negatives.
%
%   How the labels are used%     One user's landmarks are a small sample of the places that make a good%     landmark: a brain gets a few hundred clicks, and the next user clicks%     the same structures at other points. Trained on a sample's own clicks%     alone, a network sees almost every good landmark site labelled as%     background and learns little beyond "edges". So the target is built%     from all users:%       - a sample's own landmarks are full positives, a Gaussian a few voxels%         wide around each (a click stands for the piece of edge it sits on);%       - the landmarks of all other users, carried into the sample through%         the atlas, form a density underneath (see 'WeakAmplitude'). Where%         many users mark a structure the target is high, where one did it%         is low. This is what teaches the network which structures count;%       - on the atlas volumes that density is known exactly and is the%         whole target;%       - right around other users' landmarks nothing counts as a negative.
%
%   Augmentation, applied to every patch
%     geometry   every patch is cut in atlas orientation, using the rotation
%                of the sample's own registration (see LMSAMPLEORIENTATION),
%                so the network always sees anatomy the same way round. On
%                top of that: a left-right mirror for brains, a rotation of
%                up to 'MaxRotation' degrees about a random axis (samples are
%                never mounted exactly straight), an overall zoom and a small
%                independent stretch per axis. Landmarks go through the same
%                transform exactly.
%     intensity  gain, gamma, a smooth multiplicative shading field, additive
%                noise and, for a quarter of the patches, a slight blur.
%     extrusion  for a fraction 'ExtrudeFraction' of the patches, a single
%                plane is cut along one of the three atlas planes (coronal,
%                horizontal or sagittal, with the same rotations as any
%                patch) and repeated along the axis it is perpendicular to,
%                together with its target. This is what a 2D section looks
%                like when it is fed to the network (LMPREDICTHEATMAP repeats
%                it along the missing dimension), so the same weights serve
%                volumes and images.
%
%   Name-value options
%     'Downsample'    the network works on volumes reduced by this factor
%                     (default 2: 40 um voxels from 20 um volumes). Which
%                     structures are landmarks is a coarse property; a coarser
%                     grid gives every patch more anatomy and makes a pass
%                     over the data 8 times cheaper. The precision of the
%                     final points does not come from the network but from
%                     the edge map (LMEXTRACTPOINTS), which stays at 20 um.
%                     All sizes below are in network voxels.
%     'PatchSize'     patch edge in voxels, divisible by 16 (default 96)
%     'BatchSize'     patches per iteration (default 3)
%     'Iterations'    training iterations (default 8000)
%     'LearnRate'     peak learning rate; 200 warm-up iterations, then a
%                     cosine decay to 1% of the peak (default 1e-3)
%     'BaseFilters'   width of the network (default 24)
%     'Sigma'         width of the Gaussian around a sample's own landmarks
%                     (default 1.5)
%     'PosWeight'     weight of the positive term of the loss (default 3)
%     'IgnoreRadius'  [brain cord] (default [3 2])
%     'PosFraction'   fraction of patches centred near a landmark, the rest
%                     are centred on random tissue (default 0.6)
%     'KindWeights'   how often each kind of volume is drawn:
%                     [brain brainatlas cord cordatlas] (default [.6 .22 .13 .05])
%     'MaxRotation'   degrees (default 35)
%     'RandomOrientation'  ignore the atlas orientation and draw a random axis
%                     order and random flips for every patch instead (default
%                     false). A network trained this way needs no orientation
%                     at detection time, but learns far more slowly.
%     'ZoomRange'     [min max] zoom (default [0.8 1.25])
%     'ValEvery'      iterations between validation passes (default 250)
%     'Seed'          random seed (default 1)
%     'WeakAmplitude' what one landmark of ANOTHER user adds to the target of
%                     a sample (default 0.1). Those landmarks are carried into
%                     the sample through the atlas (the 'ignore' points of
%                     LMBUILDDATASET) and rendered as a density: Gaussians of
%                     this height, summed and capped at 1, so the target
%                     says how many users mark a place. On the atlases, where
%                     all users' landmarks are known exactly, this density is
%                     the whole target. 0 switches it off: other users'
%                     landmarks then merely do not count as negatives.
%     'WeakSigma'     width of those Gaussians, network voxels (default 2.5,
%                     about the accuracy of carrying a landmark over)
%     'Resume'        continue from OUTDIR/checkpoint.mat if present (default true)
%     'ExtrudeFraction' fraction of patches that are an extruded plane, see
%                     above (default 0: volumes only)
%
%   See also LMBUILDDATASET, LMBUILDNETWORK, LMMAKEPATCH, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'Downsample', 2, @(x) isscalar(x) && x >= 1 && x == round(x));
addParameter(ip, 'PatchSize', 96, @(x) isscalar(x) && mod(x, 16) == 0);
addParameter(ip, 'BatchSize', 3, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'Iterations', 8000, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'LearnRate', 1e-3, @(x) isscalar(x) && x > 0);
addParameter(ip, 'BaseFilters', 24, @isscalar);
addParameter(ip, 'Sigma', 1.5, @isscalar);
addParameter(ip, 'PosWeight', 3, @(x) isscalar(x) && x > 0);
addParameter(ip, 'IgnoreRadius', [3 2], @(x) numel(x) == 2);
addParameter(ip, 'PosFraction', 0.6, @isscalar);
addParameter(ip, 'KindWeights', [0.6 0.22 0.13 0.05], @(x) numel(x) == 4);
addParameter(ip, 'MaxRotation', 35, @isscalar);
addParameter(ip, 'RandomOrientation', false, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'ZoomRange', [0.8 1.25], @(x) numel(x) == 2);
addParameter(ip, 'ValEvery', 250, @isscalar);
addParameter(ip, 'Seed', 1, @isscalar);
addParameter(ip, 'WeakAmplitude', 0.1, @(x) isscalar(x) && x >= 0 && x <= 1);
addParameter(ip, 'WeakSigma', 2.5, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Resume', true, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'ExtrudeFraction', 0, @(x) isscalar(x) && x >= 0 && x <= 1);
parse(ip, varargin{:});
opt = ip.Results;

if ~exist(outdir, 'dir')
    mkdir(outdir);
end
P     = opt.PatchSize;
kinds = {'brain', 'brainatlas', 'cord', 'cordatlas'};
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

kindid  = cellfun(@(k) find(strcmp(kinds, k)), {Dtrain.kind});
kw      = opt.KindWeights(:)';
kw(~ismember(1:4, kindid)) = 0;
kw      = kw / sum(kw);
%==========================================================================
% fixed validation patches: plain crops, half on landmarks, half on tissue
rs     = RandStream('mt19937ar', 'Seed', 12345);
nvalp  = 6 * numel(Dval);
valset = cell(nvalp, 1);
for k = 1:nvalp
    D   = Dval(mod(k - 1, numel(Dval)) + 1);
    ctr = pickCentre(D, P, mod(k, 2) == 0, rs);
    ctr = round(ctr) + 0.5;              % even patch: this centre samples voxels exactly
    [X, T, W] = lmMakePatch(D, ctr, D.R0, P, 'Sigma', opt.Sigma, 'IgnoreRadius', D.ignradius, ...
        'WeakAmplitude', opt.WeakAmplitude, 'WeakSigma', opt.WeakSigma);
    valset{k} = {gather(X), gather(T), gather(W)};
end
%==========================================================================
net   = lmBuildNetwork('BaseFilters', opt.BaseFilters);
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
fprintf('Training for %d iterations, patch %d, batch %d.\n', opt.Iterations, P, opt.BatchSize);
tstart  = tic;
runloss = NaN;
for it = it0 + 1:opt.Iterations
    X = zeros(P, P, P, 1, opt.BatchSize, 'single', 'gpuArray');
    T = X; W = X;
    for b = 1:opt.BatchSize
        kk  = find(rand(rs) <= cumsum(kw), 1);
        cand = find(kindid == kk);
        D   = Dtrain(cand(randi(rs, numel(cand))));
        pargs = {'Sigma', opt.Sigma, 'IgnoreRadius', D.ignradius, ...
            'WeakAmplitude', opt.WeakAmplitude, 'WeakSigma', opt.WeakSigma};
        if opt.ExtrudeFraction > 0 && rand(rs) < opt.ExtrudeFraction
            % a plane repeated along one patch axis: what a 2D image looks like
            onlm = rand(rs) < opt.PosFraction;
            rep  = randi(rs, 3);                 % atlas dimension the plane is perpendicular to
            A    = randomAffine(rs, opt, D) * planeFrame(rep);
            ctr  = pickPlaneCentre(D, P, A, onlm, rs);
            [x, t, w] = lmMakePatch(D, ctr, A, [P P], pargs{:});
            x    = augmentIntensity(x, rs);
            x = extrudePlane(x, P, rep); t = extrudePlane(t, P, rep); w = extrudePlane(w, P, rep);
        else
            ctr = pickCentre(D, P, rand(rs) < opt.PosFraction, rs);
            A   = randomAffine(rs, opt, D);
            [x, t, w] = lmMakePatch(D, ctr, A, P, pargs{:});
            x   = augmentIntensity(x, rs);
        end
        X(:, :, :, 1, b) = x;
        T(:, :, :, 1, b) = t;
        W(:, :, :, 1, b) = w;
    end
    lr = learnRate(it, opt);
    [loss, grad] = dlfeval(@modelLoss, net, dlarray(X, 'SSSCB'), T, W, opt.PosWeight);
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
                dlarray(gpuArray(v{1}), 'SSSCB'), gpuArray(v{2}), gpuArray(v{3}), opt.PosWeight))));
        end
        vl = vl / max(nvalp, 1);
        log.valiter(end+1) = it; log.valloss(end+1) = vl;
        el = toc(tstart);
        fprintf('iter %5d  loss %.4f  val %.4f  lr %.2g  %.2f s/iter  ETA %.0f min\n', ...
            it, runloss, vl, lr, el / (it - it0), el / (it - it0) * (opt.Iterations - it) / 60);
    end
    if mod(it, 500) == 0
        iter = it; downsample = opt.Downsample; %#ok<NASGU>
        save(ckpt, 'net', 'avgG', 'avgSqG', 'iter', 'log', 'downsample', '-v7.3');
    end
end
%==========================================================================
model          = struct();
model.net      = net;
model.trainopts = opt;
model.log      = log;
model.voxelsize_um = 20;
model.downsample = opt.Downsample;
model.split    = struct('train', {index.name(itrain)}, 'val', {index.name(ival)}, ...
    'test', {index.name(strcmp(index.split, 'test'))});
model.detect   = struct('Threshold', NaN, 'MinE', NaN, 'MinDist', 4);
save(fullfile(outdir, 'landmark_net.mat'), 'model', '-v7.3');
fprintf('Saved %s.\n', fullfile(outdir, 'landmark_net.mat'));
end

%==========================================================================
function D = loadVolumes(tab, opt)
D = struct('name', {}, 'kind', {}, 'R0', {}, 'xq', {}, 'pos', {}, 'ign', {}, 'weak', {}, 'weaksigma', {}, 'weakscale', {}, 'centres', {}, 'ignradius', {}, 'tissueq', {});
for ii = 1:height(tab)
    S = load(tab.file{ii}, 'xq', 'snap', 'issnapped', 'pts', 'ignore');
    d.name = tab.name{ii};
    d.kind = tab.kind{ii};
    d.R0   = eye(3);                    % atlas offset -> volume offset
    if ismember('R0', who('-file', tab.file{ii}))
        O    = load(tab.file{ii}, 'R0');
        d.R0 = O.R0;
    end
    f      = opt.Downsample;
    tonet  = @(p) (p - 0.5) / f + 0.5;   % 20 um voxels -> network voxels (imresize3 convention)
    d.xq   = S.xq;
    if f > 1
        d.xq = imresize3(S.xq, 1 / f);
    end
    d.pos  = tonet(S.snap(S.issnapped, :));
    % landmarks with no edge in reach are left out of the loss altogether
    d.ign  = tonet([S.ignore; S.pts(~S.issnapped, :)]);
    d.weak = tonet(S.ignore);           % other users' landmarks only
    d.weaksigma = opt.WeakSigma;
    d.weakscale = 1;
    d.centres   = d.pos;                % where landmark-centred patches are drawn
    if opt.WeakAmplitude > 0 && endsWith(d.kind, 'atlas')
        % an atlas holds the landmarks of all users at their exact place:
        % there the density is the whole target
        d.weak      = d.pos;
        d.pos       = zeros(0, 3);
    end
    if startsWith(d.kind, 'brain')
        d.ignradius = opt.IgnoreRadius(1);
    else
        d.ignradius = opt.IgnoreRadius(2);
    end
    d.tissueq = lmNetInput(0.3, 'quantize');
    D(end+1) = d; %#ok<AGROW>
end
end

%--------------------------------------------------------------------------
function ctr = pickCentre(D, P, onlandmark, rs)
sz = size(D.xq);
if onlandmark && ~isempty(D.centres)
    k   = randi(rs, size(D.centres, 1));
    ctr = D.centres(k, :) + (rand(rs, 1, 3) - 0.5) * (P / 2);
    return
end
for tries = 1:200
    c = [randi(rs, sz(2)) randi(rs, sz(1)) randi(rs, sz(3))];
    if D.xq(c(2), c(1), c(3)) > D.tissueq
        break
    end
end
ctr = double(c);
end

%--------------------------------------------------------------------------
function ctr = pickPlaneCentre(D, P, A, onlandmark, rs)
% centre of a plane patch: on a landmark it is offset within the plane only
% (plus less than a voxel across it), so the plane passes through the landmark
if onlandmark && ~isempty(D.centres)
    k   = randi(rs, size(D.centres, 1));
    off = [(rand(rs, 1, 2) - 0.5) * (P / 2), rand(rs) - 0.5];     % patch [x y z]
    ctr = D.centres(k, :) + off * A';
else
    ctr = pickCentre(D, P, false, rs);
end
end

%--------------------------------------------------------------------------
function v = extrudePlane(p, P, rep)
% repeat the P x P plane p along patch axis rep to fill a P x P x P cube
v = repmat(p, 1, 1, P);
if rep == 2
    v = permute(v, [1 3 2]);
elseif rep == 1
    v = permute(v, [3 1 2]);
end
end

%--------------------------------------------------------------------------
function A = randomAffine(rs, opt, D)
% maps patch offsets to volume offsets, [x y z]. The patch is in atlas
% orientation (D.R0), mirrored left-right half the time for a brain, then
% rotated by up to MaxRotation about a random axis, zoomed and stretched.
if opt.RandomOrientation
    perm = randperm(rs, 3);
    Q    = zeros(3);
    for k = 1:3
        Q(k, perm(k)) = 1 - 2 * (rand(rs) < 0.5);
    end
else
    Q = D.R0;
    if startsWith(D.kind, 'brain') && rand(rs) < 0.5
        Q = Q * diag([1 1 -1]);            % atlas z is mediolateral; the brain is symmetric
    end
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
% offsets of a plane patch, [x y z] = [col row normal], as offsets in the
% atlas-oriented cube when the plane is perpendicular to dimension k: its
% rows and columns run along the two remaining dimensions, in order. This is
% how LMPREDICTHEATMAP places an image, so training and use agree.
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
% x is a cube or a single plane (P x P x 1); a plane is augmented in 2D
P    = size(x, 1);
gain = exp(log(0.7) + rand(rs) * log(1.4 / 0.7));
gam  = exp(log(0.7) + rand(rs) * log(1.5 / 0.7));
x    = gain * (x / 3).^gam * 3;
% smooth shading
if size(x, 3) > 1
    coarse = single(exp(0.2 * randn(rs, 4, 4, 4)));
    x      = x .* gpuArray(imresize3(coarse, [P P P], 'cubic'));
    if rand(rs) < 0.25
        x = imgaussfilt3(x, 0.5 + 0.7 * rand(rs));
    end
else
    coarse = single(exp(0.2 * randn(rs, 4, 4)));
    x      = x .* gpuArray(imresize(coarse, [P P], 'bicubic'));
    if rand(rs) < 0.25
        x = imgaussfilt(x, 0.5 + 0.7 * rand(rs));
    end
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
function [loss, grad] = modelLoss(net, X, T, W, wpos)
Z    = forward(net, X);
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
