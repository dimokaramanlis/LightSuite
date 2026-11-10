function index = lmBuildDataset(dataroot, outdir, varargin)
%LMBUILDDATASET Turn registered samples and their landmarks into training data.
%
%   INDEX = LMBUILDDATASET(DATAROOT, OUTDIR) reads every brain and spinal cord
%   under DATAROOT (see LMLISTSAMPLES), and writes one .mat file per volume
%   into OUTDIR, plus 'index.mat' with the table INDEX describing them. Four
%   kinds of volume are written, all 20 um isotropic:
%
%     brain       the registration volume, with the landmarks its user placed
%     cord        the straightened cord, with the landmarks its user placed
%     brainatlas  the Allen template, with the atlas-side landmarks of all
%                 brains pooled (and mirrored across the midline, since the
%                 template is symmetric)
%     cordatlas   the cord template, with the atlas-side landmarks of all cords
%
%   Every file holds
%     xq        uint16 volume, normalized and compressed (LMNETINPUT 'quantize')
%     pts       N x 3 landmarks as clicked, [x y z] voxels of xq
%     snap      N x 3 the same landmarks moved onto the nearest strong edge
%     snapdist, issnapped, Esnap   how far each moved, whether an edge was in
%               reach, and the edge strength where it ended up
%     ignore    M x 3 places where OTHER users put a landmark, carried over
%               through the atlas and the sample's own registration. They are
%               accurate to ~100 um only, so they are not labels: training
%               simply does not count a detection there as a mistake.
%     permvec, R0   how the volume lies relative to its atlas: the orientation
%               vector for LMORIENT and the rotation of the registration
%               (LMSAMPLEORIENTATION). Training cuts every patch in atlas
%               orientation with R0.
%     held      (atlases) landmarks of the validation and test samples, kept
%               out of 'pts' so the atlas can be evaluated on them
%
%   Samples are split by animal. The landmarks of validation and test animals
%   are excluded from the atlas labels and from every 'ignore' list, so
%   nothing about them reaches training.
%
%   Name-value options
%     'WorkRoot'    passed to LMLISTSAMPLES (elastix point files).
%     'Test'        names of the test samples.
%     'Val'         names of the validation samples.
%     'SnapRadius'  reach of LMSNAPTOEDGE, voxels (default 3).
%     'Workers'     parallel workers for the per-volume work (default 6;
%                   each needs ~8 GB of memory).
%
%   See also LMLISTSAMPLES, LMBRAINCLICKS, LMCORDCLICKS, LMCORDVOLUME, LMTRAINNETWORK.

ip = inputParser;
addParameter(ip, 'WorkRoot', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Test', {'DK028', 'YX009', 'YX019', 'YX031', 'YX045', 'YX049', 'cord05'}, @iscell);
addParameter(ip, 'Val',  {'DK026', 'YX012', 'YX027', 'YX056'}, @iscell);
addParameter(ip, 'SnapRadius', 3, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Workers', 6, @(x) isscalar(x) && x >= 0);
parse(ip, varargin{:});
opt = ip.Results;

if ~exist(outdir, 'dir')
    mkdir(outdir);
end
S  = lmListSamples(dataroot, 'WorkRoot', opt.WorkRoot);
ns = numel(S);
assert(ns > 0, 'lmBuildDataset:noSamples', 'No samples found under %s.', dataroot);
missing = setdiff([opt.Test opt.Val], {S.name});
assert(isempty(missing), 'lmBuildDataset:unknownSample', ...
    'Not in the dataset: %s.', strjoin(missing, ', '));

split = repmat({'train'}, ns, 1);
split(ismember({S.name}, opt.Val))  = {'val'};
split(ismember({S.name}, opt.Test)) = {'test'};
isbrain = strcmp({S.kind}, 'brain')';
%==========================================================================
% 1. landmarks of every sample (no volumes yet)
fprintf('Reading landmarks of %d samples...\n', ns);
samplepts = cell(ns, 1);
atlaspts  = cell(ns, 1);
clickinfo = cell(ns, 1);
for ii = 1:ns
    if isbrain(ii)
        [samplepts{ii}, atlaspts{ii}, clickinfo{ii}] = ...
            lmBrainClicks(S(ii).folder, 'WorkFolder', S(ii).work);
    else
        [samplepts{ii}, atlaspts{ii}, clickinfo{ii}] = lmCordClicks(S(ii).folder);
    end
end
%==========================================================================
% 2. the atlas volumes and the pooled atlas landmarks
tv         = niftiread(which('average_template_10.nii.gz'));
brainatlas = imresize3(tv, 0.5);
clear tv
cordatlas  = loadSpinalCordAtlas([20 20 20]);

szb = size(brainatlas);
pool = struct();
for sp = {'train', 'val', 'test'}
    ib = isbrain & strcmp(split, sp{1});
    ic = ~isbrain & strcmp(split, sp{1});
    pb = cat(1, atlaspts{ib});
    if ~isempty(pb)
        pm = pb;
        pm(:, 3) = szb(3) + 1 - pm(:, 3);            % mirror across the midline
        pb = [pb; pm]; %#ok<AGROW>
    end
    pool.brain.(sp{1}) = inBounds(pb, szb);
    pool.cord.(sp{1})  = inBounds(cat(1, atlaspts{ic}), size(cordatlas));
end
%==========================================================================
% 3. where the pooled training landmarks fall in every sample
fprintf('Carrying pooled landmarks into every sample...\n');
ignore   = cell(ns, 1);
ownresid = nan(ns, 1);
for ii = 1:ns
    if isbrain(ii)
        tr = load(fullfile(S(ii).folder, 'transform_params.mat'));
        tr.tform_bspline_samp20um_to_atlas_20um_px = ...
            fullfile(S(ii).folder, tr.tform_bspline_samp20um_to_atlas_20um_px);
        tr1            = tr;
        tr1.ori_pxsize = 2 * tr.atlasres * [1 1 1];
        fac            = tr.atlasres / 20;
        [q, D]  = brainPointTransform(pool.brain.train / fac, tr, 'atlas2reg', 'savepath', S(ii).folder);
        ignore{ii} = inBounds(brainPointTransform(q, tr1, 'reg2raw'), tr.regvolsize);
        qo = brainPointTransform(atlaspts{ii} / fac, tr, 'atlas2reg', 'Dfield', D);
        ownresid(ii) = median(sqrt(sum((brainPointTransform(qo, tr1, 'reg2raw') - samplepts{ii}).^2, 2)));
    else
        tr = load(fullfile(S(ii).folder, 'transform_params.mat'));
        D  = readBsplineField(fullfile(S(ii).folder, 'bspline_atlas_to_samp_20um.txt'), 0.02);
        ignore{ii}   = inBounds(cordAtlasToSample(pool.cord.train, tr, D), ...
            [tr.atlassize(1:2) numel(tr.slicetforms)]);
        ownresid(ii) = median(sqrt(sum((cordAtlasToSample(atlaspts{ii}, tr, D) - samplepts{ii}).^2, 2)));
    end
    fprintf('  %-8s %-5s %-5s %4d landmarks (%s), registration vs clicks: median %.1f voxels\n', ...
        S(ii).name, S(ii).kind, split{ii}, size(samplepts{ii}, 1), describe(clickinfo{ii}), ownresid(ii));
end
%==========================================================================
% 4. the volumes
fprintf('Processing %d volumes...\n', ns + 2);
files = cell(ns, 1);
stats = cell(ns, 1);
snapr = opt.SnapRadius;
parfor (ii = 1:ns, opt.Workers)
    if isbrain(ii)
        vol = readDownStack(S(ii).volfile);
    else
        vol = lmCordVolume(S(ii).folder);
    end
    files{ii} = fullfile(outdir, [S(ii).name '.mat']);
    [pv, R0]  = lmSampleOrientation(S(ii).kind, S(ii).folder);
    stats{ii} = writeSample(files{ii}, vol, samplepts{ii}, ignore{ii}, [], ...
        S(ii).name, S(ii).kind, split{ii}, snapr, pv, R0);
end

% atlases: labels from training animals, the rest held out
held = struct('val', pool.brain.val, 'test', pool.brain.test);
fba  = fullfile(outdir, 'atlas_brain.mat');
sba  = writeSample(fba, brainatlas, pool.brain.train, zeros(0, 3), held, ...
    'atlas_brain', 'brainatlas', 'train', snapr, [1 2 3], eye(3));
held = struct('val', pool.cord.val, 'test', pool.cord.test);
fca  = fullfile(outdir, 'atlas_cord.mat');
sca  = writeSample(fca, cordatlas, pool.cord.train, zeros(0, 3), held, ...
    'atlas_cord', 'cordatlas', 'train', snapr, [1 2 3], eye(3));
%==========================================================================
name  = [{S.name}'; {'atlas_brain'; 'atlas_cord'}];
kind  = [{S.kind}'; {'brainatlas'; 'cordatlas'}];
split = [split; {'train'; 'train'}];
file  = [files; {fba; fca}];
st    = [cat(1, stats{:}); sba; sca];
index = table(name, kind, split, file, [st.npts]', [st.fracsnapped]', [st.mediansnap]', ...
    cat(1, st.volsize), [ownresid; NaN; NaN], ...
    'VariableNames', {'name', 'kind', 'split', 'file', 'npts', 'fracsnapped', ...
    'mediansnap', 'volsize', 'regresid'});
buildopts = opt; %#ok<NASGU>
save(fullfile(outdir, 'index.mat'), 'index', 'buildopts');
fprintf('Dataset written to %s: %d volumes, %d landmarks.\n', outdir, height(index), sum(index.npts));
end

%==========================================================================
function st = writeSample(file, vol, pts, ignore, held, name, kind, split, snapr, permvec, R0) %#ok<INUSD>
[x, norminfo] = lmNormalizeVolume(vol);
clear vol
edge = lmEdgeMap(x);
xq   = lmNetInput(x, 'quantize');
clear x
pts  = double(pts);
[snap, snapdist, Esnap, issnapped] = lmSnapToEdge(pts, edge, 'Radius', snapr);
if isstruct(held)
    for f = fieldnames(held)'
        h = struct('pts', double(held.(f{1})));
        [h.snap, h.snapdist, h.Esnap, h.issnapped] = lmSnapToEdge(h.pts, edge, 'Radius', snapr);
        held.(f{1}) = h;
    end
end
% reference distribution of edge strength over ridge voxels in tissue
Er = edge.E(edge.ridge);
Eridgeq = quantile(Er(1:max(1, floor(numel(Er) / 2e5)):end), 0:0.01:1);
volsize = size(xq);
save(file, 'xq', 'pts', 'snap', 'snapdist', 'Esnap', 'issnapped', 'ignore', 'held', ...
    'name', 'kind', 'split', 'norminfo', 'volsize', 'Eridgeq', 'permvec', 'R0', '-v7.3', '-nocompression');
st = struct('file', file, 'npts', size(pts, 1), 'fracsnapped', mean(issnapped), ...
    'mediansnap', median(snapdist(issnapped)), 'volsize', volsize);
end

%--------------------------------------------------------------------------
function q = cordAtlasToSample(r, tr, D)
% cord atlas (20 um, as distributed) -> straightened sample: the inverse of
% steps 5-7 of cordPointsToAtlas
if tr.tofliprc
    r(:, 3) = tr.atlassize(3) + 1 - r(:, 3);
end
q = tr.tform_affine_samp20um_to_atlas_20um_px.transformPointsInverse(r);
q = applyBsplineField(D, q, 'inverse');
end

%--------------------------------------------------------------------------
function p = inBounds(p, sz)
% keep points inside a volume of size SZ = [rows cols planes]; P is [x y z]
if isempty(p)
    p = zeros(0, 3);
    return
end
ok = all(p >= 0.5 & p < sz([2 1 3]) + 0.5, 2);
p  = p(ok, :);
end

%--------------------------------------------------------------------------
function s = describe(info)
if isfield(info, 'method')
    s = info.method;
else
    s = sprintf('affine check %.1g', info.affinecheck);
end
end
