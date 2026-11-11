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
%     planedim, planeQ   (brains, cords) the GUI slice every landmark was
%               clicked on: the dimension it was perpendicular to and the
%               rotation from the GUI volume to this one (LMCLICKPLANES).
%               Training cuts part of its slices on those planes.
%     held     (atlases) landmarks of the validation and test samples, kept
%               out of 'pts' so the atlas can be evaluated on them
%
%   With 'SliceRoot', a fifth kind is added:
%
%     section     a brain that was physically sectioned and registered with
%                 the slice module: its 20 um sections as a stack, with the
%                 landmarks its user placed on them (LMSLICECLICKS,
%                 LMSLICEIMAGES)
%
%   A section stack is not a volume. The sections are some 70-150 um apart
%   and the tissue between them is gone, so nothing may be interpolated
%   between pages: training cuts a section file only within a page (see
%   LMTRAINNETWORK), and each page is normalized and edge-mapped on its own.
%   A section file holds the same variables as a volume file, with these
%   differences:
%     xq        H x W x Nsec, page k is section k
%     pts, snap [x y k]: pixel in section k
%     ignore    M x 4 [x y k dz]: other users' landmarks put on the nearest
%               section k by LMSLICEATLASTOSECTION, dz how far off its plane
%               they lie (20 um units); kept up to 14 (3 x WeakSigma)
%     atlaspts  N x 3 the paired atlas landmarks, 20 um template voxels
%     secA      2 x 2 x Nsec, per section the rotation (or reflection) that
%               takes an offset in atlas coronal orientation, [x y] =
%               [mediolateral dorsoventral], to an offset in the section; the
%               rotation part of the registration, used like R0
%     imgsource where the images come from (LMSLICEIMAGES)
%   The other users' landmarks for a section sample come from all training
%   brains and all training section samples (mirrored, as for the atlas).
%   Section samples do not change any brain, cord or atlas file: their
%   landmarks are not added to the brain atlas or to the brains' 'ignore'.
%
%   Samples are split by animal. The landmarks of validation and test animals
%   are excluded from the atlas labels and from every 'ignore' list, so
%   nothing about them reaches training.
%
%   Name-value options
%     'WorkRoot'    passed to LMLISTSAMPLES (elastix point files).
%     'Test'        names of the test samples.
%     'Val'         names of the validation samples.
%     'SliceRoot'   passed to LMLISTSAMPLES: where to look for sectioned
%                   brains (default '': none).
%     'SliceTest'   names of the section samples held out for testing
%                   (default {'YX029'}).
%     'SliceVal'    names of the section samples used for validation
%                   (default {}).
%     'ExtraBrains' passed to LMLISTSAMPLES: registration folders of further
%                   light-sheet brains.
%     'Exclude'     names of samples to leave out altogether, e.g. animals
%                   whose landmarks were placed by someone else; a name
%                   also matches as a prefix ('CGF' leaves out CGF027_Gria1
%                   ...). Neither their images nor their landmarks are
%                   used: they are not pooled on the atlas and not carried
%                   into other samples.
%     'SplitBy'     'animal' (default): whole samples are training, validation
%                   or test, as named in 'Test' and 'Val'. 'click': every
%                   sample is a training sample, and its landmarks are
%                   divided at random into training, validation and test
%                   ('ClickFractions', default [0.8 0.1 0.1]; 'Seed'). The
%                   network then sees the images of every animal. A
%                   held-out landmark is not a positive, is not counted
%                   as a negative in its own sample, and its atlas partner
%                   is kept out of the pooled landmarks of all other
%                   samples and of the atlas, so finding it is not a
%                   matter of having been shown it. Every file stores
%                   'clicksplit' (1 training, 2 validation, 3 test) for
%                   its landmarks.
%     'Kinds'       which files to (re)write, any of 'brain', 'cord', 'atlas',
%                   'section' (default all). With fewer than all, the rows of
%                   the other kinds are kept from the existing OUTDIR/index.mat
%                   and their files are not touched; e.g. {'section'} adds the
%                   sectioned brains to an existing dataset. The landmarks of
%                   all samples are read either way, since they make up the
%                   other users' landmarks.
%     'SnapRadius'  reach of LMSNAPTOEDGE, voxels (default 3).
%     'Workers'     parallel workers for the per-volume work (default 6;
%                   each needs ~8 GB of memory).
%
%   Example: add the sectioned brains to the existing dataset
%     lmBuildDataset('D:\LightSuiteZenodo\data', 'D:\LightSuiteLandmarkNet\dataset', ...
%         'WorkRoot', 'D:\DATA_folder\Mice', 'SliceRoot', 'D:\AnasBrains', 'Kinds', {'section'});
%
%   See also LMLISTSAMPLES, LMBRAINCLICKS, LMCORDCLICKS, LMCORDVOLUME,
%   LMSLICECLICKS, LMSLICEIMAGES, LMSLICEATLASTOSECTION, LMTRAINNETWORK.

ip = inputParser;
addParameter(ip, 'WorkRoot', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Test', {'DK028', 'YX009', 'YX019', 'YX031', 'YX045', 'YX049', 'cord05'}, @iscell);
addParameter(ip, 'Val',  {'DK026', 'YX012', 'YX027', 'YX056'}, @iscell);
addParameter(ip, 'SliceRoot', '', @(x) ischar(x) || isstring(x) || iscell(x));
addParameter(ip, 'ExtraBrains', {}, @iscell);
addParameter(ip, 'Exclude', {}, @iscell);
addParameter(ip, 'SplitBy', 'animal', @(x) any(strcmp(x, {'animal', 'click'})));
addParameter(ip, 'ClickFractions', [0.8 0.1 0.1], @(x) numel(x) == 3 && abs(sum(x) - 1) < 1e-9);
addParameter(ip, 'Seed', 1, @isscalar);
addParameter(ip, 'SliceTest', {'YX029'}, @iscell);
addParameter(ip, 'SliceVal', {}, @iscell);
addParameter(ip, 'Kinds', {'brain', 'cord', 'atlas', 'section'}, @iscell);
addParameter(ip, 'SnapRadius', 3, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Workers', 6, @(x) isscalar(x) && x >= 0);
parse(ip, varargin{:});
opt = ip.Results;
kinds = cellfun(@(k) validatestring(k, {'brain', 'cord', 'atlas', 'section'}), opt.Kinds, ...
    'UniformOutput', false);

if ~exist(outdir, 'dir')
    mkdir(outdir);
end
S  = lmListSamples(dataroot, 'WorkRoot', opt.WorkRoot, 'SliceRoot', opt.SliceRoot, ...
    'ExtraBrains', opt.ExtraBrains);
if ~isempty(opt.Exclude)
    out = false(1, numel(S));
    for e = 1:numel(opt.Exclude)
        out = out | startsWith({S.name}, opt.Exclude{e});
    end
    fprintf('Left out (''Exclude''): %s.\n', strjoin({S(out).name}, ', '));
    S = S(~out);
end
byclick = strcmp(opt.SplitBy, 'click');
ns = numel(S);
assert(ns > 0, 'lmBuildDataset:noSamples', 'No samples found under %s.', dataroot);
named = [opt.Test opt.Val];
if byclick, named = {}; end
if ~isempty(opt.SliceRoot) && ~byclick
    named = [named opt.SliceTest opt.SliceVal];
end
missing = setdiff(named, {S.name});
assert(isempty(missing), 'lmBuildDataset:unknownSample', ...
    'Not in the dataset: %s.', strjoin(missing, ', '));

split = repmat({'train'}, ns, 1);
split(ismember({S.name}, [opt.Val opt.SliceVal]))  = {'val'};
split(ismember({S.name}, [opt.Test opt.SliceTest])) = {'test'};
if byclick
    split(:) = {'train'};                   % every sample is trained on; its clicks are split
end
isbrain = strcmp({S.kind}, 'brain')';
issec   = strcmp({S.kind}, 'section')';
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
    elseif issec(ii)
        [samplepts{ii}, atlaspts{ii}, clickinfo{ii}] = ...
            lmSliceClicks(S(ii).folder, 'ClickFile', S(ii).clickfile);
    else
        [samplepts{ii}, atlaspts{ii}, clickinfo{ii}] = lmCordClicks(S(ii).folder);
    end
end
%==========================================================================
% which split every landmark belongs to: 1 training, 2 validation, 3 test.
% By animal, all landmarks of a sample share its split. By click, the
% landmarks of every sample are divided at random.
csplit = cell(ns, 1);
code   = struct('train', 1, 'val', 2, 'test', 3);
for ii = 1:ns
    n = size(samplepts{ii}, 1);
    if byclick
        rs = RandStream('mt19937ar', 'Seed', opt.Seed + sum(double(S(ii).name)));
        r  = rand(rs, n, 1);
        csplit{ii} = 1 + (r > opt.ClickFractions(1)) + (r > sum(opt.ClickFractions(1:2)));
    else
        csplit{ii} = code.(split{ii}) * ones(n, 1);
    end
end
%==========================================================================
% 2. the atlas volumes and the pooled atlas landmarks
tv         = niftiread(which('average_template_10.nii.gz'));
brainatlas = imresize3(tv, 0.5);
clear tv
cordatlas  = loadSpinalCordAtlas([20 20 20]);

szb = size(brainatlas);
iscord = strcmp({S.kind}, 'cord')';
pool = struct();
for sp = {'train', 'val', 'test'}
    c  = code.(sp{1});
    pb = cell(ns, 1); pc = cell(ns, 1); ps = cell(ns, 1);
    for ii = 1:ns
        a = atlaspts{ii}(csplit{ii} == c, :);
        % landmarks on the brain atlas: light-sheet brains and sectioned
        % brains alike, since both users clicked on the same template
        if iscord(ii), pc{ii} = a; else, pb{ii} = a; end
    end
    pool.brain.(sp{1})   = inBounds(mirrored(cat(1, pb{:}), szb), szb);
    pool.cord.(sp{1})    = inBounds(cat(1, pc{:}), size(cordatlas));
    % section samples: all brain users plus all section users
    pool.section.(sp{1}) = [pool.brain.(sp{1}); inBounds(mirrored(cat(1, ps{:}), szb), szb)];
end
fba = fullfile(outdir, 'atlas_brain.mat');
if ~ismember('atlas', kinds) && exist(fba, 'file')
    % the brain atlas is kept: its labels must be the pool computed here
    A = load(fba, 'pts');
    if ~isequal(size(A.pts), size(pool.brain.train)) || max(abs(A.pts - pool.brain.train), [], 'all') > 1e-9
        warning('lmBuildDataset:pool', ['The training landmarks pooled now differ from ' ...
            'those in %s; the dataset was built from other samples or splits.'], fba);
    else
        fprintf('Pooled brain landmarks match %s (%d).\n', fba, size(A.pts, 1));
    end
end
%==========================================================================
% 3. where the pooled training landmarks fall in every sample
fprintf('Carrying pooled landmarks into every sample...\n');
ignore   = cell(ns, 1);
ownresid = nan(ns, 1);
dokind   = (isbrain & ismember('brain', kinds)) | (iscord & ismember('cord', kinds)) | ...
    (issec & ismember('section', kinds));
for ii = 1:ns
    if issec(ii)
        % onto the nearest section, with the distance to its plane
        [q, Df] = lmSliceAtlasToSection(pool.section.train, S(ii).folder);
        ignore{ii} = q(all(isfinite(q), 2), :);
        qo = lmSliceAtlasToSection(atlaspts{ii}, S(ii).folder, 'Dfields', Df, ...
            'Section', samplepts{ii}(:, 3));
        ownresid(ii) = median(sqrt(sum((qo(:, 1:2) - samplepts{ii}(:, 1:2)).^2, 2)), 'omitnan');
    elseif ~dokind(ii)
        % files of this kind are kept: their 'ignore' is not needed
    elseif isbrain(ii)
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
iv = find(dokind & ~issec)';
fprintf('Processing %d volumes...\n', numel(iv) + 2 * ismember('atlas', kinds));
files = cell(ns, 1);
stats = cell(ns, 1);
snapr = opt.SnapRadius;
parfor (jj = 1:numel(iv), opt.Workers)
    ii = iv(jj);
    if isbrain(ii)
        vol = readDownStack(S(ii).volfile);
    else
        vol = lmCordVolume(S(ii).folder);
    end
    f = fullfile(outdir, [S(ii).name '.mat']);
    [pv, R0]  = lmSampleOrientation(S(ii).kind, S(ii).folder);
    stats{jj} = writeSample(f, vol, samplepts{ii}, ignore{ii}, [], ...
        S(ii).name, S(ii).kind, split{ii}, snapr, pv, R0, csplit{ii});
    appendChannels(f, S(ii).extravol);
    files{jj} = f;
end
rows = cell(0, 1);
for jj = 1:numel(iv)
    rows{end+1, 1} = indexRow(S(iv(jj)).name, S(iv(jj)).kind, split{iv(jj)}, stats{jj}, ownresid(iv(jj))); %#ok<AGROW>
end
% section stacks, one page per section (small, no need for workers)
for ii = find(dokind & issec)'
    fprintf('  sections of %s (%s images)...\n', S(ii).name, S(ii).imgsource);
    [img, imginfo] = lmSliceImages(S(ii).folder, 'Source', S(ii).imgsource, 'Channels', 'all');
    if isfield(imginfo, 'target'), imginfo = rmfield(imginfo, 'target'); end
    secA = sectionRotations(S(ii).folder, atlaspts{ii}, samplepts{ii}, size(img, 3));
    f    = fullfile(outdir, [S(ii).name '.mat']);
    st   = writeSections(f, img, samplepts{ii}, ignore{ii}, atlaspts{ii}, secA, ...
        S(ii).name, split{ii}, snapr, clickinfo{ii}, imginfo, csplit{ii});
    rows{end+1, 1} = indexRow(S(ii).name, 'section', split{ii}, st, ownresid(ii)); %#ok<AGROW>
end

% atlases: labels from training animals, the rest held out
if ismember('atlas', kinds)
    held = struct('val', pool.brain.val, 'test', pool.brain.test);
    fba  = fullfile(outdir, 'atlas_brain.mat');
    sba  = writeSample(fba, brainatlas, pool.brain.train, zeros(0, 3), held, ...
        'atlas_brain', 'brainatlas', 'train', snapr, [1 2 3], eye(3), ones(size(pool.brain.train, 1), 1));
    held = struct('val', pool.cord.val, 'test', pool.cord.test);
    fca  = fullfile(outdir, 'atlas_cord.mat');
    sca  = writeSample(fca, cordatlas, pool.cord.train, zeros(0, 3), held, ...
        'atlas_cord', 'cordatlas', 'train', snapr, [1 2 3], eye(3), ones(size(pool.cord.train, 1), 1));
    rows{end+1, 1} = indexRow('atlas_brain', 'brainatlas', 'train', sba, NaN);
    rows{end+1, 1} = indexRow('atlas_cord', 'cordatlas', 'train', sca, NaN);
end
%==========================================================================
index = vertcat(rows{:});
written = unique(index.kind);
ifile = fullfile(outdir, 'index.mat');
allkinds = all(ismember({'brain', 'cord', 'atlas', 'section'}, kinds));
if ~allkinds && exist(ifile, 'file')
    % keep the rows (and files) of the kinds not rewritten, in their order
    old  = load(ifile, 'index');
    keep = ~ismember(old.index.kind, written) & ~ismember(old.index.name, index.name);
    index = [old.index(keep, :); index];
end
buildopts = opt; %#ok<NASGU>
save(ifile, 'index', 'buildopts');
if any(ismember({'brain', 'cord'}, kinds))
    % the GUI slice plane of every landmark, for slices cut on those planes
    lmAddClickPlanes(dataroot, outdir);
end
fprintf('Dataset written to %s: %d files, %d landmarks.\n', outdir, height(index), sum(index.npts));
end

%==========================================================================
function row = indexRow(name, kind, split, st, resid)
row = table({name}, {kind}, {split}, {st.file}, st.npts, st.fracsnapped, st.mediansnap, ...
    st.volsize, resid, 'VariableNames', {'name', 'kind', 'split', 'file', 'npts', ...
    'fracsnapped', 'mediansnap', 'volsize', 'regresid'});
end

%--------------------------------------------------------------------------
function p = mirrored(p, sz)
% the points and their mirror images across the midline (atlas z = ML)
if isempty(p)
    p = zeros(0, 3);
    return
end
pm = p;
pm(:, 3) = sz(3) + 1 - pm(:, 3);
p = [p; pm];
end

%--------------------------------------------------------------------------
function secA = sectionRotations(folder, atlaspts, samplepts, Nsec)
% per section, the orthogonal part of the linear map from atlas coronal
% offsets [ML DV] to section pixel offsets [x y], from the rigid and affine
% part of the registration, around the section's landmarks
secA = repmat(eye(2), [1 1 Nsec]);
for k = 1:Nsec
    s = samplepts(:, 3) == k;
    if ~any(s), continue; end
    p0 = mean(atlaspts(s, :), 1);
    p  = p0 + [0 0 0; 0 0 1; 1 0 0];               % centre, +1 ML, +1 DV ([x y z] = [DV AP ML])
    q  = lmSliceAtlasToSection(p, folder, 'NoBspline', true, 'Section', [k; k; k]);
    J  = [q(2, 1:2) - q(1, 1:2); q(3, 1:2) - q(1, 1:2)]';
    [U, ~, V] = svd(J);
    secA(:, :, k) = U * V';
end
end

%--------------------------------------------------------------------------
function st = writeSections(file, img, pts, ignore, atlaspts, secA, name, split, snapr, clickinfo, imgsource, clicksplit) %#ok<INUSD>
% one page per section, each normalized and edge-mapped on its own. IMG may
% hold several channels (4th dimension): landmarks, edges and 'xq' are those
% of the first, the registration channel; the others go to 'xqextra', one
% stack per channel, pages normalized on their own (an empty page stays 0)
Nsec = size(img, 3);
xqextra = cell(1, size(img, 4) - 1);
for c = 1:numel(xqextra)
    xqextra{c} = zeros(size(img, [1 2 3]), 'uint16');
    for k = 1:Nsec
        try
            xqextra{c}(:, :, k) = lmNetInput(lmNormalizeVolume(img(:, :, k, c + 1)), 'quantize');
        catch
        end
    end
end
channames = {};
if isfield(imgsource, 'channels'), channames = imgsource.channels; end
img  = img(:, :, :, 1);
xq   = zeros(size(img), 'uint16');
pts  = double(pts);
snap = pts; snapdist = zeros(size(pts, 1), 1); Esnap = snapdist; issnapped = false(size(snapdist));
Er   = cell(Nsec, 1);
norminfo = repmat(struct('background', NaN, 'tissue', NaN, 'threshold', NaN), Nsec, 1);
for k = 1:Nsec
    try
        [x, norminfo(k)] = lmNormalizeVolume(img(:, :, k));
    catch
        continue                                   % an empty (rebuilt) section
    end
    edge = lmEdgeMap(x);
    xq(:, :, k) = lmNetInput(x, 'quantize');
    Er{k} = edge.E(edge.ridge);
    s = pts(:, 3) == k;
    if any(s)
        % LMSNAPTOEDGE works on volumes: give it the page with an empty one behind
        e3 = struct('E', cat(3, edge.E, zeros(size(edge.E), 'like', edge.E)), ...
            'ridge', cat(3, edge.ridge, false(size(edge.ridge))));
        [sn, snapdist(s), Esnap(s), issnapped(s)] = lmSnapToEdge([pts(s, 1:2), ones(nnz(s), 1)], ...
            e3, 'Radius', snapr);
        snap(s, :) = [sn(:, 1:2), k * ones(nnz(s), 1)];
    end
end
Er = cat(1, Er{:});
Eridgeq = quantile(Er(1:max(1, floor(numel(Er) / 2e5)):end), 0:0.01:1);
held    = [];
kind    = 'section';
volsize = size(xq);
permvec = [1 2 3];
R0      = eye(3);
save(file, 'xq', 'pts', 'snap', 'snapdist', 'Esnap', 'issnapped', 'ignore', 'held', ...
    'name', 'kind', 'split', 'norminfo', 'volsize', 'Eridgeq', 'permvec', 'R0', ...
    'atlaspts', 'secA', 'clickinfo', 'imgsource', 'clicksplit', 'xqextra', 'channames', ...
    '-v7.3', '-nocompression');
st = struct('file', file, 'npts', size(pts, 1), 'fracsnapped', mean(issnapped), ...
    'mediansnap', median(snapdist(issnapped)), 'volsize', volsize);
end

%==========================================================================
function appendChannels(file, extravol)
% further channels of a volume, on the same grid: normalized like the
% registration channel and stored as 'xqextra' (cell, one volume each)
if isempty(extravol)
    return
end
xqextra   = cell(1, numel(extravol));
channames = cell(1, numel(extravol));
for c = 1:numel(extravol)
    xqextra{c} = lmNetInput(lmNormalizeVolume(readDownStack(extravol{c})), 'quantize');
    [~, channames{c}] = fileparts(extravol{c});
end
save(file, 'xqextra', 'channames', '-append');
end

%==========================================================================
function st = writeSample(file, vol, pts, ignore, held, name, kind, split, snapr, permvec, R0, clicksplit) %#ok<INUSD>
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
    'name', 'kind', 'split', 'norminfo', 'volsize', 'Eridgeq', 'permvec', 'R0', 'clicksplit', '-v7.3', '-nocompression');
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
