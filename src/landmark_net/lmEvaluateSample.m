function res = lmEvaluateSample(model, file, outdir, varargin)
%LMEVALUATESAMPLE Run the landmark network on one dataset volume and score it.
%
%   RES = LMEVALUATESAMPLE(MODEL, FILE, OUTDIR) applies MODEL (from
%   LMTRAINNETWORK) to the dataset volume FILE (from LMBUILDDATASET), compares
%   the result with the user's landmarks and writes into OUTDIR:
%
%     <name>_points.csv   the point cloud at the model's default threshold
%                         (';' separated: x;y;z;score;edge;nx;ny;nz)
%     <name>_saliency.png, <name>_points.png, <name>_cloud.png
%                         the figures of LMPLOTSALIENCY: the saliency map
%                         and the detected points on several coronal,
%                         horizontal and sagittal planes, and the whole
%                         cloud in three projections
%
%   RES holds the numbers behind the summary figures of LMEVALUATE:
%
%     pts         the point cloud at the default threshold (table)
%     ranked      every candidate that survives thinning, best first, for the
%                 network score (.net), for edge strength alone (.edge) and in
%                 random order (.rand); N x 5 [x y z score edge]. The cloud at
%                 any stricter threshold is a leading part of .net.
%     clicks      the user landmarks, as clicked and snapped
%     firstrank   for each landmark and each ranking, how many points have to
%                 be kept before one lies within 'Tolerance' voxels of it
%     tissuemm3   tissue volume, to turn point counts into densities
%
%   For the atlas volumes the landmarks compared against are the held-out
%   ones (validation and test animals), which the network has not seen.
%
%   Name-value options
%     'Tolerance'  distance at which a point counts as finding a landmark,
%                  voxels (default 6, i.e. 120 um)
%     'Plots'      write the figures (default true)
%
%   See also LMEVALUATE, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'Tolerance', 6, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Plots', true, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'ClickSet', 'test', @(x) any(strcmp(x, {'all', 'train', 'val', 'test'})));
parse(ip, varargin{:});
opt = ip.Results;
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

S    = load(file);
det  = model.detect;
xin  = lmNetInput(S.xq, 'dequantize');
x    = xin.^2;                                 % back to tissue units (clipped at 9)
edge = lmEdgeMap(x);
% the network works in atlas orientation; the heatmap is brought back onto
% the stored volume, so everything below is in the coordinates of the file
permvec = [1 2 3];
if isfield(S, 'permvec')
    permvec = S.permvec;
end
H    = lmOrient(lmPredictHeatmap(model.net, lmOrient(S.xq, permvec)), permvec, 'unvolume');
tissue = x > 0.3;
res  = struct('name', S.name, 'kind', S.kind, 'split', S.split);
res.tissuemm3 = nnz(tissue) * 0.02^3;
clear x
%--------------------------------------------------------------------------
% the landmarks to compare against
% An atlas is scored on the landmarks held out of its labels; a sample on
% its own. In a dataset split by click, 'ClickSet' picks which of a sample's
% landmarks: the test ones by default, since the training ones were shown.
trainclicks = zeros(0, 3);
res.clickset = 'all';
if isstruct(S.held)
    sets = {'val', 'test'};
    if any(strcmp(opt.ClickSet, sets)), sets = {opt.ClickSet}; end
    hs     = cellfun(@(f) S.held.(f), sets);
    clicks = cat(1, hs.pts);       snap = cat(1, hs.snap);
    issn   = cat(1, hs.issnapped); Esn  = cat(1, hs.Esnap);
    res.split    = 'held-out';
    res.clickset = strjoin(sets, '+');
    trainclicks  = S.pts;
else
    sel = true(size(S.pts, 1), 1);
    if isfield(S, 'clicksplit') && numel(unique(S.clicksplit)) > 1
        code = struct('train', 1, 'val', 2, 'test', 3);
        if isfield(code, opt.ClickSet)
            sel = S.clicksplit == code.(opt.ClickSet);
            res.clickset = opt.ClickSet;
        end
        trainclicks = S.pts(S.clicksplit == 1, :);
    end
    clicks = S.pts(sel, :); snap = S.snap(sel, :); issn = S.issnapped(sel); Esn = S.Esnap(sel);
end
res.clicks = struct('pts', clicks, 'snap', snap, 'issnapped', issn, 'Esnap', Esn);
%--------------------------------------------------------------------------
% rankings: network score, edge strength alone, random - same edge voxels,
% same thinning, so the only difference is what orders them
exargs = {'Threshold', 0, 'MinE', det.MinE, 'MinDist', det.MinDist};
pn = lmExtractPoints(H, edge, exargs{:});
pe = lmExtractPoints(edge.E .* single(tissue), edge, exargs{:});
rs = RandStream('mt19937ar', 'Seed', 7);
pr = lmExtractPoints(rand(rs, size(H), 'single') .* single(tissue), edge, exargs{:});
res.ranked.net  = [pn.x pn.y pn.z pn.score pn.edge];
res.ranked.edge = [pe.x pe.y pe.z pe.score pe.edge];
res.ranked.rand = [pr.x pr.y pr.z pr.score pr.edge];

for f = {'net', 'edge', 'rand'}
    res.firstrank.(f{1}) = firstRank(res.ranked.(f{1})(:, 1:3), clicks, opt.Tolerance);
end
res.tolerance = opt.Tolerance;

% score the network gives each landmark: best value within 2 voxels
Hmax = imdilate(H, strel('sphere', 2));
ci   = min(max(round(snap), 1), repmat(size(H, [2 1 3]), size(snap, 1), 1));
res.clickscore = double(Hmax(sub2ind(size(H), ci(:, 2), ci(:, 1), ci(:, 3))));
clear Hmax
% reference: scores over the edge voxels of the tissue
cand = find(edge.ridge & tissue & edge.E >= det.MinE);
cand = cand(1:max(1, floor(numel(cand) / 2e5)):end);
res.refscore = double(H(cand));
res.refedge  = double(edge.E(cand));
%--------------------------------------------------------------------------
% the cloud at the default threshold
keep    = pn.score >= det.Threshold;
res.pts = pn(keep, :);
writetable(res.pts, fullfile(outdir, [S.name '_points.csv']), 'Delimiter', ';');
res.npts = nnz(keep);
res.recall = mean(res.firstrank.net <= res.npts);
[~, dnn] = knnsearch(res.ranked.net(keep, 1:3), clicks);
res.clickdist = dnn;
%--------------------------------------------------------------------------
% the same for the landmarks the network was trained on
res.recalltrain = NaN;
if ~isempty(trainclicks) && any(keep)
    [~, dtr] = knnsearch(res.ranked.net(keep, 1:3), trainclicks);
    res.recalltrain = mean(dtr <= opt.Tolerance);
end
%--------------------------------------------------------------------------
if opt.Plots
    % figures in atlas orientation, so the three views are the anatomical ones
    vn = {'coronal', 'horizontal', 'sagittal'};
    if startsWith(S.kind, 'cord')
        vn = {'longitudinal, dim 1', 'longitudinal, dim 2', 'transverse'};
    end
    pc = res.pts;
    if height(pc) > 0
        q = lmOrient([pc.x pc.y pc.z], permvec, 'points2canon', size(S.xq));
        pc.x = q(:, 1); pc.y = q(:, 2); pc.z = q(:, 3);
    end
    shown = lmOrient([clicks; trainclicks], permvec, 'points2canon', size(S.xq));
    lmPlotSaliency(lmOrient(xin, permvec), lmOrient(H, permvec), pc, shown, fullfile(outdir, S.name), ...
        'ViewNames', vn, 'Name', sprintf('%s (%s): %d points, %.0f%% of %d %s landmarks within %g voxels', ...
        S.name, S.kind, res.npts, 100 * res.recall, size(clicks, 1), res.clickset, opt.Tolerance));
end
end

%==========================================================================
function fr = firstRank(P, clicks, tol)
% number of best-first points needed before one is within tol of each click
fr = inf(size(clicks, 1), 1);
if isempty(P) || isempty(clicks)
    return
end
idx = rangesearch(P, clicks, tol);
for k = 1:numel(idx)
    if ~isempty(idx{k})
        fr(k) = min(idx{k});
    end
end
end

