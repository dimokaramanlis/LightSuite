function res = lmEvaluateSample(model, file, outdir, varargin)
%LMEVALUATESAMPLE Run the landmark network on one dataset volume and score it.
%
%   RES = LMEVALUATESAMPLE(MODEL, FILE, OUTDIR) applies MODEL (from
%   LMTRAINNETWORK) to the dataset volume FILE (from LMBUILDDATASET), compares
%   the result with the user's landmarks and writes into OUTDIR:
%
%     <name>_points.csv   the point cloud at the model's default threshold
%                         (';' separated: x;y;z;score;edge;nx;ny;nz)
%     <name>_slices.png   the three planes with most user landmarks: volume,
%                         user landmarks, detected points, heatmap
%     <name>_cloud.png    the whole point cloud in three projections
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
%                  voxels (default 4, i.e. 80 um)
%     'Plots'      write the figures (default true)
%
%   See also LMEVALUATE, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'Tolerance', 4, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Plots', true, @(x) islogical(x) || isscalar(x));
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
ds = 1;
if isfield(model, 'downsample')
    ds = model.downsample;
end
H    = lmOrient(lmPredictHeatmap(model.net, lmOrient(S.xq, permvec), 'Downsample', ds), permvec, 'unvolume');
tissue = x > 0.3;
res  = struct('name', S.name, 'kind', S.kind, 'split', S.split);
res.tissuemm3 = nnz(tissue) * 0.02^3;
clear x
%--------------------------------------------------------------------------
% the landmarks to compare against
if isstruct(S.held)
    clicks = [S.held.val.pts; S.held.test.pts];
    snap   = [S.held.val.snap; S.held.test.snap];
    issn   = [S.held.val.issnapped; S.held.test.issnapped];
    Esn    = [S.held.val.Esnap; S.held.test.Esnap];
    res.split = 'held-out';
else
    clicks = S.pts; snap = S.snap; issn = S.issnapped; Esn = S.Esnap;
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
if opt.Plots
    plotSlices(S.name, xin, H, clicks, res.pts, fullfile(outdir, [S.name '_slices.png']), res);
    plotCloud(S.name, size(xin), clicks, res.pts, fullfile(outdir, [S.name '_cloud.png']), res);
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

%--------------------------------------------------------------------------
function plotSlices(name, xin, H, clicks, pts, fn, res)
f  = figure('Visible', 'off', 'Position', [0 0 2600 1700], 'Color', 'w');
tl = tiledlayout(f, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
arr = clicks(:, [2 1 3]);                         % [dim1 dim2 dim3]
par = [pts.y pts.x pts.z];
hmax = max(quantile(H(1:53:end), 0.9995), 1e-3);
dimname = {'rows', 'columns', 'planes'};
% dot colour = score, low (blue) to high (red), on the image's own grey scale
cmap   = turbo(256);
dotcol = zeros(height(pts), 3);
if height(pts) > 0
    cl     = [min(pts.score) max(quantile(pts.score, 0.98), min(pts.score) + eps)];
    dotcol = cmap(round(1 + 255 * min(max((pts.score - cl(1)) / (cl(2) - cl(1)), 0), 1)), :);
end
for idim = 1:3
    sidx = mode(round(arr(:, idim)));
    oth  = setdiff(1:3, idim);
    switch idim
        case 1, im = squeeze(xin(sidx, :, :)); hm = squeeze(max(H(max(sidx-1,1):min(sidx+1,end), :, :), [], 1));
        case 2, im = squeeze(xin(:, sidx, :)); hm = squeeze(max(H(:, max(sidx-1,1):min(sidx+1,end), :), [], 2));
        case 3, im = xin(:, :, sidx);          hm = max(H(:, :, max(sidx-1,1):min(sidx+1,end)), [], 3);
    end
    selc = abs(arr(:, idim) - sidx) <= 2;
    selp = abs(par(:, idim) - sidx) <= 1.5;
    lim  = [0 max(quantile(im(:), 0.998), 0.5)];

    ax = nexttile(tl, idim);
    imagesc(ax, im, lim); colormap(ax, gray); axis(ax, 'image', 'off'); hold(ax, 'on');
    scatter(ax, par(selp, oth(2)), par(selp, oth(1)), 14, dotcol(selp, :), 'filled', 'MarkerEdgeColor', 'none');
    plot(ax, arr(selc, oth(2)), arr(selc, oth(1)), 'o', 'Color', [0 1 0], 'MarkerSize', 11, 'LineWidth', 1.3);
    title(ax, sprintf('%s, %s = %d: detected points within 1.5 voxels (dots), user landmarks within 2 (green circles)', ...
        name, dimname{idim}, sidx), 'Interpreter', 'none', 'FontSize', 9);

    ax2 = nexttile(tl, 3 + idim);
    g   = mat2gray(im, lim) * 0.6;
    a   = min(hm / hmax, 1);
    image(ax2, cat(3, g + (1 - g) .* a, g .* (1 - 0.6 * a), g .* (1 - a)));
    axis(ax2, 'image', 'off'); hold(ax2, 'on');
    plot(ax2, arr(selc, oth(2)), arr(selc, oth(1)), 'o', 'Color', [0 1 0], 'MarkerSize', 11, 'LineWidth', 1.3);
    title(ax2, sprintf('network heatmap (red, saturates at %.3f), max over 3 slices', hmax), 'FontSize', 9);
end
title(tl, sprintf('%s (%s, %s): %d points, %d user landmarks, %.0f%% of them within %g voxels of a point', ...
    name, res.kind, res.split, res.npts, size(clicks, 1), 100 * res.recall, res.tolerance), 'Interpreter', 'none');
exportgraphics(f, fn, 'Resolution', 110);
close(f);
end

%--------------------------------------------------------------------------
function plotCloud(name, sz, clicks, pts, fn, res)
f  = figure('Visible', 'off', 'Position', [0 0 2400 900], 'Color', 'w');
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
P  = [pts.x pts.y pts.z];
lab = {'x (columns)', 'y (rows)', 'z (planes)'};
lims = sz([2 1 3]);
pairs = [1 2; 3 2; 1 3];
[~, io] = sort(pts.score);
for k = 1:3
    a = pairs(k, 1); b = pairs(k, 2);
    ax = nexttile(tl);
    scatter(ax, P(io, a), P(io, b), 3, pts.score(io), 'filled'); hold(ax, 'on');
    plot(ax, clicks(:, a), clicks(:, b), 'o', 'Color', [0 0.75 0], 'MarkerSize', 4, 'LineWidth', 0.8);
    axis(ax, 'equal'); xlim(ax, [0 lims(a)]); ylim(ax, [0 lims(b)]);
    set(ax, 'YDir', 'reverse', 'Color', [0.1 0.1 0.1]);
    xlabel(ax, lab{a}); ylabel(ax, lab{b}); colormap(ax, turbo);
    if ~isempty(pts.score)
        clim(ax, [min(pts.score) max(quantile(pts.score, 0.98), min(pts.score) + eps)]);
    end
end
cb = colorbar(ax); cb.Label.String = 'score';
title(tl, sprintf('%s (%s, %s): %d points (colour = score), user landmarks in green; voxels of 20 um', ...
    name, res.kind, res.split, res.npts), 'Interpreter', 'none');
exportgraphics(f, fn, 'Resolution', 110);
close(f);
end
