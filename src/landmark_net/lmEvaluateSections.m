function res = lmEvaluateSections(model, file, outdir, varargin)
%LMEVALUATESECTIONS Run the landmark network on the sections of a section sample and score it.
%
%   RES = LMEVALUATESECTIONS(MODEL, FILE, OUTDIR) applies MODEL (from
%   LMTRAINNETWORK, with detection defaults from LMEVALUATE) to every page of
%   the section file FILE (kind 'section', from LMBUILDDATASET), one section
%   at a time as a stand-alone 2D image, the way LMDETECTLANDMARKS treats an
%   image, and compares the result with the user's landmarks on that section.
%   A section is a single plane: there is no second or third slicing
%   direction to average over, which is what makes this harder than a volume.
%
%   RES holds, pooled over all sections of the sample:
%     auc        ranking of the user landmarks (snapped) against all tissue
%                edge pixels (ridge, intensity > 0.3, edge > 0.015) by the
%                heatmap, best value within 2 pixels, as for the volumes
%     recall     fraction of landmarks with a detected point within
%                'Tolerance' pixels on their section, at the model's default
%                threshold
%     recalledge, recallrand   the same for clouds of the same size per
%                section made of the strongest edges, or of edge pixels in
%                random order
%     npts       points per section at the default threshold (vector)
%     nclicks    landmarks
%   and writes OUTDIR/<name>_section_NNN.png for the 'Plots' sections with
%   the most landmarks: the section, the user landmarks and detected points,
%   and the heatmap.
%
%   Name-value options
%     'Tolerance'  pixels (default 6, i.e. 120 um, as for the volumes)
%     'Plots'      number of sections to draw (default 4; 0 for none)
%     'Tag'        text added to figure titles and file names (default '')
%
%   See also LMEVALUATE, LMEVALUATESAMPLE, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'Tolerance', 6, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Plots', 4, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Tag', '', @(x) ischar(x) || isstring(x));
parse(ip, varargin{:});
opt = ip.Results;
if ~exist(outdir, 'dir')
    mkdir(outdir);
end
if ischar(model) || isstring(model)
    M = load(model, 'model'); model = M.model;
end
S   = load(file);
det = model.detect;
Nsec = size(S.xq, 3);
tag  = char(opt.Tag);

cs = cell(Nsec, 1); rsc = cell(Nsec, 1);
fr = cell(Nsec, 3); npts = zeros(Nsec, 1);
store = cell(Nsec, 1);
for k = 1:Nsec
    s = S.pts(:, 3) == k;
    xin = lmNetInput(S.xq(:, :, k), 'dequantize');
    x   = xin.^2;
    if ~any(x(:) > 0.3), continue; end
    edge   = lmEdgeMap(x);
    H      = lmPredictHeatmap(model.net, S.xq(:, :, k));
    tissue = x > 0.3;
    % ranking against the edge pixels of the tissue
    Hd   = imdilate(H, strel('disk', 2));
    cand = find(edge.ridge & tissue & edge.E >= 0.015);
    rsc{k} = double(Hd(cand));
    sn   = S.snap(s & S.issnapped, 1:2);
    cs{k} = double(Hd(sub2ind(size(H), sn(:, 2), sn(:, 1))));
    % clouds: network score, edge strength, random order; same thinning
    exargs = {'Threshold', 0, 'MinE', det.MinE, 'MinDist', det.MinDist};
    pn = lmExtractPoints(H, edge, exargs{:});
    pe = lmExtractPoints(edge.E .* single(tissue), edge, exargs{:});
    rr = RandStream('mt19937ar', 'Seed', 7 + k);
    pr = lmExtractPoints(rand(rr, size(H), 'single') .* single(tissue), edge, exargs{:});
    clicks = S.pts(s, 1:2);
    npts(k) = nnz(pn.score >= det.Threshold);
    fr{k, 1} = firstRank([pn.x pn.y], clicks, opt.Tolerance);
    fr{k, 2} = firstRank([pe.x pe.y], clicks, opt.Tolerance);
    fr{k, 3} = firstRank([pr.x pr.y], clicks, opt.Tolerance);
    fr{k, 1} = [fr{k, 1}, repmat(npts(k), size(clicks, 1), 1)];
    store{k} = struct('pts', pn(pn.score >= det.Threshold, :), 'H', H);
end
c  = cat(1, cs{:});
r  = cat(1, rsc{:});
r  = r(1:max(1, floor(numel(r) / 3e5)):end);
res = struct('name', S.name, 'split', S.split, 'nsections', Nsec, 'nclicks', size(S.pts, 1));
res.auc = mean(arrayfun(@(v) mean(r < v) + 0.5 * mean(r == v), c));
F  = cat(1, fr{:, 1});
res.recall     = mean(F(:, 1) <= F(:, 2));
res.recalledge = mean(cat(1, fr{:, 2}) <= F(:, 2));
res.recallrand = mean(cat(1, fr{:, 3}) <= F(:, 2));
res.npts = npts;
res.clickscore = c;
%--------------------------------------------------------------------------
if opt.Plots > 0
    nper = accumarray(S.pts(:, 3), 1, [Nsec 1]);
    [~, order] = sort(nper, 'descend');
    for k = sort(order(1:min(opt.Plots, Nsec)))'
        if isempty(store{k}), continue; end
        plotSection(S, k, store{k}, res, opt, tag, fullfile(outdir, ...
            sprintf('%s_section_%03d%s.png', S.name, k, tag)));
    end
end
end

%==========================================================================
function fr = firstRank(P, clicks, tol)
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
function plotSection(S, k, st, res, opt, tag, fn)
xin = lmNetInput(S.xq(:, :, k), 'dequantize');
s   = S.pts(:, 3) == k;
clicks = S.pts(s, 1:2);
pts = st.pts;
found = false(size(clicks, 1), 1);
if ~isempty(pts)
    [~, d] = knnsearch([pts.x pts.y], clicks);
    found = d <= opt.Tolerance;
end
lim = double([0 max(quantile(xin(:), 0.998), 0.5)]);
f  = figure('Visible', 'off', 'Position', [0 0 2400 720], 'Color', 'w');
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
imagesc(ax, xin, lim); colormap(ax, gray); axis(ax, 'image', 'off');
title(ax, sprintf('%s section %d (%s), 20 um pixels', S.name, k, S.split), 'Interpreter', 'none');
ax = nexttile(tl);
imagesc(ax, xin, lim); colormap(ax, gray); axis(ax, 'image', 'off'); hold(ax, 'on');
if ~isempty(pts)
    scatter(ax, pts.x, pts.y, 9, [1 0.6 0], 'filled', 'MarkerEdgeColor', 'none');
end
plot(ax, clicks(found, 1), clicks(found, 2), 'o', 'Color', [0 1 0], 'MarkerSize', 9, 'LineWidth', 1.3);
plot(ax, clicks(~found, 1), clicks(~found, 2), 'o', 'Color', [1 0 1], 'MarkerSize', 9, 'LineWidth', 1.3);
title(ax, sprintf('%d detected points (orange); user landmarks found (green) / missed (magenta): %d of %d', ...
    height(pts), nnz(found), numel(found)), 'FontSize', 9);
ax = nexttile(tl);
H = st.H; hmax = max(quantile(H(:), 0.999), 1e-3);
g = mat2gray(xin, lim) * 0.6; a = min(H / hmax, 1);
image(ax, cat(3, g + (1 - g) .* a, g .* (1 - 0.6 * a), g .* (1 - a))); axis(ax, 'image', 'off'); hold(ax, 'on');
plot(ax, clicks(:, 1), clicks(:, 2), 'o', 'Color', [0 1 0], 'MarkerSize', 9, 'LineWidth', 1.1);
title(ax, sprintf('heatmap (red, saturates at %.3f) and user landmarks', hmax), 'FontSize', 9);
title(tl, sprintf('%s%s: sample AUC %.3f, recall %.0f%% within %g px (edge %.0f%%, random %.0f%% at the same counts)', ...
    S.name, tag, res.auc, 100 * res.recall, opt.Tolerance, 100 * res.recalledge, 100 * res.recallrand), ...
    'Interpreter', 'none');
exportgraphics(f, fn, 'Resolution', 100);
close(f);
end
