function results = lmEvaluate(datasetdir, modelfile, outdir, varargin)
%LMEVALUATE Calibrate and evaluate the landmark network across samples.
%
%   RESULTS = LMEVALUATE(DATASETDIR, MODELFILE, OUTDIR) runs the model saved
%   by LMTRAINNETWORK over volumes of the dataset written by LMBUILDDATASET
%   and writes, into OUTDIR, a point cloud and two figures per volume (see
%   LMEVALUATESAMPLE) and these summary figures:
%
%     summary_recall.png    how many user landmarks are found as the cloud
%                           grows, per sample, against two references built
%                           from the same edge voxels: ranked by edge strength
%                           alone, and in random order
%     summary_samples.png   per sample, at the default threshold: landmarks
%                           found, cloud size, distance from each landmark to
%                           the nearest point
%     summary_edges.png     edge strength under the detected points, under the
%                           user landmarks, and over all edge voxels
%     summary_training.png  training and validation loss
%     summary_sections.png  the 2D path: single sections of a few samples run
%                           on their own through LMDETECTLANDMARKS, as a
%                           stand-alone image would be, with the points found
%                           on them and the user landmarks on that section
%
%   Section samples (sectioned brains, kind 'section') in the requested
%   splits are scored afterwards, one section at a time, by
%   LMEVALUATESECTIONS; their numbers are saved in evaluation_sections.mat.
%   They take no part in the calibration: the threshold is the one set on
%   the validation volumes, so the sections show how well it carries over to
%   single 2D images.
%
%   It works in two steps. First the detection defaults are set, from data the
%   network was not trained on, and stored in the model file (model.detect):
%
%     MinE       the edge strength below which 'EdgeQuantile' of the training
%                landmarks fall, so nearly every edge a user accepted is kept
%     Threshold  the score at which 'ClickRecall' of the validation users'
%                landmarks have a detected point within 'Tolerance' voxels.
%                The point cloud is meant to contain the user landmarks, so
%                this is what fixes its size.
%
%   Then every requested volume is evaluated with those defaults.
%
%   Name-value options
%     'Splits'        which volumes to run: any of 'val', 'test', 'train'
%                     (default {'val', 'test'}); the atlases always run
%     'ClickRecall'   fraction of validation landmarks the default threshold
%                     must recover (default 0.9)
%     'EdgeQuantile'  see MinE above (default 0.02)
%     'Calibrate'     set the detection defaults (default true). false keeps
%                     the ones already stored in the model, e.g. to evaluate
%                     further samples with the same threshold.
%     'UseSaved'      redraw the summary figures from OUTDIR/evaluation.mat
%                     if it exists, without running the samples again
%                     (default false)
%     'Tolerance'     how close a point must be to count as finding a landmark,
%                     voxels (default 6, i.e. 120 um: points are kept at
%                     least MinDist = 4 voxels apart, so a tighter tolerance
%                     cannot be met everywhere)
%
%     'Samples'       names of the volumes to run, instead of 'Splits'
%     'CalibrationSamples'  for a dataset split by click (LMBUILDDATASET,
%                     'SplitBy'), which has no validation animals: the
%                     threshold is set on the validation landmarks of this
%                     many brains, spread over the list (default 8). The
%                     volumes are then scored on their test landmarks, and
%                     the recall on their training landmarks is reported
%                     next to it.
%
%   See also LMEVALUATESAMPLE, LMTRAINNETWORK, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'Splits', {'val', 'test'}, @iscell);
addParameter(ip, 'ClickRecall', 0.9, @(x) isscalar(x) && x > 0 && x <= 1);
addParameter(ip, 'EdgeQuantile', 0.02, @(x) isscalar(x) && x >= 0 && x < 1);
addParameter(ip, 'Tolerance', 6, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Calibrate', true, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'UseSaved', false, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'Samples', {}, @iscell);
addParameter(ip, 'CalibrationSamples', 8, @(x) isscalar(x) && x >= 1);
parse(ip, varargin{:});
opt = ip.Results;
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

L     = load(fullfile(datasetdir, 'index.mat'));
index = L.index;
% section samples are stacks of 2D sections, not volumes: they take no part
% in the calibration and are scored by LMEVALUATESECTIONS at the end
issec    = strcmp(index.kind, 'section');
secindex = index(issec, :);
index    = index(~issec, :);
M     = load(modelfile, 'model');
model = M.model;
isatlas = endsWith(index.kind, 'atlas');
%==========================================================================
% 1. detection defaults
if opt.Calibrate
Es = [];
for ii = find(strcmp(index.split, 'train'))'
    S  = load(index.file{ii}, 'Esnap', 'issnapped');
    Es = [Es; S.Esnap(S.issnapped)]; %#ok<AGROW>
end
model.detect.MinE      = quantile(Es, opt.EdgeQuantile);
model.detect.Threshold = 0;                       % placeholder while calibrating
fprintf('MinE = %.4f (the weakest %.0f%% of training landmark edges fall below it).\n', ...
    model.detect.MinE, 100 * opt.EdgeQuantile);

ival = find(strcmp(index.split, 'val') & ~isatlas)';
calset = 'all';
if isempty(ival)
    % no validation animals: the dataset was split by click. Calibrate on
    % the validation clicks of a spread of the brains instead.
    ib     = find(strcmp(index.kind, 'brain'))';
    ival   = ib(unique(round(linspace(1, numel(ib), min(opt.CalibrationSamples, numel(ib))))));
    calset = 'val';
end
assert(~isempty(ival), 'lmEvaluate:noValidation', 'The dataset has no validation samples.');
fprintf('Calibrating the threshold on %d validation samples...\n', numel(ival));
foundat = [];
for k = 1:numel(ival)
    r  = lmEvaluateSample(model, index.file{ival(k)}, outdir, 'Tolerance', opt.Tolerance, 'Plots', false, ...
        'ClickSet', calset);
    % score the threshold must not exceed for each landmark to be found:
    % that of the first ranked point within tolerance of it (-Inf if none)
    fr = r.firstrank.net;
    s  = -inf(size(fr));
    s(isfinite(fr)) = r.ranked.net(fr(isfinite(fr)), 4);
    foundat = [foundat; s]; %#ok<AGROW>
    fprintf('  %-8s %d landmarks, %.1f%% have an edge point within %g voxels at any threshold\n', ...
        r.name, numel(fr), 100 * mean(isfinite(fr)), opt.Tolerance);
end
foundat = sort(foundat, 'descend');
thr     = foundat(max(1, ceil(opt.ClickRecall * numel(foundat))));
model.detect.Threshold = max(thr, 0);
model.detect.calibration = struct('clickrecall', opt.ClickRecall, 'samples', {index.name(ival)}, ...
    'reachable', mean(isfinite(foundat)), 'edgequantile', opt.EdgeQuantile, 'tolerance', opt.Tolerance);
save(modelfile, 'model', '-v7.3');
fprintf('Threshold = %.4f (recovers %.0f%% of validation landmarks), stored in %s.\n', ...
    model.detect.Threshold, 100 * mean(foundat >= model.detect.Threshold), modelfile);
end
%==========================================================================
% 2. evaluation
if ~isempty(opt.Samples)
    irun = find(ismember(index.name, opt.Samples))';
else
    irun = find(ismember(index.split, opt.Splits) | isatlas)';
end
savedfile = fullfile(outdir, 'evaluation.mat');
if opt.UseSaved && exist(savedfile, 'file')
    R = load(savedfile);
    results = R.results;
else
results = cell(numel(irun), 1);
for k = 1:numel(irun)
    tic;
    results{k} = lmEvaluateSample(model, index.file{irun(k)}, outdir, 'Tolerance', opt.Tolerance, ...
        'ClickSet', 'test');
    r = results{k};
    fprintf('%-12s %-10s %6d points (%.0f /mm^3), %4d %s landmarks, %.1f%% within %g voxels; training landmarks %.1f%%  [%.0f s]\n', ...
        r.name, r.kind, r.npts, r.npts / r.tissuemm3, size(r.clicks.pts, 1), r.clickset, ...
        100 * r.recall, opt.Tolerance, 100 * r.recalltrain, toc);
end
results = cat(1, results{:});
    save(fullfile(outdir, 'evaluation.mat'), 'results', '-v7.3');
end
%==========================================================================
plotRecall(results, model, fullfile(outdir, 'summary_recall.png'));
plotSamples(results, model, fullfile(outdir, 'summary_samples.png'));
plotEdges(results, model, fullfile(outdir, 'summary_edges.png'));
plotTraining(model, fullfile(outdir, 'summary_training.png'));
plotSections(index(irun, :), model, fullfile(outdir, 'summary_sections.png'));
%==========================================================================
% 3. section samples (sectioned brains), each section on its own
isrun = find(ismember(secindex.split, opt.Splits))';
if ~isempty(isrun)
    sectionresults = cell(numel(isrun), 1);
    for k = 1:numel(isrun)
        r = lmEvaluateSections(model, secindex.file{isrun(k)}, outdir, 'Tolerance', opt.Tolerance);
        fprintf('%-12s %-10s %-8s %3d sections, %5.0f points per section, %4d landmarks, AUC %.3f, %.1f%% within %g pixels (edge %.1f%%, random %.1f%%)\n', ...
            r.name, 'section', r.split, r.nsections, mean(r.npts), r.nclicks, r.auc, 100 * r.recall, ...
            opt.Tolerance, 100 * r.recalledge, 100 * r.recallrand);
        sectionresults{k} = r;
    end
    sectionresults = cat(1, sectionresults{:}); %#ok<NASGU>
    save(fullfile(outdir, 'evaluation_sections.mat'), 'sectionresults', '-v7.3');
end
end

%==========================================================================
function plotRecall(results, model, fn)
n  = numel(results);
nc = min(n, 8);
nr = ceil(n / nc);
f  = figure('Visible', 'off', 'Position', [0 0 440 * nc 360 * nr + 60], 'Color', 'w');
tl = tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
cols = struct('net', [0.85 0.2 0.1], 'edge', [0.15 0.4 0.8], 'rand', [0.5 0.5 0.5]);
for k = 1:n
    r  = results(k);
    ax = nexttile(tl); hold(ax, 'on');
    dens = logspace(0, log10(max(size(r.ranked.net, 1) / r.tissuemm3, 2)), 60);
    for f1 = {'rand', 'edge', 'net'}
        fr  = r.firstrank.(f1{1});
        rec = arrayfun(@(d) mean(fr <= d * r.tissuemm3), dens);
        plot(ax, dens, 100 * rec, '-', 'Color', cols.(f1{1}), 'LineWidth', 1.6);
    end
    xline(ax, r.npts / r.tissuemm3, ':k');
    set(ax, 'XScale', 'log'); ylim(ax, [0 100]); grid(ax, 'on');
    title(ax, sprintf('%s (%s)', r.name, r.split), 'Interpreter', 'none');
    if k == 1
        legend(ax, {'random edge voxels', 'strongest edges', 'network', 'default threshold'}, ...
            'Location', 'northwest', 'FontSize', 7);
    end
end
xlabel(tl, 'points kept per mm^3 of tissue');
ylabel(tl, sprintf('user landmarks within %g voxels of a point (%%)', results(1).tolerance));
title(tl, sprintf('Landmarks found as the cloud grows (threshold %.3f at the dotted line)', model.detect.Threshold));
exportgraphics(f, fn, 'Resolution', 120);
close(f);
end

%--------------------------------------------------------------------------
function plotSamples(results, model, fn)
n     = numel(results);
names = arrayfun(@(r) sprintf('%s (%s)', r.name, r.split), results, 'UniformOutput', false);
f  = figure('Visible', 'off', 'Position', [0 0 1900 900], 'Color', 'w');
tl = tiledlayout(f, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl); hold(ax, 'on');
rn = 100 * [results.recall]';
re = arrayfun(@(r) 100 * mean(r.firstrank.edge <= r.npts), results);
rr = arrayfun(@(r) 100 * mean(r.firstrank.rand <= r.npts), results);
barh(ax, 1:n, [rr re rn], 'grouped');
ax.ColorOrder = [0.6 0.6 0.6; 0.15 0.4 0.8; 0.85 0.2 0.1];
set(ax, 'YTick', 1:n, 'YTickLabel', names, 'YDir', 'reverse', 'TickLabelInterpreter', 'none'); ylim(ax, [0.5 n + 0.5]);
xlim(ax, [0 100]); grid(ax, 'on');
xlabel(ax, sprintf('user landmarks within %g voxels of a point (%%)', results(1).tolerance));
legend(ax, {'random edge voxels', 'strongest edges', 'network'}, 'Location', 'southoutside', 'Orientation', 'horizontal');
title(ax, 'Landmarks found, same number of points');

ax = nexttile(tl);
barh(ax, 1:n, [results.npts]' ./ [results.tissuemm3]', 'FaceColor', [0.85 0.2 0.1]);
set(ax, 'YTick', 1:n, 'YTickLabel', [], 'YDir', 'reverse'); ylim(ax, [0.5 n + 0.5]); grid(ax, 'on');
for k = 1:n
    text(ax, results(k).npts / results(k).tissuemm3, k, sprintf('  %d', results(k).npts), 'FontSize', 8);
end
xlabel(ax, 'points per mm^3 of tissue (labels: number of points)');
title(ax, sprintf('Cloud size at threshold %.3f', model.detect.Threshold));

ax = nexttile(tl); hold(ax, 'on');
for k = 1:n
    d = results(k).clickdist * 20;
    q = quantile(d, [0.25 0.5 0.75 0.9]);
    plot(ax, q([1 3]), [k k], '-', 'Color', [0.85 0.2 0.1], 'LineWidth', 5);
    plot(ax, q(2), k, 'o', 'MarkerFaceColor', 'w', 'MarkerEdgeColor', 'k', 'MarkerSize', 6);
    plot(ax, q(4), k, '|', 'Color', 'k', 'MarkerSize', 9);
end
set(ax, 'YTick', 1:n, 'YTickLabel', [], 'YDir', 'reverse'); ylim(ax, [0.5 n + 0.5]); grid(ax, 'on');
xlabel(ax, 'distance from a user landmark to the nearest point (\mum)');
title(ax, 'median (circle), quartiles (bar), 90th percentile (tick)');
exportgraphics(f, fn, 'Resolution', 120);
close(f);
end

%--------------------------------------------------------------------------
function plotEdges(results, model, fn)
n  = numel(results);
nc = min(n, 8);
nr = ceil(n / nc);
f  = figure('Visible', 'off', 'Position', [0 0 440 * nc 330 * nr + 60], 'Color', 'w');
tl = tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
ed = logspace(-2.3, 0, 45);
for k = 1:n
    r  = results(k);
    ax = nexttile(tl); hold(ax, 'on');
    histogram(ax, r.refedge, ed, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0.5 0.5 0.5], 'LineWidth', 1.3);
    if any(r.clicks.issnapped)
        histogram(ax, r.clicks.Esnap(r.clicks.issnapped), ed, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0 0.6 0], 'LineWidth', 1.3);
    end
    histogram(ax, r.pts.edge, ed, 'Normalization', 'probability', 'DisplayStyle', 'stairs', 'EdgeColor', [0.85 0.2 0.1], 'LineWidth', 1.6);
    xline(ax, model.detect.MinE, ':k');
    set(ax, 'XScale', 'log'); grid(ax, 'on');
    title(ax, sprintf('%s (%s)', r.name, r.split), 'Interpreter', 'none');
    if k == 1
        legend(ax, {'all edge voxels', 'user landmarks (snapped)', 'detected points', 'MinE'}, 'Location', 'northwest', 'FontSize', 7);
    end
end
xlabel(tl, 'edge strength (relative contrast per voxel)');
ylabel(tl, 'fraction');
title(tl, 'Contrast of the edges the points sit on');
exportgraphics(f, fn, 'Resolution', 120);
close(f);
end


%--------------------------------------------------------------------------
function plotTraining(model, fn)
lg = model.log;
f  = figure('Visible', 'off', 'Position', [0 0 900 500], 'Color', 'w');
ax = axes(f); hold(ax, 'on');
sm = movmean(lg.loss, 100);
plot(ax, lg.iter, lg.loss, '-', 'Color', [0.8 0.8 0.8]);
plot(ax, lg.iter, sm, '-', 'Color', [0.15 0.4 0.8], 'LineWidth', 1.6);
plot(ax, lg.valiter, lg.valloss, 'o-', 'Color', [0.85 0.2 0.1], 'LineWidth', 1.6, 'MarkerFaceColor', 'w');
set(ax, 'YScale', 'log'); grid(ax, 'on');
xlabel(ax, 'iteration'); ylabel(ax, 'weighted cross-entropy per voxel');
legend(ax, {'training, per batch', 'training, running mean of 100', 'validation (fixed patches)'}, 'Location', 'northeast');
title(ax, 'Training of the landmark network');
exportgraphics(f, fn, 'Resolution', 120);
close(f);
end

%--------------------------------------------------------------------------
function plotSections(tab, model, fn)
% single sections, each handled as a stand-alone 2D image
isb  = find(~endsWith(tab.kind, 'atlas'));
pick = [isb(1:min(3, end)); find(endsWith(tab.kind, 'atlas'))];
n    = numel(pick);
f  = figure('Visible', 'off', 'Position', [0 0 2400 620 * n], 'Color', 'w');
tl = tiledlayout(f, n, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
plane = {'perpendicular to dim 1 (coronal in a brain)', 'perpendicular to dim 2 (horizontal)', ...
    'perpendicular to dim 3 (sagittal)'};
cmap  = turbo(256);
for ii = 1:n
    S = load(tab.file{pick(ii)});
    if isstruct(S.held)
        clicks = [S.held.val.pts; S.held.test.pts];
    else
        clicks = S.pts;
    end
    permvec = [1 2 3];
    if isfield(S, 'permvec'), permvec = S.permvec; end
    x   = lmNetInput(lmOrient(S.xq, permvec), 'dequantize').^2;        % atlas orientation, tissue units
    arr = lmOrient(clicks, permvec, 'points2canon', size(S.xq));
    arr = arr(:, [2 1 3]);                                             % [dim1 dim2 dim3]
    for k = 1:3
        sidx = mode(round(arr(:, k)));
        idx  = {':', ':', ':'}; idx{k} = sidx;
        im   = squeeze(x(idx{:}));
        pts  = lmDetectLandmarks(im, model, 'Verbose', false);
        oth  = setdiff(1:3, k);
        sel  = abs(arr(:, k) - sidx) <= 2;
        ax   = nexttile(tl, (ii - 1) * 3 + k);
        imagesc(ax, sqrt(im), [0 max(quantile(sqrt(im(:)), 0.998), 0.5)]);
        colormap(ax, gray); axis(ax, 'image', 'off'); hold(ax, 'on');
        if height(pts) > 0
            cl  = [min(pts.score) max(quantile(pts.score, 0.98), min(pts.score) + eps)];
            col = cmap(round(1 + 255 * min(max((pts.score - cl(1)) / (cl(2) - cl(1)), 0), 1)), :);
            scatter(ax, pts.x, pts.y, 10, col, 'filled');
        end
        plot(ax, arr(sel, oth(2)), arr(sel, oth(1)), 'o', 'Color', [0 1 0], 'MarkerSize', 10, 'LineWidth', 1.2);
        title(ax, sprintf('%s, section %d %s: %d points from this image alone', tab.name{pick(ii)}, sidx, plane{k}, height(pts)), ...
            'Interpreter', 'none', 'FontSize', 8);
    end
end
title(tl, 'Single sections run as stand-alone 2D images: points (colour = score) and the user landmarks within 2 slices (green circles)');
exportgraphics(f, fn, 'Resolution', 110);
close(f);
end
