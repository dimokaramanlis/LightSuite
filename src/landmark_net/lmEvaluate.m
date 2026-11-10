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
%                     must recover (default 0.95)
%     'EdgeQuantile'  see MinE above (default 0.02)
%     'Tolerance'     voxels (default 4)
%
%   See also LMEVALUATESAMPLE, LMTRAINNETWORK, LMDETECTLANDMARKS.

ip = inputParser;
addParameter(ip, 'Splits', {'val', 'test'}, @iscell);
addParameter(ip, 'ClickRecall', 0.95, @(x) isscalar(x) && x > 0 && x <= 1);
addParameter(ip, 'EdgeQuantile', 0.02, @(x) isscalar(x) && x >= 0 && x < 1);
addParameter(ip, 'Tolerance', 4, @(x) isscalar(x) && x > 0);
parse(ip, varargin{:});
opt = ip.Results;
if ~exist(outdir, 'dir')
    mkdir(outdir);
end

L     = load(fullfile(datasetdir, 'index.mat'));
index = L.index;
M     = load(modelfile, 'model');
model = M.model;
isatlas = endsWith(index.kind, 'atlas');
%==========================================================================
% 1. detection defaults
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
assert(~isempty(ival), 'lmEvaluate:noValidation', 'The dataset has no validation samples.');
fprintf('Calibrating the threshold on %d validation samples...\n', numel(ival));
foundat = [];
for k = 1:numel(ival)
    r  = lmEvaluateSample(model, index.file{ival(k)}, outdir, 'Tolerance', opt.Tolerance, 'Plots', false);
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
%==========================================================================
% 2. evaluation
irun = find(ismember(index.split, opt.Splits) | isatlas)';
results = cell(numel(irun), 1);
for k = 1:numel(irun)
    tic;
    results{k} = lmEvaluateSample(model, index.file{irun(k)}, outdir, 'Tolerance', opt.Tolerance);
    r = results{k};
    fprintf('%-12s %-10s %-8s %6d points (%.0f /mm^3), %4d landmarks, %.1f%% within %g voxels  [%.0f s]\n', ...
        r.name, r.kind, r.split, r.npts, r.npts / r.tissuemm3, size(r.clicks.pts, 1), ...
        100 * r.recall, opt.Tolerance, toc);
end
results = cat(1, results{:});
save(fullfile(outdir, 'evaluation.mat'), 'results', '-v7.3');
%==========================================================================
plotRecall(results, model, fullfile(outdir, 'summary_recall.png'));
plotSamples(results, model, fullfile(outdir, 'summary_samples.png'));
plotEdges(results, model, fullfile(outdir, 'summary_edges.png'));
plotTraining(model, fullfile(outdir, 'summary_training.png'));
end

%==========================================================================
function plotRecall(results, model, fn)
n  = numel(results);
nc = min(n, 5);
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
set(ax, 'YTick', 1:n, 'YTickLabel', names, 'YDir', 'reverse', 'TickLabelInterpreter', 'none');
xlim(ax, [0 100]); grid(ax, 'on');
xlabel(ax, sprintf('user landmarks within %g voxels of a point (%%)', results(1).tolerance));
legend(ax, {'random edge voxels', 'strongest edges', 'network'}, 'Location', 'southoutside', 'Orientation', 'horizontal');
title(ax, 'Landmarks found, same number of points');

ax = nexttile(tl);
barh(ax, 1:n, [results.npts]' ./ [results.tissuemm3]', 'FaceColor', [0.85 0.2 0.1]);
set(ax, 'YTick', 1:n, 'YTickLabel', [], 'YDir', 'reverse'); grid(ax, 'on');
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
nc = min(n, 5);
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
