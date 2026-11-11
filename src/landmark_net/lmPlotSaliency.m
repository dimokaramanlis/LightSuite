function files = lmPlotSaliency(xin, H, pts, clicks, outprefix, varargin)
%LMPLOTSALIENCY Figures of a saliency map and its point cloud, several planes per view.
%
%   FILES = LMPLOTSALIENCY(XIN, H, PTS, CLICKS, OUTPREFIX) writes three PNG
%   figures for one volume and returns their paths:
%
%     <OUTPREFIX>_saliency.png  the saliency map over the anatomy. One row per
%                               view, several planes per row, spread evenly
%                               through the tissue. The map is drawn in the
%                               magma colormap on top of the grey image and
%                               fades out where it is low, so the anatomy
%                               stays visible.
%     <OUTPREFIX>_points.png    the same planes with the detected points
%                               within 'PointSlab' voxels of each plane,
%                               coloured by score (magma).
%     <OUTPREFIX>_cloud.png     the whole cloud projected along each
%                               dimension.
%   User landmarks within 'ClickSlab' voxels of a plane are drawn as cyan
%   circles in the first two figures, and all of them in the projections.
%
%   All inputs are in atlas orientation (see LMORIENT), so that the three
%   views are the anatomical ones: slices perpendicular to dimension 1 are
%   coronal, to dimension 2 horizontal, to dimension 3 sagittal.
%     XIN     volume on the scale of LMNETINPUT (single or quantised uint16)
%     H       saliency map, same size
%     PTS     table from LMEXTRACTPOINTS with x, y, z, score ([] for none)
%     CLICKS  N x 3 user landmarks [x y z] ([] for none)
%
%   Layout: the figures are laid out with PANEL so that the images fill them.
%   Every image keeps equal axes (a voxel is square), and the height of each
%   row is set from the shape of that view's images, so no space is lost
%   between or around the tiles. The name of the view and the plane index
%   are written inside each image.
%
%   Name-value options
%     'Name'       title of the figures (default '')
%     'ViewNames'  names of the three views (default {'coronal',
%                  'horizontal', 'sagittal'})
%     'NumPlanes'  planes per view (default 6)
%     'ClickSlab'  voxels (default 3)
%     'PointSlab'  voxels (default 1.5)
%     'MaxScore'   saliency at which the colormap saturates (default: the
%                  99.9th percentile of H in tissue, at least 0.05)
%     'Width'      width of the figures in pixels (default 2400)
%
%   See also LMEVALUATESAMPLE, LMMAGMA, LMDETECTLANDMARKS, PANEL.

ip = inputParser;
addParameter(ip, 'Name', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'ViewNames', {'coronal', 'horizontal', 'sagittal'}, @(x) iscell(x) && numel(x) == 3);
addParameter(ip, 'NumPlanes', 6, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'ClickSlab', 3, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'PointSlab', 1.5, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MaxScore', [], @(x) isempty(x) || isscalar(x));
addParameter(ip, 'Width', 2400, @(x) isscalar(x) && x > 0);
parse(ip, varargin{:});
opt = ip.Results;

if isa(xin, 'uint16')
    xin = lmNetInput(xin, 'dequantize');
end
sz     = size(xin);
np     = opt.NumPlanes;
cmap   = lmMagma(256);
cyan   = [0.2 1 1];
tissue = xin > 0.55;                               % about 0.3 of the tissue level
if isempty(opt.MaxScore)
    ht = H(tissue);
    opt.MaxScore = max(double(quantile(ht(1:max(1, floor(numel(ht) / 5e5)):end), 0.999)), 0.05);
end
hmax = opt.MaxScore;
if isempty(clicks)
    clicks = zeros(0, 3);
end
carr = clicks(:, [2 1 3]);                         % [dim1 dim2 dim3]
if isempty(pts)
    parr = zeros(0, 3); pscore = zeros(0, 1);
else
    parr = [pts.y pts.x pts.z]; pscore = pts.score;
end
pcol = cmap(round(1 + 255 * min(max(pscore / hmax, 0), 1)), :);

% crop every view to the tissue, so the tiles are not mostly background
box = zeros(3, 2);
for k = 1:3
    ext = find(squeeze(any(tissue, setdiff(1:3, k))));
    if isempty(ext), ext = [1; sz(k)]; end
    box(k, :) = [max(ext(1) - 4, 1) min(ext(end) + 4, sz(k))];
end
planes = zeros(3, np);
for k = 1:3
    q = linspace(box(k, 1), box(k, 2), np + 2);
    planes(k, :) = round(q(2:end-1));
end
glim = [0 max(double(quantile(xin(1:max(1, floor(numel(xin) / 1e6)):end), 0.999)), 0.5)];

% size of a tile of view k: rows and columns are the two other dimensions
tileh = zeros(1, 3); tilew = zeros(1, 3);
for k = 1:3
    oth = setdiff(1:3, k);
    tileh(k) = diff(box(oth(1), :)) + 1;
    tilew(k) = diff(box(oth(2), :)) + 1;
end
barfrac = 0.025;                                   % colour bar strip on the right
% a view whose tiles are much wider than high (the long axis of a cord) gets
% one tile per row, so that it is not shrunk to a sliver
ncol    = np * ones(1, 3);
ncol(tilew ./ tileh > 3) = 1;
nrow    = np ./ ncol;
cellw   = opt.Width * (1 - barfrac) ./ ncol;       % width of a tile on screen
rowh    = nrow .* cellw .* tileh ./ tilew;         % so each view is this high
toph    = 34;                                      % title strip, pixels

files = {[char(outprefix) '_saliency.png'], [char(outprefix) '_points.png'], [char(outprefix) '_cloud.png']};
%--------------------------------------------------------------------------
for mode = 1:2
    % a figure larger than the screen is not laid out reliably, so draw it
    % scaled down to fit and export at a proportionally higher resolution
    fh = sum(rowh) + toph;
    sc = min([1, 1800 / opt.Width, 940 / fh]);
    f  = figure('Visible', 'off', 'Color', 'k', 'Units', 'pixels', 'Position', [0 0 opt.Width * sc, fh * sc], ...
        'InvertHardcopy', 'off');
    p  = panel(f);
    p.pack('h', {1 - barfrac, barfrac});
    p(1).pack('v', num2cell(rowh / sum(rowh)));
    for k = 1:3
        p(1, k).pack(nrow(k), ncol(k));
    end
    p.units  = 'mm';
    p.margin = [0.3 0.3 17 * sc, toph * sc * 25.4 / get(0, 'ScreenPixelsPerInch')];
    p.de.margin = 0.4 * sc;

    for k = 1:3
        oth = setdiff(1:3, k);
        r1  = box(oth(1), 1):box(oth(1), 2);
        r2  = box(oth(2), 1):box(oth(2), 2);
        for j = 1:np
            s   = planes(k, j);
            idx = {':', ':', ':'}; idx{k} = s; idx{oth(1)} = r1; idx{oth(2)} = r2;
            g   = min(max((squeeze(xin(idx{:})) - glim(1)) / (glim(2) - glim(1)), 0), 1);
            ax  = p(1, k, ceil(j / ncol(k)), 1 + mod(j - 1, ncol(k))).select();
            if mode == 1
                % saliency: the strongest value within a voxel of the plane
                idx3 = idx; idx3{k} = max(s - 1, 1):min(s + 1, sz(k));
                h   = squeeze(max(H(idx3{:}), [], k));
                v   = min(max(double(h) / hmax, 0), 1);
                col = reshape(cmap(round(1 + 255 * v), :), [size(v) 3]);
                a   = v .^ 0.6;                    % low saliency lets the anatomy through
                image(ax, 'XData', r2([1 end]), 'YData', r1([1 end]), ...
                    'CData', (1 - a) .* (0.75 * repmat(double(g), 1, 1, 3)) + a .* col);
            else
                image(ax, 'XData', r2([1 end]), 'YData', r1([1 end]), 'CData', 0.75 * repmat(double(g), 1, 1, 3));
            end
            hold(ax, 'on');
            if mode == 2
                sel  = find(abs(parr(:, k) - s) <= opt.PointSlab);
                [~, io] = sort(pscore(sel));        % best on top
                sel  = sel(io);
                scatter(ax, parr(sel, oth(2)), parr(sel, oth(1)), 7 * sc^2, pcol(sel, :), 'filled');
            end
            selc = abs(carr(:, k) - s) <= opt.ClickSlab;
            plot(ax, carr(selc, oth(2)), carr(selc, oth(1)), 'o', 'Color', cyan, 'MarkerSize', 6 * sc, 'LineWidth', 0.9 * sc);
            set(ax, 'YDir', 'reverse', 'DataAspectRatio', [1 1 1], 'Visible', 'off', ...
                'XLim', [r2(1) - 0.5, r2(end) + 0.5], 'YLim', [r1(1) - 0.5, r1(end) + 0.5]);
            text(ax, r2(1) + 2, r1(1) + 2, sprintf('%s %d', opt.ViewNames{k}, s), 'Color', 'w', ...
                'FontSize', 8 * sc, 'VerticalAlignment', 'top');
        end
    end
    if mode == 1
        what = 'saliency map';
        lab  = 'saliency';
    else
        what = sprintf('%d detected points, those within %g voxels of each plane', size(parr, 1), opt.PointSlab);
        lab  = 'score of a point';
    end
    colourBar(p(2).select(), cmap, hmax, lab, sc);
    annotation(f, 'textbox', [0 1 - toph / fh 1 toph / fh], 'String', ...
        sprintf('%s: %s; user landmarks within %g voxels in cyan', opt.Name, what, opt.ClickSlab), ...
        'Color', 'w', 'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'FontSize', 12 * sc, 'Interpreter', 'none');
    exportgraphics(f, files{mode}, 'Resolution', round(110 / sc), 'BackgroundColor', 'k');
    close(f);
end
%--------------------------------------------------------------------------
% the whole cloud, projected along each dimension: same height, widths from
% the shape of each projection
long = max(tilew ./ tileh) > 3;                    % elongated sample: stack the projections
if long
    fw = opt.Width;
    ch = min(fw * (1 - barfrac) * tileh ./ tilew, 0.25 * fw);
    ph = sum(ch);
else
    ph = 900;
    pw = ph * tilew ./ tileh;
    fw = sum(pw) / (1 - barfrac);
end
sc   = min([1, 1800 / fw, 940 / (ph + toph)]);
f    = figure('Visible', 'off', 'Color', 'k', 'Units', 'pixels', 'Position', [0 0 fw * sc, (ph + toph) * sc], ...
    'InvertHardcopy', 'off');
p    = panel(f);
if long
    p.pack('h', {1 - barfrac, barfrac});
    p(1).pack('v', num2cell(ch / ph));
else
    p.pack('h', [num2cell(pw / fw), {barfrac}]);
end
p.units  = 'mm';
p.margin = [0.3 0.3 17 * sc, toph * sc * 25.4 / get(0, 'ScreenPixelsPerInch')];
p.de.margin = 0.6 * sc;
[~, io] = sort(pscore);
for k = 1:3
    oth = setdiff(1:3, k);
    if long, ax = p(1, k).select(); else, ax = p(k).select(); end
    scatter(ax, parr(io, oth(2)), parr(io, oth(1)), 2 * sc^2, pcol(io, :), 'filled'); hold(ax, 'on');
    plot(ax, carr(:, oth(2)), carr(:, oth(1)), 'o', 'Color', cyan, 'MarkerSize', 3 * sc, 'LineWidth', 0.6 * sc);
    set(ax, 'YDir', 'reverse', 'DataAspectRatio', [1 1 1], 'Color', 'k', 'XTick', [], 'YTick', [], ...
        'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3], 'Box', 'on', ...
        'XLim', box(oth(2), :) + [-0.5 0.5], 'YLim', box(oth(1), :) + [-0.5 0.5]);
    text(ax, box(oth(2), 1) + 3, box(oth(1), 1) + 3, sprintf('all %s planes, projected', opt.ViewNames{k}), ...
        'Color', 'w', 'FontSize', 9 * sc, 'VerticalAlignment', 'top');
end
if long, axb = p(2).select(); else, axb = p(4).select(); end
colourBar(axb, cmap, hmax, 'score of a point', sc);
annotation(f, 'textbox', [0 1 - toph / (ph + toph) 1 toph / (ph + toph)], 'String', ...
    sprintf('%s: %d points; user landmarks in cyan', opt.Name, size(parr, 1)), ...
    'Color', 'w', 'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontSize', 12 * sc, 'Interpreter', 'none');
exportgraphics(f, files{3}, 'Resolution', round(110 / sc), 'BackgroundColor', 'k');
close(f);
end

%==========================================================================
function colourBar(ax, cmap, hmax, lab, sc)
% a vertical strip of the colormap with its scale on the right
image(ax, 'XData', 0.5, 'YData', [0 hmax], 'CData', reshape(cmap, [], 1, 3));
set(ax, 'YDir', 'normal', 'XLim', [0 3.2], 'YLim', [0 hmax], 'Visible', 'off', 'Clipping', 'off');
% the scale is written as text: panel manages the fonts of axis labels, and
% they come out at the wrong size on a figure drawn scaled down
step = 10 ^ floor(log10(hmax)) * 2;
if hmax / step > 6, step = step * 2.5; elseif hmax / step < 2.5, step = step / 2; end
for t = 0:step:hmax
    va = 'middle';
    if t == 0, va = 'bottom'; end
    text(ax, 1.15, t, sprintf('%g', t), 'Color', 'w', 'FontSize', 8 * sc, 'VerticalAlignment', va, ...
        'Clipping', 'off');
end
text(ax, 2.6, hmax / 2, lab, 'Color', 'w', 'FontSize', 9 * sc, 'Rotation', 90, ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
