function [x, info] = lmNormalizeVolume(vol)
%LMNORMALIZEVOLUME Bring a 20 um volume onto the intensity scale of the landmark net.
%
%   X = LMNORMALIZEVOLUME(VOL) returns VOL as single with the background at 0
%   and the typical tissue voxel at 1:
%
%       X = max(VOL - background, 0) / (median tissue - background)
%
%   Sample and surround are separated with an Otsu threshold on the
%   log-scaled intensities, which works for light-sheet volumes and for atlas
%   templates alike. The background is the most common grey level below that
%   threshold, the tissue level the median above it. Everything is estimated
%   on a regular subsample of the volume.
%
%   [X, INFO] = ... also returns the levels in the units of VOL
%   (INFO.background, INFO.tissue, INFO.threshold).
%
%   See also LMNETINPUT, LMEDGEMAP.

step = max(1, floor(numel(vol) / 2e6));
v    = single(vol(1:step:end));
v    = v(:);

lo   = min(v);
lv   = log(v - lo + 1);
lims = quantile(lv, [0.001 0.999]);        % a few saturated voxels must not stretch the range
if lims(2) <= lims(1)
    error('lmNormalizeVolume:flat', 'The volume is constant.');
end
t01  = graythresh((min(max(lv, lims(1)), lims(2)) - lims(1)) / (lims(2) - lims(1)));
thr  = exp(lims(1) + t01 * (lims(2) - lims(1))) + lo - 1;

below = v(v <= thr);
if numel(below) < 0.02 * numel(v)
    bg = lo;                               % hardly any surround in the volume
else
    edges = linspace(min(below), max(below) + eps(max(below)), 257);
    [~, imax] = max(histcounts(below, edges));
    bg = 0.5 * (edges(imax) + edges(imax + 1));
    if max(below) == min(below)
        bg = min(below);
    end
end
tissue = median(v(v > thr));
if ~(tissue > bg)
    error('lmNormalizeVolume:noTissue', 'Could not separate tissue from background.');
end

x    = max(single(vol) - bg, 0) / (tissue - bg);
info = struct('background', bg, 'tissue', tissue, 'threshold', thr);
end
