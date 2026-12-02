function [ptcloud, info] = extractTissueCloud(vol, varargin)
%EXTRACTTISSUECLOUD Point cloud of the surface and the inner edges of a brain volume.
%
%   PTCLOUD = EXTRACTTISSUECLOUD(VOL) returns the points the automatic
%   initialisation matches between a sample and the atlas
%   (initializeRegistration). VOL is a 3D image of any numeric class and
%   any intensity scale. Points are [x y z] = [column row plane], in voxels.
%
%   The tissue is told from the background first, and points are taken from
%   the tissue only:
%     1. Background level and noise are measured on the dark part of the
%        image (median and scaled median absolute deviation of the voxels
%        below Otsu's threshold of the log intensities). A voxel is tissue
%        if, after smoothing, it exceeds the background by 'NoiseFactor'
%        times the noise and by 'ContrastFraction' of the difference
%        between typical tissue and background. Streaks thinner than about
%        2 % of the tissue size (stripes of the light sheet, debris) and
%        specks smaller than 0.1 % of the tissue are dropped, and gaps
%        narrower than about 6 % of the tissue size (ventricles, dark
%        nuclei, narrow sulci) are closed: their borders count as edges
%        inside the brain. With a 'Mask' the gaps of the mask are closed
%        in the same way.
%     2. Intensities are replaced by their rank among the tissue voxels,
%        from 0.5 (darkest) to 1 (brightest), and the outside is 0. The
%        edge strength of a voxel is the gradient of this image, smoothed
%        with a Gaussian of 'ScaleFraction' times the cube root of the
%        tissue volume. It is large on the surface of the tissue and on
%        edges inside it, whatever the scale, offset or contrast curve of
%        the image, and single bright cells or tracer cannot dominate.
%     3. The 'EdgeFraction' of the voxels with the largest edge strength,
%        taken separately near the surface and deeper inside so that
%        neither crowds out the other, are the cloud, thinned at random to
%        'MaxPoints'.
%   Because the threshold of step 1 follows the measured noise, a noisy
%   background (MRI), a background of zeros or a constant, and a camera
%   offset are all handled without preparing the image.
%
%   PTCLOUD = EXTRACTTISSUECLOUD(VOL, 'Mask', MASK) skips step 1: MASK
%   (logical, size of VOL) is the tissue.
%   This is how the atlas is treated (MASK = annotation > 0), so that both
%   clouds are made by the same rule.
%
%   Options (name, default)
%     'Mask'              []     see above
%     'MaxPoints'         3e5    largest number of points returned
%     'EdgeFraction'      0.25   see step 3
%     'NoiseFactor'       4      see step 1
%     'ContrastFraction'  0.1    see step 1
%     'ScaleFraction'     0.01   see step 2
%     'Denoise'           true without a mask, false with one: remove
%                                isolated points (pcdenoise)
%
%   [PTCLOUD, INFO] = ... also returns INFO with the fields background,
%   noise, threshold (intensities of VOL), tissuefraction (of the volume),
%   tissuesize (cube root of the tissue volume, voxels), innershare (share
%   of the points deeper inside than the surface layer), candidates (points
%   before thinning) and mask (the tissue).
%
%   An error is raised if no plausible tissue is found (less than 0.5 % or
%   more than 95 % of the volume, or fewer than 2000 points), because a
%   registration started from such a cloud fails later with a message that
%   does not name the cause.
%
%   See also EXTRACTREGISTRATIONCLOUDS, INITIALIZEREGISTRATION.

ip = inputParser;
addParameter(ip, 'Mask', [], @(x) isempty(x) || islogical(x));
addParameter(ip, 'MaxPoints', 3e5, @isscalar);
addParameter(ip, 'EdgeFraction', 0.25, @isscalar);
addParameter(ip, 'InnerShare', 0.35, @isscalar);
addParameter(ip, 'NoiseFactor', 4, @isscalar);
addParameter(ip, 'ContrastFraction', 0.1, @isscalar);
addParameter(ip, 'ScaleFraction', 0.01, @isscalar);
addParameter(ip, 'Denoise', [], @(x) isempty(x) || islogical(x));
parse(ip, varargin{:});
opt = ip.Results;
if isempty(opt.Denoise)
    opt.Denoise = isempty(opt.Mask);
end
stream = RandStream('mt19937ar', 'Seed', 1);        % repeatable, global stream untouched

v    = single(vol);
sz   = size(v);
info = struct('background', 0, 'noise', 0, 'threshold', 0);
%--------------------------------------------------------------------------
% 1. tissue
if isempty(opt.Mask)
    sub  = v(1:max(1, floor(numel(v) / 2e6)):end);
    sub  = sub(isfinite(sub));
    cap  = quantile(sub, 0.999);                     % tracer, saturated voxels
    lo   = min(sub);
    lsub = log(min(sub, cap) - lo + 1);
    lthr = graythresh(lsub / max(lsub)) * max(lsub);
    dark = sub(lsub <= lthr);
    lit  = sub(lsub > lthr);
    if isempty(dark) || isempty(lit)
        error('extractTissueCloud:flat', 'The volume has no contrast: tissue and background cannot be told apart.');
    end
    info.background = median(dark);
    info.noise      = 1.4826 * median(abs(dark - info.background));
    contrast        = median(lit) - info.background;
    info.threshold  = info.background + max(opt.NoiseFactor * info.noise, opt.ContrastFraction * contrast);
    mask = imgaussfilt3(min(v, cap), 1, 'Padding', 'symmetric') > info.threshold;
    % streaks and threads thinner than about 2 % of the tissue are not brain
    % (stripes of the light sheet, debris), nor are specks
    rad  = max(round(0.01 * nnz(mask) ^ (1/3)), 1);
    [x, y, z] = ndgrid(-rad:rad);
    mask = imopen(mask, x .^ 2 + y .^ 2 + z .^ 2 <= rad ^ 2);
    mask = bwareaopen(mask, max(round(1e-3 * nnz(mask)), 1), 6);
else
    mask = opt.Mask;
    if ~isequal(size(mask), sz)
        error('extractTissueCloud:mask', 'The mask must have the size of the volume.');
    end
end
% Gaps narrower than about 6 % of the tissue size (ventricles, dark nuclei,
% unlabelled tissue between labelled parts, narrow sulci) are part of the
% brain: their borders are edges inside it, not its surface.
rad  = max(round(0.03 * nnz(mask) ^ (1/3)), 1);
mask = bwdist(mask) <= rad;
mask = bwdist(~mask) > rad;
mask = imfill(mask, 'holes');
ntissue             = nnz(mask);
info.tissuefraction = ntissue / numel(mask);
info.tissuesize     = ntissue ^ (1/3);
if info.tissuefraction < 0.005 || info.tissuefraction > 0.95
    error('extractTissueCloud:tissue', ['Tissue was found in %.1f %% of the volume (background %g, noise %g, ' ...
        'threshold %g): the brain cannot be told from the background.'], ...
        100 * info.tissuefraction, info.background, info.noise, info.threshold);
end
%--------------------------------------------------------------------------
% 2. edge strength
% Intensities are replaced by their rank among the tissue voxels, from 0.5
% (darkest) to 1 (brightest), and the outside is 0. The image then looks
% the same whatever the scale, offset or contrast curve of the microscope,
% and single bright cells or tracer cannot dominate.
tv       = sort(v(mask));
tv       = tv(round(linspace(1, numel(tv), 2001)));
[tv, iu] = unique(tv);
rk       = (iu - 1) / 2000;
if isscalar(tv)
    u = single(mask);
else
    u = 0.5 + 0.5 * interp1(double(tv), rk, double(min(max(v, tv(1)), tv(end))));
    u = single(u);
    u(~mask) = 0;
end
clear v
sigma    = max(opt.ScaleFraction * info.tissuesize, 1);
strength = imgradient3(imgaussfilt3(u, sigma, 'Padding', 'symmetric'));
clear u
%--------------------------------------------------------------------------
% 3. points: the strongest edges of the surface layer and, separately, the
% strongest edges deeper inside, in fixed proportion ('InnerShare'), so that
% neither crowds out the other
idx      = find(mask);
s        = strength(idx);
clear strength
dist     = bwdist(~mask);
deep     = dist(idx) > 2 * sigma + 2;
clear dist
keep     = false(size(idx));
ntotal   = opt.EdgeFraction * numel(idx);
share    = [1 - opt.InnerShare, opt.InnerShare];
for part = 0:1
    k = find(deep == part);
    n = min(round(share(part + 1) * ntotal), numel(k));
    if n > 0
        [~, order]        = maxk(s(k), n);
        keep(k(order))    = true;
    end
end
info.innershare = mean(deep(keep));
idx      = idx(keep);
[r, c, p] = ind2sub(sz, idx);
X        = [c, r, p];
% points on the border of the volume are cut tissue, not surface
nrem     = max(floor(min(sz) / 100), 1);
keep     = X(:, 1) >= nrem & X(:, 1) <= sz(2) - nrem & X(:, 2) >= nrem & X(:, 2) <= sz(1) - nrem & ...
    X(:, 3) >= nrem & X(:, 3) <= sz(3) - nrem;
X        = X(keep, :);
info.candidates = size(X, 1);
if size(X, 1) > opt.MaxPoints
    X = X(sort(randperm(stream, size(X, 1), opt.MaxPoints)), :);
end
ptcloud  = pointCloud(single(X));
if opt.Denoise
    ptcloud = pcdenoise(ptcloud);
end
info.mask = mask;
if ptcloud.Count < 2000
    error('extractTissueCloud:points', 'Only %d points were found (tissue in %.1f %% of the volume).', ...
        ptcloud.Count, 100 * info.tissuefraction);
end
end
