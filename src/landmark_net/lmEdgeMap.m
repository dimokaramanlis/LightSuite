function edge = lmEdgeMap(x, varargin)
%LMEDGEMAP Contrast edges of a normalized volume, thinned to one voxel.
%
%   EDGE = LMEDGEMAP(X) finds the intensity edges of X, a volume from
%   LMNORMALIZEVOLUME (background 0, tissue 1), and returns a struct:
%
%     E       single, edge strength: gradient magnitude of the smoothed volume
%             divided by the local intensity, i.e. relative contrast per voxel.
%             Dividing by the local level makes a boundary in dim tissue count
%             as much as the same boundary in bright tissue.
%     ridge   logical, voxels where E is a local maximum along the gradient
%             direction (non-maximum suppression, as in a Canny detector).
%             These are the voxels that sit exactly on an edge.
%     n       int8 [.. 3], unit gradient direction [x y z] times 127, the
%             normal of the edge surface. Only meaningful where E > 0.
%
%   Before differentiating, the volume is median filtered (3x3x3), which
%   removes labelled cell bodies and other single-voxel structures that are
%   not anatomy, and smoothed with a Gaussian.
%
%   Name-value options
%     'Sigma'      Gaussian smoothing before the gradient, voxels (default 1).
%     'LocalSigma' Gaussian scale of the local intensity (default 4).
%     'Floor'      added to the local intensity, in tissue units, so that the
%                  dark surround does not produce edges (default 0.3).
%     'MinE'       voxels with E below this are never ridges (default 0.01).
%
%   See also LMNORMALIZEVOLUME, LMSNAPTOEDGE, LMEXTRACTPOINTS.

ip = inputParser;
addParameter(ip, 'Sigma', 1, @(v) isscalar(v) && v > 0);
addParameter(ip, 'LocalSigma', 4, @(v) isscalar(v) && v > 0);
addParameter(ip, 'Floor', 0.3, @(v) isscalar(v) && v > 0);
addParameter(ip, 'MinE', 0.01, @(v) isscalar(v) && v >= 0);
parse(ip, varargin{:});
opt = ip.Results;

x  = single(x);
xm = medfilt3(x, [3 3 3], 'replicate');
xs = imgaussfilt3(xm, opt.Sigma, 'Padding', 'replicate');
lc = imgaussfilt3(xm, opt.LocalSigma, 'Padding', 'replicate');
clear xm

[gx, gy, gz] = gradient(xs);              % gx along columns (x), gy rows, gz planes
clear xs
gm = sqrt(gx.^2 + gy.^2 + gz.^2);
E  = gm ./ (lc + opt.Floor);
clear lc

gm = max(gm, realmin('single'));
gx = gx ./ gm;  gy = gy ./ gm;  gz = gz ./ gm;
clear gm

% non-maximum suppression along the gradient, on the voxels that can be ridges
sz    = size(E);
cand  = find(E >= opt.MinE);
[r, c, p] = ind2sub(sz, cand);
r = single(r); c = single(c); p = single(p);
nx = gx(cand); ny = gy(cand); nz = gz(cand);
F  = griddedInterpolant(E, 'linear', 'nearest');
Ep = F(r + ny, c + nx, p + nz);
Em = F(r - ny, c - nx, p - nz);
E0 = E(cand);
isr = E0 >= Ep & E0 >= Em & (E0 > Ep | E0 > Em);

ridge       = false(sz);
ridge(cand(isr)) = true;

edge       = struct();
edge.E     = E;
edge.ridge = ridge;
edge.n     = cat(4, int8(round(127 * gx)), int8(round(127 * gy)), int8(round(127 * gz)));
edge.opts  = opt;
end
