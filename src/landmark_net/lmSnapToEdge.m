function [snapped, dist, Esnap, issnapped] = lmSnapToEdge(pts, edge, varargin)
%LMSNAPTOEDGE Move points onto the nearest strong edge voxel.
%
%   [SNAPPED, DIST, ESNAP, ISSNAPPED] = LMSNAPTOEDGE(PTS, EDGE) takes N x 3
%   points [x y z] (1-based voxels) and the struct from LMEDGEMAP, and moves
%   every point to the edge voxel (EDGE.ridge) within reach that maximises
%
%       E * exp(-d^2 / (2 * DistSigma^2))
%
%   with d the distance from the point. A click is placed by eye on a 2D
%   slice, a voxel or two off the boundary it means; this puts it on the
%   boundary, preferring the closest one unless a much stronger one is next to
%   it. SNAPPED are integer voxel coordinates, DIST the distance moved, ESNAP
%   the edge strength there. Points with no edge voxel within reach are only
%   rounded, and flagged false in ISSNAPPED.
%
%   Name-value options
%     'Radius'     reach of the search, voxels (default 3).
%     'DistSigma'  how fast farther edges are discounted (default 1.5).
%     'MinE'       edge voxels weaker than this are not considered (default 0).
%
%   See also LMEDGEMAP.

ip = inputParser;
addParameter(ip, 'Radius', 3, @(v) isscalar(v) && v >= 0);
addParameter(ip, 'DistSigma', 1.5, @(v) isscalar(v) && v > 0);
addParameter(ip, 'MinE', 0, @(v) isscalar(v) && v >= 0);
parse(ip, varargin{:});
opt = ip.Results;

sz = size(edge.E);
N  = size(pts, 1);
snapped   = round(pts);
snapped   = min(max(snapped, 1), repmat(sz([2 1 3]), N, 1));
dist      = zeros(N, 1);
Esnap     = zeros(N, 1);
issnapped = false(N, 1);

R = ceil(opt.Radius);
[ox, oy, oz] = meshgrid(-R:R, -R:R, -R:R);
off = [ox(:) oy(:) oz(:)];

for k = 1:N
    base = round(pts(k, :));
    cand = base + off;
    ok   = all(cand >= 1 & cand <= sz([2 1 3]), 2);
    cand = cand(ok, :);
    d    = sqrt(sum((cand - pts(k, :)).^2, 2));
    keep = d <= opt.Radius;
    cand = cand(keep, :);
    d    = d(keep);
    if isempty(cand)
        continue
    end
    ind  = sub2ind(sz, cand(:, 2), cand(:, 1), cand(:, 3));
    Ek   = double(edge.E(ind));
    good = edge.ridge(ind) & Ek >= opt.MinE;
    if ~any(good)
        ic = sub2ind(sz, snapped(k, 2), snapped(k, 1), snapped(k, 3));
        Esnap(k) = edge.E(ic);
        continue
    end
    score        = Ek .* exp(-d.^2 / (2 * opt.DistSigma^2));
    score(~good) = -inf;
    [~, ib]      = max(score);
    snapped(k, :) = cand(ib, :);
    dist(k)       = d(ib);
    Esnap(k)      = Ek(ib);
    issnapped(k)  = true;
end
end
