function pts = lmExtractPoints(H, edge, varargin)
%LMEXTRACTPOINTS Turn a landmark heatmap into a point cloud that sits on edges.
%
%   PTS = LMEXTRACTPOINTS(H, EDGE) combines the network heatmap H (from
%   LMPREDICTHEATMAP) with the edges of the volume (from LMEDGEMAP) and returns
%   a table with one row per landmark:
%
%     x, y, z      position, 1-based voxels, [x y z] = [col row plane],
%                  refined to sub-voxel precision across the edge
%     score        heatmap value there: the probability that a user would
%                  click this place
%     edge         edge strength there (relative contrast per voxel)
%     nx, ny, nz   unit normal of the edge surface (the intensity gradient)
%
%   For a 2D image (H and EDGE from a 2D input) the table has x, y, score,
%   edge, nx, ny.
%
%   A point is only ever placed on an edge voxel (EDGE.ridge with strength
%   above 'MinE'). The heatmap decides WHICH edge voxels are landmarks; the
%   edge map decides WHERE exactly they are. The heatmap of a network is
%   smooth over a few voxels, so taking its maxima directly would give
%   positions that drift off the boundary - this does not.
%
%   Candidates are taken in order of decreasing score, and a candidate is
%   dropped if a better one lies within 'MinDist' voxels, so the cloud is
%   evenly thinned and its densest parts are where the score is highest.
%
%   Name-value options
%     'Threshold'  lowest score kept (default 0.05)
%     'MinE'       weakest edge kept (default 0.02)
%     'MinDist'    smallest distance between two points, voxels (default 4)
%     'MaxPoints'  keep at most this many, best first (default Inf)
%
%   See also LMDETECTLANDMARKS, LMEDGEMAP, LMPREDICTHEATMAP.

ip = inputParser;
addParameter(ip, 'Threshold', 0.05, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MinE', 0.02, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MinDist', 4, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MaxPoints', Inf, @(x) isscalar(x) && x > 0);
parse(ip, varargin{:});
opt = ip.Results;

assert(isequal(size(H), size(edge.E)), 'lmExtractPoints:size', ...
    'Heatmap and edge map must have the same size.');
is2d = ismatrix(H);
sz   = size(H, 1:3);                             % [rows cols 1] for an image

cand  = find(edge.ridge & edge.E >= opt.MinE & H >= opt.Threshold);
score = H(cand);
[score, isort] = sort(score, 'descend');
cand  = cand(isort);
%--------------------------------------------------------------------------
% greedy thinning: best first, block a ball around every accepted point
R = opt.MinDist;
if R > 0
    c = ceil(R);
    if is2d
        [oy, ox, oz] = ndgrid(-c:c, -c:c, 0);
    else
        [oy, ox, oz] = ndgrid(-c:c, -c:c, -c:c);
    end
    in  = ox.^2 + oy.^2 + oz.^2 < R^2;
    off = [oy(in) ox(in) oz(in)];
    blocked = false(sz);
    keep    = false(numel(cand), 1);
    [rr, cc, pp] = ind2sub(sz, cand);
    nkept = 0;
    for k = 1:numel(cand)
        if blocked(cand(k))
            continue
        end
        keep(k) = true;
        nkept   = nkept + 1;
        q  = [rr(k) cc(k) pp(k)] + off;
        ok = q(:, 1) >= 1 & q(:, 1) <= sz(1) & q(:, 2) >= 1 & q(:, 2) <= sz(2) & ...
             q(:, 3) >= 1 & q(:, 3) <= sz(3);
        blocked(q(ok, 1) + (q(ok, 2) - 1) * sz(1) + (q(ok, 3) - 1) * sz(1) * sz(2)) = true;
        if nkept >= opt.MaxPoints
            break
        end
    end
    cand  = cand(keep);
    score = score(keep);
elseif numel(cand) > opt.MaxPoints
    cand  = cand(1:opt.MaxPoints);
    score = score(1:opt.MaxPoints);
end
%--------------------------------------------------------------------------
% sub-voxel position across the edge: vertex of the parabola through the edge
% strength at the voxel and one voxel to either side along the normal
nd = 3 - is2d;
[r, c, p] = ind2sub(sz, cand);
r = double(r); c = double(c); p = double(p);
n  = zeros(numel(cand), 3);
for d = 1:nd
    if is2d
        ncomp = edge.n(:, :, d);
    else
        ncomp = edge.n(:, :, :, d);
    end
    n(:, d) = double(ncomp(cand)) / 127;
end
nn = sqrt(sum(n.^2, 2));
n  = n ./ max(nn, eps);

F  = griddedInterpolant(edge.E, 'linear', 'nearest');
E0 = double(edge.E(cand));
if is2d
    Ep = double(F(r + n(:, 2), c + n(:, 1)));
    Em = double(F(r - n(:, 2), c - n(:, 1)));
else
    Ep = double(F(r + n(:, 2), c + n(:, 1), p + n(:, 3)));
    Em = double(F(r - n(:, 2), c - n(:, 1), p - n(:, 3)));
end
den   = Em - 2 * E0 + Ep;
delta = 0.5 * (Em - Ep) ./ den;
delta(~(den < 0)) = 0;
delta = min(max(delta, -0.5), 0.5);

x = c + delta .* n(:, 1);
y = r + delta .* n(:, 2);
if is2d
    pts = table(x, y, double(score), E0, n(:, 1), n(:, 2), ...
        'VariableNames', {'x', 'y', 'score', 'edge', 'nx', 'ny'});
else
    z   = p + delta .* n(:, 3);
    pts = table(x, y, z, double(score), E0, n(:, 1), n(:, 2), n(:, 3), ...
        'VariableNames', {'x', 'y', 'z', 'score', 'edge', 'nx', 'ny', 'nz'});
end
end
