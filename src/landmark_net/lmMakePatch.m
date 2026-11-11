function [X, T, W, npos] = lmMakePatch(D, ctr, A, P, varargin)
%LMMAKEPATCH Cut one training patch, with its target heatmap, out of a volume.
%
%   [X, T, W, NPOS] = LMMAKEPATCH(D, CTR, A, P) resamples a patch from the
%   volume D.xq (uint16, see LMNETINPUT) and renders the landmark target for
%   it. P is the patch size: a scalar for a P x P x P cube (3D network), or
%   [P1 P2] for a single P1 x P2 plane (2D network).
%
%   The patch is defined by its centre CTR = [x y z] in the volume and the
%   3 x 3 matrix A, which maps an offset from the patch centre (in patch
%   voxels, [x y z]) to an offset from CTR in the volume. A = eye(3) is a plain
%   crop; rotations, flips, axis swaps and scalings go into A, so a plane can
%   cut the volume at any angle. Voxels that fall outside the volume are 0,
%   the background level. Because the landmarks are carried through the same
%   matrix, the target is rendered directly in the patch at full sharpness -
%   nothing about it is interpolated.
%
%   Inputs in D
%     xq         the volume
%     pos        K x 3 landmark positions [x y z], the positives
%     ign        M x 3 positions that should not count as negatives
%     weak       (optional) L x 3 weak positives: landmarks of many users
%                pooled, each known only to a few voxels (e.g. carried over
%                through a registration). They are rendered as a density.
%     weaksigma  (optional) width of their Gaussians, overriding 'WeakSigma'
%     weakscale  (optional) factor on 'WeakAmplitude' for this volume
%     xextra, chanweight  (optional, planes only) further channels of the
%                same sample, a cell of volumes the size of D.xq, and the
%                weight of each channel [xq, xextra{1}, ...] in the patch
%                (e.g. [0 1] for the second channel alone, [.5 .5] for a
%                blend). Without chanweight the patch is D.xq.
%   Outputs
%     X      patch, single (gpuArray if the GPU is in use), network input
%     T      target in [0 1]: the density of D.weak, and on top of it a
%            Gaussian around each landmark of D.pos, 1 at the voxel nearest
%            to it. For a plane, a landmark slightly off the plane contributes
%            the value its Gaussian has in the plane.
%     W      weight of each voxel as a negative: 0 within 'IgnoreRadius' of a
%            point in D.ign, 1 elsewhere
%     NPOS   number of landmarks whose nearest voxel is inside the patch
%
%   Name-value options
%     'Sigma'         width of the target Gaussian, patch voxels (default 2.5)
%     'IgnoreRadius'  patch voxels (default 5)
%     'WeakAmplitude' what one landmark of D.weak adds to the target at its
%                     centre; the sum over landmarks is capped at 1 (default
%                     0: none)
%     'WeakSigma'     width of those Gaussians, patch voxels (default 4.5)
%     'UseGPU'        resample on the GPU (default true)
%
%   See also LMTRAINNETWORK.

ip = inputParser;
addParameter(ip, 'Sigma', 2.5, @(x) isscalar(x) && x > 0);
addParameter(ip, 'IgnoreRadius', 5, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'WeakAmplitude', 0, @(x) isscalar(x) && x >= 0 && x <= 1);
addParameter(ip, 'WeakSigma', 4.5, @(x) isscalar(x) && x > 0);
addParameter(ip, 'UseGPU', true, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;

if isscalar(P)
    Ps = [P P P];
else
    Ps = [P(1) P(2) 1];
end
sz  = size(D.xq);
mid = (Ps + 1) / 2;                          % patch centre, [row col plane]
midx = mid([2 1 3]);                         % the same as [x y z]
Px   = Ps([2 1 3]);
%--------------------------------------------------------------------------
% where every patch voxel comes from, [x y z] in the volume
[ir, ic, ip3] = ndgrid(single(1:Ps(1)) - mid(1), single(1:Ps(2)) - mid(2), single(1:Ps(3)) - mid(3));
isplane = Ps(3) == 1;
if opt.UseGPU && ~isplane
    ir = gpuArray(ir); ic = gpuArray(ic); ip3 = gpuArray(ip3);
end
A   = single(A);
sx  = ctr(1) + A(1,1) * ic + A(1,2) * ir + A(1,3) * ip3;
sy  = ctr(2) + A(2,1) * ic + A(2,2) * ir + A(2,3) * ip3;
sz3 = ctr(3) + A(3,1) * ic + A(3,2) * ir + A(3,3) * ip3;

if isplane
    % a tilted plane touches few voxels of a thick block: read just those,
    % the 8 neighbours of every pixel, and interpolate between them here
    if isfield(D, 'chanweight') && ~isempty(D.chanweight)
        % several channels of the same sample, mixed
        vols = [{D.xq}, D.xextra(:)'];
        X    = zeros(Ps, 'single');
        for c = find(D.chanweight(:)' ~= 0)
            X = X + single(D.chanweight(c)) * planeInterp(vols{c}, sx, sy, sz3);
        end
        X = X * single(3 / 65535);
    else
        X = planeInterp(D.xq, sx, sy, sz3) * single(3 / 65535);
    end
    if opt.UseGPU, X = gpuArray(X); end
else
    % the part of the volume that is needed
    ext = abs(double(A)) * ((Px(:) - 1) / 2);              % half extent along x y z
    lo  = max(floor(ctr(:) - ext) - 1, 1);
    hi  = min(ceil(ctr(:) + ext) + 1, sz([2 1 3])');
    if any(hi - lo < 1)
        X = zeros(Ps, 'single');
        if opt.UseGPU, X = gpuArray(X); end
    else
        crop = D.xq(lo(2):hi(2), lo(1):hi(1), lo(3):hi(3));
        if opt.UseGPU
            crop = gpuArray(crop);
        end
        crop = single(crop) * single(3 / 65535);
        X = interpn(crop, sy - single(lo(2) - 1), sx - single(lo(1) - 1), sz3 - single(lo(3) - 1), 'linear', 0);
        X = reshape(X, Ps);
    end
end
%--------------------------------------------------------------------------
% landmarks in patch coordinates: offset = A^-1 (p - ctr)
Ainv = inv(double(A));
T    = zeros(Ps, 'single');
W    = ones(Ps, 'single');
npos = 0;
if ~isempty(D.ign) && opt.IgnoreRadius > 0
    R = opt.IgnoreRadius;
    q = (D.ign - ctr) * Ainv' + midx;
    q = q(all(q > -R & q < Px + 1 + R, 2), :);
    if Ps(3) == 1
        % a plane cuts the ball around a point in a disc of radius
        % sqrt(R^2 - dz^2): mark the points by disc radius, grow each group
        q  = q(abs(q(:, 3) - 1) <= R, :);
        rd = round(sqrt(max(R^2 - (q(:, 3) - 1).^2, 0)));
        c  = round(q(:, 1:2));
        in = all(c >= 1 & c <= Px(1:2), 2);
        c  = c(in, :);  rd = rd(in);
        for r = unique(rd)'
            m = false(Ps(1:2));
            m(sub2ind(Ps(1:2), c(rd == r, 2), c(rd == r, 1))) = true;
            if r > 0
                m = bwdist(m) <= r;
            end
            W(m) = 0;
        end
    else
        for k = 1:size(q, 1)
            [rr, cc, pp] = window(q(k, :), R, Ps);
            if isempty(rr), continue; end
            [gr, gc, gp] = ndgrid(rr, cc, pp);
            in = (gr - q(k, 2)).^2 + (gc - q(k, 1)).^2 + (gp - q(k, 3)).^2 <= R^2;
            blk = W(rr, cc, pp);
            blk(in) = 0;
            W(rr, cc, pp) = blk;
        end
    end
end
% weak positives: a density. Every landmark adds a Gaussian of height
% WeakAmplitude, and the sum is capped at 1, so a place many users marked
% counts fully and a place one user marked counts a little.
if opt.WeakAmplitude > 0 && isfield(D, 'weak') && ~isempty(D.weak)
    sw = opt.WeakSigma;
    if isfield(D, 'weaksigma') && ~isempty(D.weaksigma)
        sw = D.weaksigma;
    end
    amp = opt.WeakAmplitude;
    if isfield(D, 'weakscale') && ~isempty(D.weakscale)
        amp = amp * D.weakscale;
    end
    R = ceil(3 * sw);
    q = (D.weak - ctr) * Ainv' + midx;
    q = q(all(q > -R & q < Px + 1 + R, 2), :);
    for k = 1:size(q, 1)
        [rr, cc, pp] = window(q(k, :), R, Ps);
        if isempty(rr), continue; end
        gr = exp(-(rr - q(k, 2)).^2 / (2 * sw^2));
        gc = exp(-(cc - q(k, 1)).^2 / (2 * sw^2));
        gp = exp(-(pp - q(k, 3)).^2 / (2 * sw^2));
        T(rr, cc, pp) = T(rr, cc, pp) + single(amp * (gr(:) .* gc(:)' .* reshape(gp, 1, 1, [])));
    end
    T = min(T, 1);
end
if ~isempty(D.pos)
    R = ceil(3 * opt.Sigma);
    q = (D.pos - ctr) * Ainv' + midx;
    q = q(all(q > -R & q < Px + 1 + R, 2), :);
    for k = 1:size(q, 1)
        [rr, cc, pp] = window(q(k, :), R, Ps);
        if isempty(rr), continue; end
        gr = exp(-(rr - q(k, 2)).^2 / (2 * opt.Sigma^2));
        gc = exp(-(cc - q(k, 1)).^2 / (2 * opt.Sigma^2));
        gp = exp(-(pp - q(k, 3)).^2 / (2 * opt.Sigma^2));
        g  = single(gr(:) .* gc(:)' .* reshape(gp, 1, 1, []));
        T(rr, cc, pp) = max(T(rr, cc, pp), g);
    end
    % the voxel nearest to each landmark is the positive
    c  = round(q);
    in = all(c >= 1 & c <= Px, 2);
    c  = c(in, :);
    T(sub2ind(Ps, c(:, 2), c(:, 1), c(:, 3))) = 1;
    npos = size(unique(c, 'rows'), 1);
end
if opt.UseGPU
    T = gpuArray(T);
    W = gpuArray(W);
end
end

%--------------------------------------------------------------------------
function [rr, cc, pp] = window(q, R, Ps)
% index ranges of the box of half-width R around q = [x y z], clipped to the patch
rr = max(1, floor(q(2) - R)):min(Ps(1), ceil(q(2) + R));
cc = max(1, floor(q(1) - R)):min(Ps(2), ceil(q(1) + R));
pp = max(1, floor(q(3) - R)):min(Ps(3), ceil(q(3) + R));
if isempty(rr) || isempty(cc) || isempty(pp)
    rr = [];
end
end

%--------------------------------------------------------------------------
function v = planeInterp(vol, x, y, z)
% trilinear interpolation of VOL at the points (x, y, z) = (col, row, plane);
% 0 outside the volume, like interpn(..., 'linear', 0)
sz = size(vol);
x0 = floor(x); y0 = floor(y); z0 = floor(z);
fx = x - x0;   fy = y - y0;   fz = z - z0;
in = x0 >= 1 & x0 < sz(2) & y0 >= 1 & y0 < sz(1) & z0 >= 1 & z0 < sz(3);
x0 = x0(in); y0 = y0(in); z0 = z0(in);
fx = fx(in); fy = fy(in); fz = fz(in);
base = double(y0) + (double(x0) - 1) * sz(1) + (double(z0) - 1) * (sz(1) * sz(2));
dx = sz(1); dz = sz(1) * sz(2);
c  = (1 - fy) .* (1 - fx) .* (1 - fz) .* single(vol(base)) ...
   +      fy  .* (1 - fx) .* (1 - fz) .* single(vol(base + 1)) ...
   + (1 - fy) .*      fx  .* (1 - fz) .* single(vol(base + dx)) ...
   +      fy  .*      fx  .* (1 - fz) .* single(vol(base + 1 + dx)) ...
   + (1 - fy) .* (1 - fx) .*      fz  .* single(vol(base + dz)) ...
   +      fy  .* (1 - fx) .*      fz  .* single(vol(base + 1 + dz)) ...
   + (1 - fy) .*      fx  .*      fz  .* single(vol(base + dx + dz)) ...
   +      fy  .*      fx  .*      fz  .* single(vol(base + 1 + dx + dz));
v = zeros(size(x), 'single');
v(in) = c;
end
