function res = lmSliceCutting(sections, spacing, model, varargin)
%LMSLICECUTTING Cutting angle and atlas position of a series of coronal sections.
%
%   RES = LMSLICECUTTING(SECTIONS, SPACING, MODEL) takes an ordered series
%   of coronal sections of one brain and finds the plane each was cut in:
%   one cutting angle for the whole series, a position along the
%   anteroposterior axis for every section, and an affine transform of every
%   section onto its atlas plane. It works on landmark points: those the
%   network finds in every section (LMDETECTLANDMARKS) are matched with
%   those it finds in coronal planes of the Allen template
%   (LMCORONALATLASCLOUD).
%
%   SECTIONS  H x W x N array or 1 x N cell of images, 20 um pixels, rows
%             dorsoventral (dorsal up), columns mediolateral, in cutting
%             order (either direction). The sections need not be aligned
%             with each other; each should be roughly upright.
%   SPACING   approximate distance between consecutive sections in um: a
%             scalar, or N-1 values when they are not equidistant.
%   MODEL     the struct saved by LMTRAINNETWORK, or the path of its file.
%
%   Method
%     1. Coarse position. Every section cloud is laid over every coronal
%        atlas plane (centres and extents matched, scale within 0.8-1.25)
%        and scored by the mean distance between the two clouds, both ways,
%        truncated at 'Trunc' pixels. A dynamic programme then picks one
%        plane per section such that the given order is kept and the gaps
%        stay near SPACING; both cutting directions are tried.
%     2. First transforms. Every section cloud is fitted to the points of
%        its atlas plane with an affine transform by Bayesian coherent point
%        drift (bcpd), each section on its own, from several starts.
%     3. Angle. Two tilts are scanned on a subset of the sections
%        ('ScanSections'): 'AngleRange' in steps of 'CoarseStep', then finer
%        grids around the best pair down to 'AngleStep'. For every pair the
%        sections are fitted (bcpd) to the atlas points on the cuts of that
%        pair, then compared with the atlas at every position, and the
%        dynamic programme of step 1 gives the best ordered positions; the
%        pair with the lowest total wins. Two things keep the transforms
%        from imitating a tilt:
%        - A section is placed by one stretch shared by the whole series
%          and a similarity of its own, not by a free affine. Sections of
%          one brain do share a stretch: on the sectioned brains at hand the
%          dorsoventral scale is 1.1-1.2 times the mediolateral one, in
%          every section of an animal alike.
%        - The grid is worked through from no tilt outwards, and the fits of
%          a pair start from those of its neighbour, so every pair is scored
%          with transforms that belong to it.
%     4. All sections at the angle found: a free affine per section on its
%        cut (bcpd), positions by the dynamic programme, affines once more.
%
%   Accuracy (November 2026)
%     Sections cut from the template itself at 8-15 degrees, each slice
%     rotated, stretched, sheared, shaded and torn on its own: tilt within
%     0-1.5 degrees, position within 15-30 um (median).
%     Seven sectioned brains, against the angle the user set by eye
%     (DETERMINECUTTINGANGLEGUI): dorsoventral tilt off by 1-3 degrees in
%     four, 5-9 in three (the two brains cut at 12-16 degrees come out 6-9
%     short); mediolateral tilt within 3; positions within 50-90 um
%     (median). The automated alignment of the slice module was off by 2-19
%     degrees (median 12) on the same brains. The angles a user stores for
%     different slices of one brain scatter by 1-4 degrees themselves.
%
%   RES is a struct:
%     dvtilt, mltilt  cutting angle in degrees. On the plane of a section
%                 the atlas AP index is ap + tand(mltilt) * (x - cx) +
%                 tand(dvtilt) * (y - cy), x and y the mediolateral and
%                 dorsoventral pixel of the atlas plane and (cx, cy) its
%                 centre: positive dvtilt means the ventral edge lies
%                 further posterior, positive mltilt the right edge of the
%                 image.
%     slicevector the same angle as DETERMINECUTTINGANGLEGUI stores it
%                 (cutting_angle_data.saved_slice_vectors, [AP ML DV]);
%                 checked against the files of seven brains
%     ap          N x 1 AP index (planes of the 20 um template) of every
%                 section at the centre of the atlas plane
%     tform       N x 1 cell of 3 x 3 matrices: [xa; ya; 1] = T * [x; y; 1]
%                 takes a section pixel to the atlas plane pixel
%     direction   +1 if the first section is the most anterior, -1 if not
%     stretch     the shared dorsoventral stretch used in the search
%     cost        N x 1 mean truncated cloud distance of every section (px)
%     poor        N x 1 true where that cost stands out: the fit of that
%                 section is not to be trusted (its position still follows
%                 from the order)
%     valid       N x 1 false for sections with too few points (their
%                 position follows from their neighbours)
%     toatlas     function handle: P = RES.toatlas(k, [x y]) gives the
%                 template voxels [x y z] = [DV AP ML] (the convention of
%                 LMSLICECLICKS) of pixels [x y] of section k
%     clouds      the section point clouds used (N x 1 cell, [x y score])
%     search      diagnostics: the coarse cost (sections x planes) and the
%                 angle grids with their costs
%
%   Name-value options
%     'Atlas'       output of LMCORONALATLASCLOUD (default: computed here,
%                   half a minute with a GPU)
%     'Clouds'      1 x N cell of [x y] or [x y score] section points, to
%                   skip the detection (SECTIONS may then be [])
%     'ImageSize'   [H W] of the sections when only 'Clouds' are given
%     'AngleRange'  largest [dvtilt mltilt] searched, degrees (default [21 12])
%     'AngleStep'   final angle resolution, degrees (default 0.5)
%     'CoarseStep'  resolution of the first scan, degrees (default 3)
%     'ScanSections' number of sections the angle is searched on, spread
%                   evenly over the series (default 16)
%     'ScanTransform' how a section is placed during the angle search:
%                   'shared' (default, see Method), 'similarity' or 'affine'
%     'Direction'   'auto' (default), +1 or -1, see RES.direction
%     'Lambda'      weight of the spacing: cost, in pixels, of a gap that is
%                   off by 100% of SPACING (default 1)
%     'Trunc'       distance at which a point counts as unmatched, pixels
%                   (default 10)
%     'MaxPoints'   most points used per section, best first (default 800)
%     'Tforms'      N x 1 cell of known section-to-atlas-plane transforms;
%                   nothing is fitted then, only angle and positions found
%     'OutlierRatio', 'Gamma'  bcpd -w (default 0.3) and -g (default 1)
%     'Workers'     bcpd fits run side by side (default: all logical cores)
%     'BCPDPath'    bcpd executable (default: bcpd.exe on the MATLAB path)
%     'Verbose'     print progress (default true)
%
%   Takes 3-6 minutes for 30-80 sections, nearly all of it in bcpd (about
%   3,000 fits). bcpd is called directly, not through PCREGISTERBCPD, whose
%   downsampling option makes a fit of a few hundred points take 25 s
%   instead of 0.1 s.
%
%   See also LMCORONALATLASCLOUD, LMDETECTLANDMARKS, DETERMINECUTTINGANGLEGUI.

if ischar(model) || isstring(model)
    L     = load(model, 'model');
    model = L.model;
end
ip = inputParser;
addParameter(ip, 'Atlas', [], @(x) isempty(x) || isstruct(x));
addParameter(ip, 'Clouds', {}, @iscell);
addParameter(ip, 'ImageSize', [], @(x) isempty(x) || numel(x) == 2);
addParameter(ip, 'AngleRange', [21 12], @(x) numel(x) == 2 && all(x >= 0));
addParameter(ip, 'AngleStep', 0.5, @(x) isscalar(x) && x > 0);
addParameter(ip, 'CoarseStep', 3, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Direction', 'auto', @(x) ischar(x) || isscalar(x));
addParameter(ip, 'Lambda', 1, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Trunc', 10, @(x) isscalar(x) && x > 0);
addParameter(ip, 'ScanSections', 16, @(x) isscalar(x) && x >= 2);
addParameter(ip, 'Gamma', 1, @(x) isscalar(x) && x > 0);
addParameter(ip, 'OutlierRatio', 0.3, @(x) isscalar(x) && x >= 0 && x < 1);
addParameter(ip, 'Tforms', {}, @iscell);
addParameter(ip, 'ScanTransform', 'shared', @(x) any(strcmp(x, {'shared', 'similarity', 'affine'})));
addParameter(ip, 'Workers', max([feature('numcores'), str2double(getenv('NUMBER_OF_PROCESSORS'))]), @(x) isscalar(x) && x >= 1);
addParameter(ip, 'MaxPoints', 800, @(x) isscalar(x) && x > 0);
addParameter(ip, 'BCPDPath', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Verbose', true, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;
opt.BCPDPath = char(opt.BCPDPath);
if isempty(opt.BCPDPath)
    opt.BCPDPath = which('bcpd.exe');
end
assert(~isempty(opt.BCPDPath) && isfile(opt.BCPDPath), 'lmSliceCutting:noBCPD', ...
    'The bcpd executable was not found; pass ''BCPDPath''.');
t0 = tic;
%--------------------------------------------------------------------------
% section clouds
if isempty(opt.Clouds)
    if ~iscell(sections)
        sections = squeeze(num2cell(sections, [1 2]));
    end
    N  = numel(sections);
    C  = cell(N, 1);
    sz = zeros(N, 2);
    for s = 1:N
        sz(s, :) = size(sections{s}, 1:2);
        if nnz(sections{s}) < 200 || numel(unique(sections{s}(1:17:end))) < 3
            C{s} = zeros(0, 3);
            continue
        end
        p    = lmDetectLandmarks(sections{s}, model, 'Verbose', false, 'MaxPoints', opt.MaxPoints);
        C{s} = [p.x p.y p.score];
    end
    say(opt, 'Section clouds: %d sections, median %d points, %.0f s.\n', N, round(median(cellfun(@(c) size(c, 1), C))), toc(t0));
else
    C = opt.Clouds(:);
    N = numel(C);
    for s = 1:N
        if size(C{s}, 2) < 3, C{s}(:, 3) = 1; end
        C{s} = sortrows(C{s}, 3, 'descend');
        C{s} = C{s}(1:min(end, opt.MaxPoints), :);
    end
    if isempty(opt.ImageSize)
        m  = max(cell2mat(cellfun(@(c) max([c(:, 1:2); 1 1], [], 1), C, 'UniformOutput', false)), [], 1);
        sz = repmat(ceil(m([2 1])) + ceil(opt.Trunc), N, 1);
    else
        sz = repmat(opt.ImageSize(:)', N, 1);
    end
end
assert(N >= 2, 'lmSliceCutting:few', 'At least two sections are needed.');
valid = cellfun(@(c) size(c, 1) >= 40, C);
assert(nnz(valid) >= 2, 'lmSliceCutting:fewPoints', 'Fewer than two sections have enough landmark points.');
if isscalar(spacing), spacing = repmat(spacing, N - 1, 1); end
spacing = spacing(:);
assert(numel(spacing) == N - 1 && all(spacing > 0), 'lmSliceCutting:spacing', ...
    'SPACING must be a scalar or have one value per gap (%d).', N - 1);
%--------------------------------------------------------------------------
% atlas: points per plane, distance volume, extents per plane
if isempty(opt.Atlas)
    say(opt, 'Atlas clouds (pass ''Atlas'' to skip this)...\n');
    opt.Atlas = lmCoronalAtlasCloud(model, 'Verbose', false);
end
A  = prepareAtlas(opt.Atlas, opt.Trunc);
e  = spacing / (20 * A.step);                 % expected gaps, in planes used
tau = opt.Trunc;
% distance image of every section cloud (for the atlas -> section direction)
Ds = cell(N, 1);
for s = find(valid)'
    m = false(sz(s, :));
    r = min(max(round(C{s}(:, 2)), 1), sz(s, 1)); q = min(max(round(C{s}(:, 1)), 1), sz(s, 2));
    m(r + (q - 1) * sz(s, 1)) = true;
    Ds{s} = min(single(bwdist(m)), tau);
end
%--------------------------------------------------------------------------
% 1. coarse position: no tilt, extents matched
C0 = zeros(N, A.np);
T0 = cell(N, A.np);
for s = find(valid)'
    [C0(s, :), sc, sh] = coarseCost(C{s}, Ds{s}, A, tau);
    T0(s, :) = arrayfun(@(p) extentMap(sc, sh, A, p), 1:A.np, 'UniformOutput', false);
end
[path, direction, tot] = orderedPath(C0, e, opt.Lambda, opt.Direction);
say(opt, 'Coarse positions: AP %d to %d, direction %+d (cost %.2f / %.2f for the two directions), %.0f s.\n', ...
    A.planes(path(1)), A.planes(path(end)), direction, tot(1), tot(2), toc(t0));
T = cell(N, 1);
for s = 1:N
    T{s} = T0{s, path(s)};
    if isempty(T{s}), T{s} = eye(3); end
    if ~strcmp(opt.ScanTransform, 'affine')
        % start from a similarity: one scale, the section centre kept where it was
        kk = sqrt(T{s}(1, 1) * T{s}(2, 2)); cs = median(C{s}(:, 1:2), 1)'; if isempty(C{s}), cs = [0; 0]; end
        T{s} = [kk * eye(2), T{s}(1:2, 1:2) * cs + T{s}(1:2, 3) - kk * cs; 0 0 1];
    end
end
if ~isempty(opt.Tforms), T = opt.Tforms(:); end
search = struct('coarse', C0, 'planes', A.planes, 'coarsepath', path, 'grids', {{}});
%--------------------------------------------------------------------------
% 2. first affines (no tilt), several starts per section
vs  = find(valid)';
ang = [0 0];
% The sections of one brain share a stretch relative to the atlas (on real
% sections the dorsoventral scale is 1.1-1.2 times the mediolateral one, the
% same in every section of an animal). A free affine per section can imitate
% a tilt; a similarity cannot follow that stretch. So during the search a
% section is placed by T = Sg * Sm: one stretch Sg for the whole series and
% a similarity Sm of its own.
shared = strcmp(opt.ScanTransform, 'shared') && isempty(opt.Tforms);
kscan  = 's'; if strcmp(opt.ScanTransform, 'affine'), kscan = 'a'; end
Sg = eye(3);
if shared
    T = fitSections(C, T, vs, path, ang, A, opt, tau, true, 'a');
    [T, Sm, Sg] = sharedShape(T, C, vs, A);
else
    T  = fitSections(C, T, vs, path, ang, A, opt, tau, true, kscan);
    Sm = T;
end
say(opt, 'First affines, %.0f s.\n', toc(t0));
%--------------------------------------------------------------------------
% 3. angle search on a subset of sections. Every angle pair is scored with
%    transforms fitted to its own cuts. The fits are carried from an angle
%    to its neighbours, starting at no tilt and moving outwards, so the
%    transforms of an angle start from those of the angle next to it and
%    not from the untilted solution, which would pull the result to zero.
sub = vs(unique(round(linspace(1, numel(vs), min(numel(vs), opt.ScanSections)))));
ce  = [0; cumsum(e)];
P   = struct('C', {C}, 'Ds', {Ds}, 'A', A, 'sub', sub, 'esub', diff(ce(sub)), 'opt', opt, 'tau', tau, ...
    'Sg', Sg, 'direction', direction, 'hw', ceil(40 / A.step), 'kscan', kscan);
st  = struct('Sm', {Sm(sub)}, 'path', path(sub), 'tot', inf, 'ang', [0 0]);
[st, G] = profileScan(P, [0 0], st, opt.CoarseStep, opt.AngleRange);
search.grids{end+1} = G;
say(opt, 'Coarse angle scan (%d pairs, %d sections): dvtilt %.1f, mltilt %.1f deg, %.0f s.\n', ...
    numel(G.total), numel(sub), st.ang(1), st.ang(2), toc(t0));
fine = unique([opt.CoarseStep / 3, opt.AngleStep], 'stable');
fine = fine(fine < opt.CoarseStep);
for f = 1:numel(fine)
    if shared
        % the stretch again, from affines fitted at the angle found so far
        pf = path; pf(sub) = st.path;
        Tf = T; for j = 1:numel(sub), Tf{sub(j)} = P.Sg * st.Sm{j}; end
        Tf = fitSections(C, Tf, sub, pf, st.ang, A, opt, tau, false, 'a');
        [~, Smf, P.Sg] = sharedShape(Tf, C, sub, A);
        st.Sm = Smf(sub);
    end
    if f == 1, half = opt.CoarseStep - fine(f); else, half = fine(f - 1) - fine(f); end
    half = max(half, fine(f));
    [st, G] = profileScan(P, st.ang, st, fine(f), half * [1 1]);
    search.grids{end+1} = G;
    say(opt, 'Fine scan, step %.2g deg: dvtilt %.1f, mltilt %.1f deg, %.0f s.\n', fine(f), st.ang(1), st.ang(2), toc(t0));
end
ang = st.ang;
Sg  = P.Sg;
%--------------------------------------------------------------------------
% 4. all sections at the angle found: affines on the cuts, then positions
if numel(sub) > 1
    path = round(interp1(sub, st.path, (1:N)', 'linear', 'extrap'));
else
    path = repmat(st.path, N, 1);
end
path = min(max(path, 1), A.np);
for j = 1:numel(sub), T{sub(j)} = Sg * st.Sm{j}; end
T   = fitSections(C, T, vs, path, ang, A, opt, tau, true, 'a');
tab = cell(N, 1);
for s = vs
    tab{s} = sectionTable(C{s}, Ds{s}, T{s}, A, path(s), ceil(40 / A.step), opt.AngleRange, tau);
end
[~, path] = searchAngles(makeGrid(ang, [0 0], 1, opt.AngleRange), tab, A, e, opt, direction, valid);
say(opt, 'Positions: AP %d to %d, %.0f s.\n', A.planes(path(1)), A.planes(path(end)), toc(t0));
%--------------------------------------------------------------------------
% final affines and costs on the final cuts
[T, cost] = fitSections(C, T, vs, path, ang, A, opt, tau, true, 'a');
for s = find(~valid)'
    [~, j] = min(abs(vs - s)); T{s} = T{vs(j)};
end
res = struct();
res.dvtilt    = ang(1);
res.mltilt    = ang(2);
res.ap        = A.planes(path(:))';
res.ap        = res.ap(:);
res.tform     = T;
res.direction = direction;
res.cost      = cost;
res.stretch   = Sg(2, 2);
sv = -[1, -tand(ang(2)), -tand(ang(1))];
res.slicevector = sv / norm(sv);
mc = median(cost, 'omitnan');
res.poor      = cost > mc + 4 * 1.4826 * median(abs(cost - mc), 'omitnan');
res.valid     = valid;
res.clouds    = C;
res.search    = search;
res.center    = [A.cx A.cy];
ap = res.ap; cx = A.cx; cy = A.cy; tm = tand(ang(2)); td = tand(ang(1));
res.toatlas   = @(k, xy) toAtlas(T{k}, ap(k), cx, cy, tm, td, xy);
say(opt, 'Done: dvtilt %.1f, mltilt %.1f deg, %.0f s.\n', ang(1), ang(2), toc(t0));
end

%==========================================================================
function say(opt, varargin)
if opt.Verbose, fprintf(varargin{:}); end
end

%--------------------------------------------------------------------------
function P = toAtlas(T, ap, cx, cy, tm, td, xy)
q = applyT(T, xy);
P = [q(:, 2), ap + tm * (q(:, 1) - cx) + td * (q(:, 2) - cy), q(:, 1)];
end

%--------------------------------------------------------------------------
function q = applyT(T, xy)
q = xy * T(1:2, 1:2)' + T(1:2, 3)';
end

%--------------------------------------------------------------------------
function A = prepareAtlas(atlas, tau)
A.planes = atlas.planes(:)';
A.step   = atlas.step;
A.np     = numel(A.planes);
A.H      = atlas.size(2);
A.W      = atlas.size(3);
A.cx     = (A.W + 1) / 2;
A.cy     = (A.H + 1) / 2;
A.x      = atlas.pts(:, 1);
A.y      = atlas.pts(:, 2);
A.ap     = atlas.pts(:, 3);
A.p      = round((A.ap - A.planes(1)) / A.step) + 1;
A.qs     = 255 / tau;                                    % quantisation of the distances
A.D      = repmat(uint8(255), [A.H, A.W, A.np]);
A.cen    = nan(A.np, 2);
A.half   = nan(A.np, 2);
A.idx    = accumarray(A.p, (1:numel(A.p))', [A.np 1], @(v) {v});
for p = 1:A.np
    i = A.idx{p};
    if numel(i) < 40, A.idx{p} = zeros(0, 1); continue; end
    m = false(A.H, A.W);
    m(min(max(round(A.y(i)), 1), A.H) + (min(max(round(A.x(i)), 1), A.W) - 1) * A.H) = true;
    A.D(:, :, p) = uint8(min(bwdist(m), tau) * A.qs);
    [A.cen(p, :), A.half(p, :)] = extent([A.x(i) A.y(i)]);
end
A.has = ~isnan(A.cen(:, 1))';
end

%--------------------------------------------------------------------------
function [c, h] = extent(xy)
% robust centre and half extent of a cloud
q = quantile(xy, [0.03 0.97], 1);
c = mean(q, 1);
h = max(diff(q, 1, 1) / 2, 1);
end

%--------------------------------------------------------------------------
function T = extentMap(sc, sh, A, p)
% section -> atlas plane p: centres matched, extents matched within limits
if ~A.has(p), T = []; return; end
k = min(max(A.half(p, :) ./ sh, 0.8), 1.25);
T = [k(1) 0 A.cen(p, 1) - k(1) * sc(1); 0 k(2) A.cen(p, 2) - k(2) * sc(2); 0 0 1];
end

%--------------------------------------------------------------------------
function [c, sc, sh] = coarseCost(Cs, Dsec, A, tau)
[sc, sh] = extent(Cs(:, 1:2));
c  = tau * ones(1, A.np);
HW = A.H * A.W;
for p = find(A.has)
    T  = extentMap(sc, sh, A, p);
    q  = applyT(T, Cs(:, 1:2));
    f  = lookup(A.D, round(q(:, 2)) , round(q(:, 1)), p, A.H, A.W, HW) / A.qs;
    i  = A.idx{p};
    b  = ([A.x(i) A.y(i)] - T(1:2, 3)') ./ [T(1, 1) T(2, 2)];
    r  = lookup2(Dsec, round(b(:, 2)), round(b(:, 1)), tau);
    c(p) = (mean(f) + mean(r)) / 2;
end
end

%--------------------------------------------------------------------------
function v = lookup(D, r, q, p, H, W, HW)
% values of the uint8 distance volume (255 outside), as single
ok = r >= 1 & r <= H & q >= 1 & q <= W;
v  = 255 * ones(size(r), 'single');
v(ok) = single(D(r(ok) + (q(ok) - 1) * H + (p - 1) * HW));
end

%--------------------------------------------------------------------------
function v = lookup2(D, r, q, tau)
ok = r >= 1 & r <= size(D, 1) & q >= 1 & q <= size(D, 2);
v  = tau * ones(size(r), 'single');
v(ok) = D(r(ok) + (q(ok) - 1) * size(D, 1));
end

%--------------------------------------------------------------------------
function fix = cutCloud(A, ap0, ang)
% atlas points on the cut through AP index ap0 (at the plane centre)
u   = A.ap - tand(ang(2)) * (A.x - A.cx) - tand(ang(1)) * (A.y - A.cy);
i   = abs(u - ap0) <= A.step / 2;
fix = [A.x(i) A.y(i)];
end

%--------------------------------------------------------------------------
function c = cloudCost(a, b, tau)
% mean truncated nearest-neighbour distance, both ways
[~, d1] = knnsearch(b, a);
[~, d2] = knnsearch(a, b);
c = (mean(min(d1, tau)) + mean(min(d2, tau))) / 2;
end

%--------------------------------------------------------------------------
function [T, cost] = fitSections(C, T, vs, path, ang, A, opt, tau, multi, kind)
% BCPD affine of every section in VS onto its cut; the best of the starts
% (and of the transform it had) is kept
cost = nan(numel(T), 1);
mov = {}; fix = {}; ini = {}; own = [];
for s = vs
    f = cutCloud(A, A.planes(path(s)), ang);
    if size(f, 1) < 40, continue; end
    I = T(s);
    if multi
        % further starts: centres matched at unit scale, and that turned by +-10 deg
        cs = median(C{s}(:, 1:2), 1); cf = median(f, 1);
        for th = [0 -10 10]
            R = [cosd(th) -sind(th); sind(th) cosd(th)];
            I{end+1} = [R, cf' - R * cs'; 0 0 1]; %#ok<AGROW>
        end
    end
    for i = 1:numel(I)
        mov{end+1} = applyT(I{i}, C{s}(:, 1:2)); fix{end+1} = f; ini{end+1} = I{i}; own(end+1) = s; %#ok<AGROW>
    end
end
dT = bcpdAffine(kind, mov, fix, opt);
for s = unique(own)
    js   = find(own == s);
    best = cloudCost(mov{js(1)}, fix{js(1)}, tau);          % the transform it had
    for j = js
        if isempty(dT{j}), continue; end
        T1 = dT{j} * ini{j};
        if ~saneT(T1), continue; end
        c1 = cloudCost(applyT(T1, C{s}(:, 1:2)), fix{j}, tau);
        if c1 < best, best = c1; T{s} = T1; end
    end
    cost(s) = best;
end
end

%--------------------------------------------------------------------------
function [T, Sm, Sg] = sharedShape(T, C, vs, A)
% Replace the affines T by Sg * Sm: Sg one dorsoventral stretch (about the
% centre row of the atlas plane) shared by all sections, the median of what
% the affines ask for, and Sm{s} the similarity that then comes closest to
% the affine of section s.
r = nan(numel(T), 1);
for s = vs
    L = T{s}(1:2, 1:2);
    r(s) = norm(L(2, :)) / norm(L(1, :));
end
r  = median(r, 'omitnan');
Sg = [1 0 0; 0 r (1 - r) * A.cy; 0 0 1];
Sm = T;
for s = vs
    P = C{s}(:, 1:2);
    Q = applyT(Sg \ T{s}, P);
    mp = mean(P, 1); mq = mean(Q, 1);
    Pc = P - mp; Qc = Q - mq;
    [U, D, V] = svd(Qc' * Pc);
    sg = diag([1, sign(det(U * V'))]);
    R  = U * sg * V';
    k  = trace(D * sg) / sum(Pc(:).^2);
    Sm{s} = [k * R, mq' - k * R * mp'; 0 0 1];
    T{s}  = Sg * Sm{s};
end
end

%--------------------------------------------------------------------------
function [best, G] = profileScan(P, centre, st0, step, half)
% Score a grid of angle pairs around CENTRE. Every pair gets transforms
% fitted to its own cuts, started from those of the neighbouring pair one
% step nearer the centre (the grid is worked through in rings).
rng = P.opt.AngleRange;
a = centre(1) + (-ceil(half(1) / step) * step:step:half(1) + 1e-9);
b = centre(2) + (-ceil(half(2) / step) * step:step:half(2) + 1e-9);
a = a(abs(a) <= rng(1) + 1e-9); b = b(abs(b) <= rng(2) + 1e-9);
[~, ia0] = min(abs(a - centre(1))); [~, ib0] = min(abs(b - centre(2)));
na = numel(a); nb = numel(b);
S  = cell(na, nb);
S{ia0, ib0} = evalNode(P, [a(ia0) b(ib0)], st0, {}, {});
[ii, jj] = ndgrid(1:na, 1:nb);
ring = max(abs(ii - ia0), abs(jj - ib0));
ns   = numel(P.sub);
thin = @(p, n) p(1:ceil(size(p, 1) / n):end, :);
Sgi  = inv(P.Sg);
for d = 1:max(ring(:))
    nd  = find(ring == d)';
    mov = cell(numel(nd), ns); fix = mov; par = zeros(numel(nd), 1);
    for n = 1:numel(nd)
        i = ii(nd(n)); j = jj(nd(n));
        pi_ = i - sign(i - ia0) * (abs(i - ia0) == d);
        pj_ = j - sign(j - ib0) * (abs(j - ib0) == d);
        par(n) = sub2ind([na nb], pi_, pj_);
        sp = S{par(n)};
        for q = 1:ns
            s = P.sub(q);
            mov{n, q} = applyT(sp.Sm{q}, P.C{s}(:, 1:2));
            fix{n, q} = cutCloud(P.A, P.A.planes(sp.path(q)), [a(i) b(j)]);
        end
    end
    % a subsample is enough for a transform with a handful of parameters,
    % and a fit costs time in proportion to the product of the cloud sizes
    dT = bcpdAffine(P.kscan, cellfun(@(p) thin(p, 300), mov, 'UniformOutput', false), ...
        cellfun(@(p) thin(applyT(Sgi, p), 400), fix, 'UniformOutput', false), P.opt);
    for n = 1:numel(nd)
        S{nd(n)} = evalNode(P, [a(ii(nd(n))) b(jj(nd(n)))], S{par(n)}, dT(n, :), fix(n, :));
    end
end
tot = cellfun(@(s) s.tot, S);
[~, k] = min(tot(:));
best = S{k};
G = struct('dv', a, 'ml', b, 'total', tot);
end

%--------------------------------------------------------------------------
function st = evalNode(P, ang, par, dT, fix)
% transforms, positions and cost of the subset sections at one angle pair
ns  = numel(P.sub);
Sm  = par.Sm;
big = 4 * P.tau;
Cm  = zeros(ns, P.A.np);
for q = 1:ns
    s   = P.sub(q);
    pts = P.C{s}(:, 1:2);
    if ~isempty(dT) && ~isempty(dT{q}) && size(fix{q}, 1) >= 40
        T1 = P.Sg * dT{q} * par.Sm{q};
        if saneT(T1) && cloudCost(applyT(T1, pts), fix{q}, P.tau) < cloudCost(applyT(P.Sg * par.Sm{q}, pts), fix{q}, P.tau)
            Sm{q} = dT{q} * par.Sm{q};
        end
    end
    tab = sectionTable(P.C{s}, P.Ds{s}, P.Sg * Sm{q}, P.A, par.path(q), P.hw, P.opt.AngleRange, P.tau);
    Cm(q, :) = big;
    Cm(q, tab.pw) = tableCost(tab, P.A, ang, P.tau);
end
[path, ~, t] = orderedPath(Cm, P.esub, P.opt.Lambda, P.direction);
st = struct('Sm', {Sm}, 'path', path, 'tot', min(t) / ns, 'ang', ang);
end

%--------------------------------------------------------------------------
function ok = saneT(T)
% an affine a section can plausibly have: no mirror, moderate scale, shear
% and rotation
L  = T(1:2, 1:2);
[U, S, V] = svd(L);
sv = diag(S);
R  = U * V';
ok = all(isfinite(T(:))) && det(L) > 0 && all(sv > 0.6 & sv < 1.6) && sv(1) / sv(2) < 1.5 && ...
    abs(atan2d(R(2, 1), R(1, 1))) < 40;
end

%--------------------------------------------------------------------------
function dT = bcpdAffine(kind, mov, fix, opt)
% Affine BCPD of many cloud pairs at once. DT{i} is the 3 x 3 transform that
% BCPD applied to MOV{i} ([] where it failed). The pairs are written to a
% temporary folder and handed to 'Workers' command files that run side by
% side; a fit takes about 0.1 s, most of it starting the program.
n  = numel(mov);
dT = cell(size(mov));
if n == 0 || ~isempty(opt.Tforms), return; end
d  = tempname; mkdir(d);
cl = onCleanup(@() rmdir(d, 's'));
use = false(n, 1);
for i = 1:n
    if size(mov{i}, 1) < 20 || size(fix{i}, 1) < 20, continue; end
    use(i) = true;
    writePts(fullfile(d, sprintf('x%d.txt', i)), fix{i});
    writePts(fullfile(d, sprintf('y%d.txt', i)), mov{i});
end
tf = '-Ta'; if kind == 's', tf = '-Tsr'; end
flags = sprintf('%s -r1 -sy -w%g -g%g -c1e-3 -n80 -N5 -q -ux', tf, opt.OutlierRatio, opt.Gamma);
iu = find(use)';
if isempty(iu), return; end
if ispc
    nw = min(opt.Workers, numel(iu));
    for w = 1:nw
        fid = fopen(fullfile(d, sprintf('w%d.bat', w)), 'w');
        fprintf(fid, '@echo off\r\nset OMP_NUM_THREADS=1\r\ncd /d "%s"\r\n', d);
        for i = iu(w:nw:end)
            fprintf(fid, '"%s" -x x%d.txt -y y%d.txt -o o%d_ %s >nul 2>&1\r\n', opt.BCPDPath, i, i, i, flags);
        end
        fprintf(fid, 'echo done> done%d.txt\r\n', w);
        fclose(fid);
    end
    fid = fopen(fullfile(d, 'go.bat'), 'w');
    fprintf(fid, '@echo off\r\n');
    for w = 1:nw
        fprintf(fid, 'start "" /b cmd /c "%s" >nul 2>&1\r\n', fullfile(d, sprintf('w%d.bat', w)));
    end
    fclose(fid);
    system(['"' fullfile(d, 'go.bat') '"']);
    tw = tic;
    while numel(dir(fullfile(d, 'done*.txt'))) < nw && toc(tw) < 60 + 2 * numel(iu)
        pause(0.05);
    end
else
    for i = iu
        system(sprintf('cd "%s" && OMP_NUM_THREADS=1 "%s" -x x%d.txt -y y%d.txt -o o%d_ %s > /dev/null 2>&1', ...
            d, opt.BCPDPath, i, i, i, flags));
    end
end
for i = iu
    f = fullfile(d, sprintf('o%d_y.txt', i));
    if ~exist(f, 'file'), continue; end
    fid = fopen(f, 'r'); reg = fscanf(fid, '%f', [2 Inf])'; fclose(fid);
    if ~isequal(size(reg), size(mov{i})) || any(~isfinite(reg(:))), continue; end
    X = [mov{i} ones(size(reg, 1), 1)];
    B = X \ reg;                                 % the transform BCPD applied, exactly
    if max(abs(X * B - reg), [], 'all') > 0.05, continue; end
    dT{i} = [B'; 0 0 1];
end
end

%--------------------------------------------------------------------------
function writePts(file, p)
fid = fopen(file, 'w');
fprintf(fid, '%.3f\t%.3f\n', p');
fclose(fid);
end

%--------------------------------------------------------------------------
function tab = sectionTable(Cs, Dsec, T, A, p0, hw, range, tau)
% everything about one section that does not depend on the angle
q   = applyT(T, Cs(:, 1:2));
r   = round(q(:, 2)); c = round(q(:, 1));
ok  = r >= 1 & r <= A.H & c >= 1 & c <= A.W;
tab.nout = nnz(~ok);
tab.base = r(ok) + (c(ok) - 1) * A.H;
tab.dx   = q(ok, 1) - A.cx;
tab.dy   = q(ok, 2) - A.cy;
tab.pw   = max(1, p0 - hw):min(A.np, p0 + hw);
% atlas points that can fall on a cut of this window
maxoff = tand(range(1)) * A.H / 2 + tand(range(2)) * A.W / 2;
i   = find(A.ap >= A.planes(tab.pw(1)) - maxoff - A.step & A.ap <= A.planes(tab.pw(end)) + maxoff + A.step);
Ti  = inv(T);
b   = applyT(Ti, [A.x(i) A.y(i)]);
tab.v   = double(lookup2(Dsec, round(b(:, 2)), round(b(:, 1)), tau));
tab.adx = A.x(i) - A.cx;
tab.ady = A.y(i) - A.cy;
tab.aap = A.ap(i);
end

%--------------------------------------------------------------------------
function c = tableCost(tab, A, ang, tau)
% cost of one section at every plane of its window, for one angle pair
tm = tand(ang(2)); td = tand(ang(1));
nw = numel(tab.pw);
HW = A.H * A.W;
% section -> atlas
off = tm * tab.dx + td * tab.dy;
pp  = round((A.planes(tab.pw) + off - A.planes(1)) / A.step) + 1;      % points x planes
ok  = pp >= 1 & pp <= A.np;
val = 255 * ones(size(pp), 'single');
idx = tab.base + (pp - 1) * HW;
val(ok) = single(A.D(idx(ok)));
f   = (sum(val, 1) / A.qs + tab.nout * tau) / (size(pp, 1) + tab.nout);
% atlas -> section
u   = tab.aap - tm * tab.adx - td * tab.ady;
b   = round((u - A.planes(tab.pw(1))) / A.step) + 1;
ok  = b >= 1 & b <= nw;
sm  = accumarray(b(ok), tab.v(ok), [nw 1]);
n   = accumarray(b(ok), 1, [nw 1]);
r   = sm ./ max(n, 1);
r(n < 40) = tau;
c   = (double(f) + r') / 2;
end

%--------------------------------------------------------------------------
function g = makeGrid(centre, halfwidth, step, range)
a = centre(1) + (-halfwidth(1):step:halfwidth(1));
b = centre(2) + (-halfwidth(2):step:halfwidth(2));
a = a(abs(a) <= range(1) + 1e-9);
b = b(abs(b) <= range(2) + 1e-9);
[ga, gb] = ndgrid(a, b);
g = struct('dv', a, 'ml', b, 'pairs', [ga(:) gb(:)]);
end

%--------------------------------------------------------------------------
function [ang, path, G] = searchAngles(g, tab, A, e, opt, direction, valid)
N    = numel(tab);
big  = 4 * opt.Trunc;
tot  = inf(size(g.pairs, 1), 1);
best = inf; path = []; ang = g.pairs(1, :);
for k = 1:size(g.pairs, 1)
    Cm = zeros(N, A.np);
    for s = find(valid)'
        Cm(s, :) = big;
        Cm(s, tab{s}.pw) = tableCost(tab{s}, A, g.pairs(k, :), opt.Trunc);
    end
    [pk, ~, t] = orderedPath(Cm, e, opt.Lambda, direction);
    tot(k) = min(t);
    if tot(k) < best
        best = tot(k); path = pk; ang = g.pairs(k, :);
    end
end
G = struct('dv', g.dv, 'ml', g.ml, 'total', reshape(tot, numel(g.dv), numel(g.ml)) / max(nnz(valid), 1));
end

%--------------------------------------------------------------------------
function [path, direction, tot] = orderedPath(Cm, e, lambda, direction)
% one plane per section, in order, gaps near e; both directions unless given
tot = [inf inf];
pth = cell(1, 2);
if ischar(direction) || isstring(direction), dirs = [1 -1]; else, dirs = sign(direction); end
for d = dirs
    j = (3 - d) / 2;
    if d > 0
        [pth{j}, tot(j)] = dpPath(Cm, e, lambda);
    else
        [p, tot(j)] = dpPath(fliplr(Cm), e, lambda);
        pth{j} = size(Cm, 2) + 1 - p;
    end
end
[~, j]    = min(tot);
path      = pth{j};
direction = 3 - 2 * j;
end

%--------------------------------------------------------------------------
function [path, total] = dpPath(Cm, e, lambda)
[N, K] = size(Cm);
M    = Cm(1, :);
back = zeros(N, K);
for s = 2:N
    best = inf(1, K); arg = zeros(1, K);
    es   = e(s - 1);
    for g = 0:min(K - 1, ceil(3 * es) + 2)
        cand = [inf(1, g), M(1:K - g)] + lambda * abs(g - es) / max(es, 1);
        upd  = cand < best;
        best(upd) = cand(upd); arg(upd) = g;
    end
    M = best + Cm(s, :);
    back(s, :) = arg;
end
[total, k] = min(M);
path = zeros(N, 1);
path(N) = k;
for s = N:-1:2
    path(s - 1) = path(s) - back(s, path(s));
end
end
