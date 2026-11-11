function [q, Dfields, src] = lmSliceAtlasToSection(p, folder, varargin)
%LMSLICEATLASTOSECTION Carry atlas points onto the 20 um sections of a sectioned brain.
%
%   Q = LMSLICEATLASTOSECTION(P, FOLDER) takes N x 3 points [x y z] in the
%   20 um Allen template (the convention of LMBRAINCLICKS and LMSLICECLICKS)
%   and returns N x 4 [x y k dz]: the pixel [x y] = [col row] in section k
%   of the 20 um section stack (LMSLICEIMAGES), and dz, how far the point
%   lies from the plane of that section, in 20 um units. Points farther
%   than 'MaxDist' from every section get NaN.
%
%   A section is a single physical plane; the sample between two sections
%   was cut away, so a point is placed on the nearest section only, and dz
%   says how far off it is. LMTRAINNETWORK renders such a point the way it
%   renders a landmark off the plane of a volume slice: with the value its
%   3D Gaussian has in the plane.
%
%   The chain is the one REGISTERSLICESTOATLAS fitted, on the 20 um grid on
%   which the user clicked:
%     template voxel -> cropped atlas (atlasaplims) -> rigid
%     (tformrigid_allen_to_samp_20um) -> reference of the atlas planes
%     (space3d_sample_20um): plane index along AP and pixel in the plane ->
%     nearest section (sliceids_in_sample_space) -> the section's affine
%     (tformaffine_tform_atlas_to_image) -> the section's B-spline, inverted:
%     elastix_forward/NNN_slice_bspline_atlas_to_samp_20um.txt maps a section
%     pixel v to v + D(v) on the affinely warped atlas plane, so the section
%     pixel of an atlas point w solves v + D(v) = w (APPLYBSPLINEFIELD).
%   Carrying the landmarks of the sample's own user this way lands them near
%   their clicks; the distance is the registration residual.
%
%   When two sections were registered to the same atlas plane (the user may
%   pick the same plane twice), a point near it is put on both: Q then has
%   more rows than P, and SRC (below) says which point each row is.
%   Where the inverse of the B-spline does not converge (a folded field, far
%   outside the tissue) x and y are NaN.
%
%   [Q, DFIELDS, SRC] = ... also returns the B-spline fields read (cell, one
%   per section), which can be passed back with 'Dfields' to save the
%   reading, and SRC, the row of P behind each row of Q.
%
%   Name-value options
%     'MaxDist'   largest |dz| kept, 20 um units (default 14)
%     'Section'   N x 1 section of every point, instead of the nearest one
%                 (e.g. a sample's own atlas landmarks, whose section is
%                 known); dz is then measured to that section
%     'Dfields'   B-spline fields from an earlier call
%     'NoBspline' skip the B-spline, affine only (default false; always
%                 when FOLDER has no elastix_forward)
%
%   See also LMSLICECLICKS, LMSLICEIMAGES, SLICEPOINTSTOATLAS,
%   APPLYBSPLINEFIELD.

ip = inputParser;
addParameter(ip, 'MaxDist', 14, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Dfields', {}, @iscell);
addParameter(ip, 'NoBspline', false, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'Section', [], @isnumeric);
parse(ip, varargin{:});
opt = ip.Results;
if ~exist(fullfile(folder, 'elastix_forward'), 'dir')
    % a folder copied without the B-spline files: affine only. The points
    % are then off by several pixels, which is within what a carried
    % landmark is used for (a density, see LMTRAINNETWORK)
    opt.NoBspline = true;
end

tr   = load(fullfile(folder, 'transform_params.mat'));
sids = double(tr.sliceids_in_sample_space(:))';
Nsec = numel(sids);
Dfields = opt.Dfields;
if isempty(Dfields)
    Dfields = cell(1, Nsec);
end

q = nan(size(p, 1), 4);
src = (1:size(p, 1))';
if isempty(p)
    return
end
% template -> cropped atlas -> rigid -> plane reference
aw   = [p(:, 1), p(:, 2) - (tr.atlasaplims(1) - 1) / 2, p(:, 3)];
sw   = tr.tformrigid_allen_to_samp_20um.transformPointsForward(aw);
Rout = tr.space3d_sample_20um;
[rr, ~, cc] = worldToIntrinsic(Rout, sw(:, 1), sw(:, 2), sw(:, 3));
regmm = 0.02;                                 % the section grid, 20 um
if isfield(tr, 'registres'), regmm = tr.registres * 1e-3; end
% world Y of every section plane, to measure dz in 20 um units
[~, ysec] = intrinsicToWorld(Rout, ones(1, Nsec), sids, ones(1, Nsec));
src = (1:size(p, 1))';
if isempty(opt.Section)
    [dabs, k] = min(abs(sw(:, 2) - ysec), [], 2);
    % two sections registered to the same atlas plane: the point goes on both
    for s = 1:Nsec
        twins = find(abs(ysec - ysec(s)) < 1e-9 & (1:Nsec) > s);
        for t = twins
            extra = find(k == s);
            src   = [src; extra]; %#ok<AGROW>
            k     = [k; t * ones(numel(extra), 1)]; %#ok<AGROW>
            dabs  = [dabs; dabs(extra)]; %#ok<AGROW>
        end
    end
    ok = dabs <= opt.MaxDist;
else
    k  = double(opt.Section(:));
    ok = true(size(k));
end
rr = rr(src); cc = cc(src);
dz = sw(src, 2) - ysec(k)';
q  = nan(numel(src), 4);

for s = unique(k(ok))'
    ii = ok & k == s;
    w  = tr.tformaffine_tform_atlas_to_image(s).transformPointsForward([cc(ii), rr(ii)]);
    if ~opt.NoBspline
        if isempty(Dfields{s})
            Dfields{s} = readBsplineField(forwardFile(folder, s), regmm);
        end
        ws = warning('off', 'all');
        v  = applyBsplineField(Dfields{s}, w, 'inverse');
        warning(ws);
        % where the fixed-point inverse did not converge (folded field,
        % far outside the tissue) the point is dropped
        bad = sqrt(sum((applyBsplineField(Dfields{s}, v) - w).^2, 2)) > 0.05;
        v(bad, :) = NaN;
        w = v;
    end
    q(ii, :) = [w, s * ones(nnz(ii), 1), dz(ii)];
end
end

%--------------------------------------------------------------------------
function f = forwardFile(folder, s)
f = fullfile(folder, 'elastix_forward', sprintf('%03d_slice_bspline_atlas_to_samp_20um.txt', s));
if ~exist(f, 'file')
    error('lmSliceAtlasToSection:noForwardFile', ['Forward B-spline file %s not ' ...
        'found; use ''NoBspline'' to carry points with the affine only.'], f);
end
end
