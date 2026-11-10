function [samplepts, atlaspts, info] = lmSliceClicks(folder, varargin)
%LMSLICECLICKS User landmarks of a sectioned brain, in pixels of its 20 um sections.
%
%   [SAMPLEPTS, ATLASPTS] = LMSLICECLICKS(FOLDER) reads the landmark pairs a
%   user placed in MATCHCONTROLPOINTSINSLICES for a brain registered with the
%   slice module (registration folder FOLDER, with atlas2histology_tform.mat,
%   transform_params.mat and regopts.mat) and returns them as N x 3 arrays:
%
%     SAMPLEPTS  [x y k]: column and row (1-based pixels) in section k of the
%                20 um section stack, i.e. page k of sample_register_20um.tif
%                and of volume_for_inspection.tiff. These two files share one
%                pixel grid (alignSliceVolume resamples both from the same
%                aligned sections to the same size), and the GUI shows page k
%                of the inspection volume with rows and columns unchanged
%                (the [3 1 2] permutation only moves the section index to the
%                front), so a click at image row r, column c is stored as
%                [k r c] and returned here as [c r k].
%     ATLASPTS   [x y z] voxels of the 20 um Allen template
%                imresize3(average_template_10, 0.5), the convention of
%                LMBRAINCLICKS (x = dorsoventral, y = anteroposterior,
%                z = mediolateral).
%
%   Row j of both arrays is the same landmark.
%
%   Where the atlas clicks come from
%     The GUI shows, next to a section, plane p of the atlas after the rigid
%     transform of the registration ('tformuse', stored as
%     transform_params.tformrigid_allen_to_samp_20um) resampled onto the
%     reference 'Rout' (stored as space3d_sample_20um). A click there is
%     saved as [p - nlow, row, col]; nlow is the number of planes the GUI
%     prepends to cover the whole atlas, and REGISTERSLICESTOATLAS adds it
%     back. So: plane pixel -> world coordinates of Rout (X = row, Y = plane,
%     Z = column) -> inverse rigid -> 20 um atlas cropped to atlasaplims ->
%     full template. nlow is recovered as sliceids_in_sample_space minus the
%     saved plane index, which must be the same number on every section.
%
%   INFO holds the consistency checks (see also LMSLICEATLASTOSECTION):
%     affinecheck  REGISTERSLICESTOATLAS fits the per-section affine
%                  (tformaffine_tform_atlas_to_image) to exactly these pairs
%                  when a section has 5 or more; refitting it here must give
%                  the stored one. Largest difference of the matrices.
%     nlow         the plane offset, and whether it is the same everywhere
%     nperslice    landmarks per section
%   An error is raised if the affine check fails, because then the landmark
%   file is not the one the registration used.
%
%   Name-value options
%     'ClickFile'   landmark file to use instead of FOLDER/atlas2histology_tform.mat
%                   (e.g. a copy kept outside the registration folder)
%     'AffineTol'   largest accepted affine difference (default 1e-6)
%
%   See also LMSLICEIMAGES, LMSLICEATLASTOSECTION, LMBRAINCLICKS,
%   MATCHCONTROLPOINTSINSLICES, REGISTERSLICESTOATLAS.

ip = inputParser;
addParameter(ip, 'ClickFile', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'AffineTol', 1e-6, @(x) isscalar(x) && x > 0);
parse(ip, varargin{:});
opt = ip.Results;

clickfile = char(opt.ClickFile);
if isempty(clickfile)
    clickfile = fullfile(folder, 'atlas2histology_tform.mat');
end
cp = load(clickfile);
tr = load(fullfile(folder, 'transform_params.mat'));

H = padCols(cp.histology_control_points(:));
A = padCols(cp.atlas_control_points(:));
Nsec = numel(tr.sliceids_in_sample_space);
assert(numel(H) == Nsec && numel(A) == Nsec, 'lmSliceClicks:sections', ...
    '%s: %d sections in the landmark file, %d in the registration.', folder, numel(H), Nsec);

nh   = cellfun(@(x) size(x, 1), H);
na   = cellfun(@(x) size(x, 1), A);
keep = nh == na & nh > 0;
sids = double(tr.sliceids_in_sample_space(:));

% the plane offset nlow, one value for all sections
off  = sids(keep) - cellfun(@(x) x(1, 1), A(keep));
nlow = unique(off);
assert(isscalar(nlow), 'lmSliceClicks:nlow', ...
    '%s: atlas plane offset differs between sections (%s).', folder, mat2str(nlow'));

% affine check: what REGISTERSLICESTOATLAS fitted from these pairs
err = zeros(0, 1);
for k = find(keep & nh >= 5)'
    T = fitgeotform2d(A{k}(:, [3 2]), H{k}(:, [3 2]), 'affine');
    err(end+1, 1) = max(abs(T.A - tr.tformaffine_tform_atlas_to_image(k).A), [], 'all'); %#ok<AGROW>
end
affinecheck = max([err; 0]);
assert(affinecheck < opt.AffineTol, 'lmSliceClicks:affine', ...
    '%s: refitted section affines differ from the stored ones by %g.', folder, affinecheck);

h = cat(1, H{keep});
a = cat(1, A{keep});
samplepts = [h(:, 3), h(:, 2), h(:, 1)];               % [x y k] = [col row section]

% atlas plane pixel -> world of Rout -> inverse rigid -> cropped 20 um atlas
Rout = tr.space3d_sample_20um;
[xw, yw, zw] = intrinsicToWorld(Rout, a(:, 2), a(:, 1) + nlow, a(:, 3));
aw = tr.tformrigid_allen_to_samp_20um.transformPointsInverse([xw yw zw]);
% Ratlas = imref3d(size(tvdown)): world = intrinsic, [X Y Z] = [DV AP ML]
% cropped 20 um AP -> full 20 um AP. imresize3 places pixel centres at
% v = s (u - 0.5) + 0.5: cropped 20 um y <-> cropped 10 um 2y - 0.5 <-> full
% 10 um 2y - 0.5 + aplims(1) - 1 <-> full 20 um y + (aplims(1) - 1) / 2.
atlaspts = [aw(:, 1), aw(:, 2) + (tr.atlasaplims(1) - 1) / 2, aw(:, 3)];

info = struct('npairs', size(h, 1), 'nsections', Nsec, 'nwithpts', nnz(keep), ...
    'nperslice', nh, 'nlow', nlow, 'affinecheck', affinecheck, ...
    'naffinechecked', numel(err), 'clickfile', clickfile);
end

%--------------------------------------------------------------------------
function C = padCols(C)
% landmark arrays are [slice row col (timestamp)]; legacy files have 3
% columns, empty sections may be 0 x 0
for k = 1:numel(C)
    x = C{k};
    if isempty(x)
        C{k} = zeros(0, 3);
    else
        C{k} = double(x(:, 1:3));
    end
end
end
