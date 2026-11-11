function planes = lmClickPlanes(kind, folder, samplepts)
%LMCLICKPLANES The slice plane every landmark of a sample was clicked on.
%
%   PLANES = LMCLICKPLANES(KIND, FOLDER, SAMPLEPTS) returns, for the landmarks
%   SAMPLEPTS of a brain or cord (N x 3, voxels of the stored volume, as
%   returned by LMBRAINCLICKS or LMCORDCLICKS for the registration folder
%   FOLDER), the plane of the slice the user saw when placing each one.
%
%   The control point GUI shows one slice at a time, perpendicular to one of
%   the three dimensions of the volume it displays, and files the landmarks
%   of every slice together. All landmarks of a slice therefore share one
%   coordinate of the GUI volume exactly. For a brain the GUI volume is the
%   sample after a similarity pre-alignment to the atlas, so in the stored
%   volume these slices are oblique planes; for a cord it is the straightened
%   volume itself.
%
%   PLANES has the fields
%     dim    N x 1, the dimension (1, 2 or 3 of the GUI volume) the slice of
%            each landmark is perpendicular to; 0 when it cannot be told (a
%            slice with one landmark and no integer coordinate)
%     Q      3 x 3 rotation taking offsets in the GUI volume, [x y z], to
%            offsets in the stored volume. A slice perpendicular to GUI
%            dimension k through a landmark p is p + Q * planeFrame(k) *
%            [col; row; 0] (see LMTRAINNETWORK).
%     scale  voxels of the stored volume per voxel of the GUI volume
%     resid  largest distance, in voxels of the stored volume, of a landmark
%            from the plane fitted through its slice mates along Q (0 when
%            the geometry is exact)
%
%   See also LMBRAINCLICKS, LMCORDCLICKS, LMTRAINNETWORK.

if strcmp(kind, 'brain')
    cp = load(fullfile(folder, 'atlas2histology_tform.mat'), 'atlas_control_points', 'histology_control_points');
else
    cp = load(fullfile(folder, 'corresponding_points.mat'), 'atlas_control_points', 'histology_control_points');
end
np1   = cellfun(@(x) size(x, 1), cp.atlas_control_points);
np2   = cellfun(@(x) size(x, 1), cp.histology_control_points);
ikeep = find(np1 == np2 & np1 > 0);
h     = cell(numel(ikeep), 1);
dim   = cell(numel(ikeep), 1);
cellid = cell(numel(ikeep), 1);
for c = 1:numel(ikeep)
    hc = cp.histology_control_points{ikeep(c)}(:, 1:3);      % [dim1 dim2 dim3]
    isint  = all(abs(hc - round(hc)) < 1e-9, 1);
    shared = all(abs(hc - hc(1, :)) < 1e-9, 1) & isint;
    d = 0;
    if nnz(shared) == 1
        d = find(shared);
    end
    h{c}   = hc;
    dim{c} = d * ones(size(hc, 1), 1);
    cellid{c} = c * ones(size(hc, 1), 1);
end
h   = cat(1, h{:});
dim = cat(1, dim{:});
cellid = cat(1, cellid{:});
h   = h(:, [2 1 3]);                                         % [x y z]
N   = size(h, 1);
assert(size(samplepts, 1) == N, 'lmClickPlanes:count', ...
    'SAMPLEPTS has %d landmarks, the landmark file of %s has %d.', size(samplepts, 1), folder, N);

% the linear map GUI volume -> stored volume: the chain is a similarity
% followed by a permutation, so a least-squares affine fit recovers it
M = [h, ones(N, 1)] \ double(samplepts);
M = M(1:3, :)';                                              % offsets: stored = M * gui
fitres = max(sqrt(sum(([h, ones(N, 1)] * ([h, ones(N, 1)] \ double(samplepts)) - double(samplepts)).^2, 2)));
assert(fitres < 1e-3, 'lmClickPlanes:notLinear', ...
    'The landmarks of %s are not a linear image of the GUI clicks (residual %.3g voxels).', folder, fitres);
[U, Sg, V] = svd(M);
Q = U * V';

% check: within a slice, the landmarks have no spread along the slice normal
ex    = [0 1 0; 1 0 0; 0 0 1];                               % array dim k -> unit vector [x y z]
resid = 0;
for c = unique(cellid(dim > 0))'
    s = cellid == c;
    n = Q * ex(:, dim(find(s, 1)));
    t = double(samplepts(s, :)) * n;
    resid = max(resid, max(abs(t - mean(t))));
end
planes = struct('dim', dim, 'Q', Q, 'scale', mean(diag(Sg)), 'resid', resid);
end
