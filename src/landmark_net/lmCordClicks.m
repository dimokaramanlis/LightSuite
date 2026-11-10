function [samplepts, atlaspts, info] = lmCordClicks(folder)
%LMCORDCLICKS User landmarks of a registered spinal cord, in voxel coordinates.
%
%   [SAMPLEPTS, ATLASPTS] = LMCORDCLICKS(FOLDER) reads the landmark pairs a
%   user placed in the control point GUI (corresponding_points.mat in the
%   registration folder FOLDER) and returns them as N x 3 arrays of 1-based
%   voxel coordinates, [x y z] = [col row plane]:
%
%     SAMPLEPTS  in the straightened 20 um cord, the volume LMCORDVOLUME
%                rebuilds.
%     ATLASPTS   in the 20 um cord atlas as it is distributed
%                (loadSpinalCordAtlas([20 20 20])).
%
%   Row k of both arrays is the same landmark.
%
%   The GUI shows the atlas after the image-based affine of
%   initializeCordRegistration, so the stored atlas clicks are taken back
%   through that affine, and through the rostrocaudal flip when the
%   registration ran against a flipped atlas.
%
%   INFO.affinecheck is a consistency test: with more than 16 landmarks the
%   registration refits its affine from exactly these points, so refitting it
%   here must return the affine stored in transform_params.mat. The value is
%   the largest difference between the two over the landmarks, in voxels (NaN
%   when the registration did not refit).
%
%   See also LMCORDVOLUME, LMBRAINCLICKS, MULTIOBJCORDREGISTRATION.

regopts = loadRegOpts(folder);
tr      = load(fullfile(folder, 'transform_params.mat'));
cp      = load(fullfile(folder, 'corresponding_points.mat'));

np1   = cellfun(@(x) size(x, 1), cp.atlas_control_points);
np2   = cellfun(@(x) size(x, 1), cp.histology_control_points);
ikeep = np1 == np2 & np1 > 0;
a     = cat(1, cp.atlas_control_points{ikeep});
h     = cat(1, cp.histology_control_points{ikeep});
a     = a(:, [2 1 3]);                      % [dim1 dim2 dim3] -> [x y z]
h     = h(:, [2 1 3]);

atlasreg  = regopts.affine_atlas_to_samp.transformPointsInverse(a);   % registration atlas grid
samplepts = h;

info = struct('npairs', size(h, 1), 'affinecheck', NaN, 'tofliprc', tr.tofliprc);
if size(h, 1) > 16
    refit  = fitAffineTrans3D(atlasreg, h);
    stored = tr.tform_affine_samp20um_to_atlas_20um_px.transformPointsInverse(atlasreg);
    info.affinecheck = max(sqrt(sum((refit.transformPointsForward(atlasreg) - stored).^2, 2)));
end

atlaspts = atlasreg;
if tr.tofliprc
    atlaspts(:, 3) = tr.atlassize(3) + 1 - atlaspts(:, 3);
end
end
