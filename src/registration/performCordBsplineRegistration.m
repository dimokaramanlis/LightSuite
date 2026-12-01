function [regimg, tform_bspline, tformpath, pathtemp] = performCordBsplineRegistration(movingvol, fixedvol, ...
    volscale, movingpts, fixedpts, cpwt, savepath, gridspacing)
%PERFORMCORDBSPLINEREGISTRATION B-spline registration of a spinal cord volume.
%
%   Registers MOVINGVOL (the affinely fitted atlas) to FIXEDVOL (the
%   straightened sample) with elastix, using the image similarity and, with
%   weight CPWT, the distance between the corresponding points MOVINGPTS and
%   FIXEDPTS (N x 3, pixels). VOLSCALE is the voxel size [x y z] in mm. The
%   transform is saved as SAVEPATH/bspline_atlas_to_samp_20um.txt; PATHTEMP
%   is the elastix working folder, which ELASTIXINVERT needs.
%
%   PERFORMCORDBSPLINEREGISTRATION(..., GRIDSPACING) sets the final B-spline
%   control point spacing in mm; it defaults to 0.96 when not given.
%
%   See also ELASTIXREGISTER, MULTIOBJCORDREGISTRATION.

if nargin < 8 || isempty(gridspacing)
    gridspacing = 0.96;
end
params = struct();
params.Transform                       = 'RecursiveBSplineTransform';
params.AutomaticScalesEstimation       = false;
params.SP_A                            = 20;
params.NumberOfHistogramBins           = 16;
params.FinalGridSpacingInPhysicalUnits = gridspacing * ones(1, 3);
% samples of an iteration come from a region that is long along the cord
params.SampleRegionSize                = 2 * [1 1 5, 1 1 4, 1 1 3, 1 1 2];

pathtemp  = fullfile(savepath, 'elastix_temp');
tformpath = fullfile(savepath, 'bspline_atlas_to_samp_20um.txt');
fprintf('Performing B-spline registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingvol, fixedvol, pathtemp, params, ...
    'movingpoints', movingpts, 'fixedpoints', fixedpts, 'pointweight', cpwt, ...
    'movingscale', volscale, 'fixedscale', volscale, 'saveas', tformpath);
fprintf('Done! Took %2.2f s.\n', toc)
end
