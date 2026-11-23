function [regimg, tform_bspline, tformpath, pathtemp] = testBsplineInit(movingvol, fixedvol, ...
    volscale, initialtransform, savepath)
%TESTBSPLINEINIT B-spline registration on top of an initial elastix transform.
%
%   Registers MOVINGVOL to FIXEDVOL (voxel size VOLSCALE) on the image
%   similarity alone, starting from the transform file INITIALTRANSFORM, and
%   saves the transform as SAVEPATH/bspline_atlas_to_samp_20um.txt.
%
%   See also ELASTIXREGISTER.

params = struct('Transform', 'RecursiveBSplineTransform', ...
    'FinalGridSpacingInPhysicalUnits', 0.9 * ones(1, 3));

pathtemp  = fullfile(savepath, 'elastix_temp');
tformpath = fullfile(savepath, 'bspline_atlas_to_samp_20um.txt');
fprintf('Performing B-spline registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingvol, fixedvol, pathtemp, params, ...
    'movingscale', volscale * [1 1 1], 'fixedscale', volscale * [1 1 1], ...
    't0', initialtransform, 'saveas', tformpath);
fprintf('Done! Took %2.2f s.\n', toc)
end
