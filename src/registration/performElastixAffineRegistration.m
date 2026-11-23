function [regimg, tform_bspline, tformpath, pathtemp] = performElastixAffineRegistration(movingvol, fixedvol, ...
    volscale, savepath, paramoverrides)
%PERFORMELASTIXAFFINEREGISTRATION Affine registration with elastix.
%
%   Registers MOVINGVOL to FIXEDVOL (voxel size VOLSCALE) on the image
%   similarity alone and saves the transform as
%   SAVEPATH/affine_atlas_to_samp_20um.txt (read it with PARSE_ELASTIX_TFORM).
%
%   PARAMOVERRIDES (optional struct) overwrites individual elastix parameters,
%   e.g. struct('NumberOfResolutions',1,'ImagePyramidSchedule',[1 1 1]) to fit
%   at a single full scale when the inputs are already roughly aligned.
%
%   See also PERFORMELASTIXRIGIDREGISTRATION, ELASTIXREGISTER.

params = struct('Transform', 'AffineTransform', 'NumberOfHistogramBins', 16);
if nargin > 4 && ~isempty(paramoverrides)
    params = copyStructBtoA(params, paramoverrides);
end

pathtemp  = fullfile(savepath, 'elastix_temp');
tformpath = fullfile(savepath, 'affine_atlas_to_samp_20um.txt');
fprintf('Performing affine registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingvol, fixedvol, pathtemp, params, ...
    'movingscale', volscale * [1 1 1], 'fixedscale', volscale * [1 1 1], 'saveas', tformpath);
fprintf('Done! Took %2.2f s.\n', toc)
rmdir(pathtemp, 's');
end
