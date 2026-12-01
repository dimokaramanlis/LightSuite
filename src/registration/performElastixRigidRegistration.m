function [regimg, tform_bspline, tformpath, pathtemp] = performElastixRigidRegistration(movingvol, fixedvol, ...
    volscale, savepath, paramoverrides)
%PERFORMELASTIXRIGIDREGISTRATION Rigid (Euler) registration with elastix.
%
%   Registers MOVINGVOL to FIXEDVOL (voxel size VOLSCALE) on the image
%   similarity alone and saves the transform as
%   SAVEPATH/rigid_atlas_to_samp_20um.txt (read it with PARSE_ELASTIX_TFORM_ALL).
%
%   PARAMOVERRIDES (optional struct) overwrites individual elastix parameters,
%   e.g. struct('NumberOfResolutions',1,'ImagePyramidSchedule',[1 1 1]) to fit
%   at a single full scale when the inputs are already roughly aligned.
%
%   See also PERFORMELASTIXAFFINEREGISTRATION, ELASTIXREGISTER.

params = struct('Transform', 'EulerTransform');
if nargin > 4 && ~isempty(paramoverrides)
    params = copyStructBtoA(params, paramoverrides);
end

pathtemp  = fullfile(savepath, 'elastix_temp');
tformpath = fullfile(savepath, 'rigid_atlas_to_samp_20um.txt');
fprintf('Performing rigid registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingvol, fixedvol, pathtemp, params, ...
    'movingscale', volscale .* [1 1 1], 'fixedscale', volscale .* [1 1 1], 'saveas', tformpath);
fprintf('Done! Took %2.2f s.\n', toc)
rmdir(pathtemp, 's');
end
