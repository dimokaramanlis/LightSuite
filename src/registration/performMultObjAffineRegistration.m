function [regimg, tform_bspline, tformpath, pathtemp] = performMultObjAffineRegistration(...
    movingvol, fixedvol, volscale, movingpts, fixedpts, cpwt, savepath, paramoverrides)
%PERFORMMULTOBJAFFINEREGISTRATION Affine registration on images and points.
%
%   As PERFORMELASTIXAFFINEREGISTRATION, with the distance between the
%   corresponding points MOVINGPTS and FIXEDPTS (N x 3, pixels) added to the
%   cost with weight CPWT. The transform is saved as
%   SAVEPATH/affine_atlas_to_samp_20um.txt.
%
%   PARAMOVERRIDES (optional struct) overwrites individual elastix parameters.
%
%   See also PERFORMELASTIXAFFINEREGISTRATION, ELASTIXREGISTER.

params = struct('Transform', 'AffineTransform', 'NumberOfHistogramBins', 16);
if nargin > 7 && ~isempty(paramoverrides)
    params = copyStructBtoA(params, paramoverrides);
end

pathtemp  = fullfile(savepath, 'elastix_temp');
tformpath = fullfile(savepath, 'affine_atlas_to_samp_20um.txt');
fprintf('Performing affine registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingvol, fixedvol, pathtemp, params, ...
    'movingpoints', movingpts, 'fixedpoints', fixedpts, 'pointweight', cpwt, ...
    'movingscale', volscale * [1 1 1], 'fixedscale', volscale * [1 1 1], 'saveas', tformpath);
fprintf('Done! Took %2.2f s.\n', toc)
rmdir(pathtemp, 's');
end
