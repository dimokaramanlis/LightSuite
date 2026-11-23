function [regimg, tform_bspline, tformpath, pathtemp] = fusiMultObjBsplineRegistration(movingvol, fixedvol, ...
    volscale, movingpts, fixedpts, savepath, optsreg)
%FUSIMULTOBJBSPLINEREGISTRATION B-spline registration of a fUS volume.
%
%   Same as PERFORMMULTOBJBSPLINEREGISTRATION, with three resolutions (4x to
%   1x) instead of four, as fUS volumes are small.
%
%   See also PERFORMMULTOBJBSPLINEREGISTRATION, ELASTIXREGISTER.

params = struct();
params.Transform                       = 'RecursiveBSplineTransform';
params.AutomaticScalesEstimation       = false;
params.SP_A                            = 20;
params.NumberOfResolutions             = 3;
params.ImagePyramidSchedule            = kron([4 2 1], ones(1, 3));
params.MaximumNumberOfIterations       = [1000 1500 2000];
params.NumberOfHistogramBins           = getOr(optsreg, 'n_histogram_bins', 48);
params.FinalGridSpacingInPhysicalUnits = getOr(optsreg, 'bspline_spatial_scale', 0.64) * ones(1, 3);
if getOr(optsreg, 'custom_sampleregion', true)
    if getOr(optsreg, 'usemultistep', true)
        params.SampleRegionSize = kron([4 3 2], ones(1, 3));
    else
        params.SampleRegionSize = 2 * ones(1, 3);
    end
end

pathtemp  = fullfile(savepath, 'elastix_temp');
tformpath = fullfile(savepath, 'bspline_atlas_to_samp_20um.txt');
fprintf('Performing B-spline registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingvol, fixedvol, pathtemp, params, ...
    'movingpoints', movingpts, 'fixedpoints', fixedpts, 'pointweight', getOr(optsreg, 'cpwt', 0.2), ...
    'movingscale', volscale .* [1 1 1], 'fixedscale', volscale .* [1 1 1], 'saveas', tformpath);
fprintf('Done! Took %2.2f s.\n', toc)
end
