function [regimg, tform_bspline, tformpath, pathtemp] = performMultObjBsplineRegistration(movingvol, fixedvol, ...
    volscale, movingpts, fixedpts, savepath, optsreg)
%PERFORMMULTOBJBSPLINEREGISTRATION B-spline registration of a brain volume.
%
%   Registers MOVINGVOL (the affinely fitted atlas) to FIXEDVOL (the sample)
%   with elastix, using the image similarity and the distance between the
%   corresponding points MOVINGPTS and FIXEDPTS (N x 3, pixels). VOLSCALE is
%   the voxel size in mm. The transform is saved as
%   SAVEPATH/bspline_atlas_to_samp_20um.txt; PATHTEMP is the elastix working
%   folder, which ELASTIXINVERT needs.
%
%   OPTSREG fields (all optional)
%     cpwt                   weight of the control points (default 0.2)
%     bspline_spatial_scale  final B-spline grid spacing in mm (default 0.64)
%     n_histogram_bins       bins of the mutual information (default 48)
%     custom_sampleregion    sample each iteration from a local region (true)
%     usemultistep           shrink that region over the resolutions, for
%                            quite damaged brains (default true)
%
%   See also ELASTIXREGISTER, MULTIOBJREGISTRATION.

params = struct();
params.Transform                       = 'RecursiveBSplineTransform';
params.AutomaticScalesEstimation       = false;
params.SP_A                            = 20;
params.NumberOfHistogramBins           = getOr(optsreg, 'n_histogram_bins', 48);
params.FinalGridSpacingInPhysicalUnits = getOr(optsreg, 'bspline_spatial_scale', 0.64) * ones(1, 3);
if getOr(optsreg, 'custom_sampleregion', true)
    if getOr(optsreg, 'usemultistep', true)
        params.SampleRegionSize = kron([4.5 4 3 2], ones(1, 3));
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
