function [regimg, tform_bspline] = bsplineRegisterSlice(movingim, fixedim, ...
    imscale, movingpts, fixedpts, cpwt, savepath, gridspacing)
%BSPLINEREGISTERSLICE B-spline registration of a 2D section.
%
%   Registers MOVINGIM (the affinely fitted atlas plane) to FIXEDIM (the
%   section) with elastix, using the image similarity and, with weight CPWT,
%   the distance between the corresponding points MOVINGPTS and FIXEDPTS
%   (N x 2, pixels). IMSCALE is the pixel size in mm. SAVEPATH is the elastix
%   working folder; the transform file is TFORM_BSPLINE.TransformParametersFname{1}.
%
%   BSPLINEREGISTERSLICE(..., GRIDSPACING) sets the final B-spline control
%   point spacing in mm (how much the slice is allowed to bend); smaller
%   values allow more local deformation. Defaults to 0.96 when not given.
%
%   See also ELASTIXREGISTER, REGISTERSLICESTOATLAS.

if nargin < 8 || isempty(gridspacing)
    gridspacing = 0.96;
end
params = struct();
params.Transform                       = 'RecursiveBSplineTransform';
params.AutomaticScalesEstimation       = false;
params.SP_A                            = 20;
params.MaximumNumberOfIterations       = [600 800 1200 1600];
params.FinalGridSpacingInPhysicalUnits = gridspacing * ones(1, 2);
params.SampleRegionSize                = kron([4.5 4 3 2.5], ones(1, 2));

fprintf('Performing B-spline registration with elastix...\n'); tic;
[regimg, tform_bspline] = elastixRegister(movingim, fixedim, savepath, params, ...
    'movingpoints', movingpts, 'fixedpoints', fixedpts, 'pointweight', cpwt, ...
    'movingscale', imscale * [1 1], 'fixedscale', imscale * [1 1]);
fprintf('Done! Took %2.2f s.\n', toc)
end
