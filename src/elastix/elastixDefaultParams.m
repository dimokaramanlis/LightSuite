function params = elastixDefaultParams(ndim)
%ELASTIXDEFAULTPARAMS Registration parameters shared by all of LightSuite.
%
%   PARAMS = ELASTIXDEFAULTPARAMS(NDIM) returns the elastix parameters every
%   LightSuite registration of NDIM-dimensional images (2 or 3) starts from:
%   mutual information, optimised by adaptive stochastic gradient descent on
%   5000 random samples per iteration, over four resolutions (8x to 1x).
%   ELASTIXREGISTER overrides them with the parameters of the specific
%   registration (transform, grid spacing, histogram bins, ...), so each
%   registration function only states what is particular to it.
%
%   See also ELASTIXREGISTER.

params = struct();
% images and their pyramids
params.FixedImageDimension                    = ndim;
params.MovingImageDimension                   = ndim;
params.FixedInternalImagePixelType            = 'float';
params.MovingInternalImagePixelType           = 'float';
params.UseDirectionCosines                    = true;
params.FixedImagePyramid                      = 'FixedRecursiveImagePyramid';
params.MovingImagePyramid                     = 'MovingRecursiveImagePyramid';
params.NumberOfResolutions                    = 4;
params.ImagePyramidSchedule                   = kron([8 4 2 1], ones(1, ndim));
% transform
params.Registration                           = 'MultiResolutionRegistration';
params.Transform                              = 'BSplineTransform';
params.HowToCombineTransforms                 = 'Compose';
params.AutomaticTransformInitialization       = false;
params.AutomaticTransformInitializationMethod = 'CenterOfGravity';
params.AutomaticScalesEstimation              = true;
% metric and its samples
params.Metric                                 = 'AdvancedMattesMutualInformation';
params.Metric0Weight                          = 1.0;
params.Metric1Weight                          = 0.0;
params.NumberOfHistogramBins                  = 32;
params.UseFastAndLowMemoryVersion             = true;
params.ErodeMask                              = true;
params.ImageSampler                           = 'RandomCoordinate';
params.NumberOfSpatialSamples                 = 5000;
params.NewSamplesEveryIteration               = true;
params.UseRandomSampleRegion                  = true;
params.CheckNumberOfSamples                   = true;
params.RandomSeed                             = 121212;
% optimiser
params.Optimizer                              = 'AdaptiveStochasticGradientDescent';
params.MaximumNumberOfIterations              = [500 1000 1500 2000];
params.AutomaticParameterEstimation           = true;
params.ASGDParameterEstimationMethod          = 'DisplacementDistribution';
params.UseAdaptiveStepSizes                   = true;
params.SP_a                                   = 500.0;
params.SP_alpha                               = 0.60;
params.SP_A                                   = 50.0;
% interpolation and result image
params.Interpolator                           = 'BSplineInterpolator';
params.BSplineInterpolationOrder              = 3;
params.FixedImageBSplineInterpolationOrder    = 1;
params.ResampleInterpolator                   = 'FinalBSplineInterpolator';
params.FinalBSplineInterpolationOrder         = 3;
params.Resampler                              = 'DefaultResampler';
params.DefaultPixelValue                      = 0;
params.WriteResultImage                       = true;
params.ResultImagePixelType                   = 'short';
params.ResultImageFormat                      = 'mhd';
params.CompressResultImage                    = false;
params.WriteTransformParametersEachIteration  = false;
params.WriteTransformParametersEachResolution = false;
params.ShowExactMetricValue                   = false;
end
