function params = elastixDefaultParams()
%ELASTIXDEFAULTPARAMS Base registration parameters used by LightSuite.
%
%   PARAMS = ELASTIXDEFAULTPARAMS() returns the parameters every LightSuite
%   registration starts from; ELASTIXREGISTER overrides them with the
%   parameters of the specific registration.
%
%   These are the values of the elastix_default.yml of the matlab_elastix
%   wrapper that LightSuite used before, so that registrations give the same
%   result with the standalone interface.
%
%   See also ELASTIXREGISTER.

params = struct();
params.FixedImageDimension                    = 2;
params.MovingImageDimension                   = 2;
params.UseDirectionCosines                    = true;
params.Registration                           = 'MultiResolutionRegistration';
params.Interpolator                           = 'BSplineInterpolator';
params.ResampleInterpolator                   = 'FinalBSplineInterpolator';
params.Resampler                              = 'DefaultResampler';
params.FixedImagePyramid                      = 'FixedRecursiveImagePyramid';
params.MovingImagePyramid                     = 'MovingRecursiveImagePyramid';
params.Optimizer                              = 'StandardGradientDescent';
params.ASGDParameterEstimationMethod          = 'DisplacementDistribution';
params.Transform                              = 'BSplineTransform';
params.Metric                                 = 'AdvancedMattesMutualInformation';
params.UseFastAndLowMemoryVersion             = true;
params.Metric0Weight                          = 1.0;
params.Metric1Weight                          = 0.0;
params.AutomaticScalesEstimation              = true;
params.AutomaticParameterEstimation           = true;
params.AutomaticTransformInitialization       = false;
params.AutomaticTransformInitializationMethod = 'CenterOfGravity';
params.HowToCombineTransforms                 = 'Compose';
params.NumberOfHistogramBins                  = 32;
params.ErodeMask                              = true;
params.NumberOfResolutions                    = 5;
params.ImagePyramidSchedule                   = [8 8 4 4 2 2 1 1];
params.MaximumNumberOfIterations              = 400;
params.NumberOfSpatialSamples                 = 200;
params.NewSamplesEveryIteration               = true;
params.ImageSampler                           = 'Random';
params.UseRandomSampleRegion                  = true;
params.UseAdaptiveStepSizes                   = true;
params.CheckNumberOfSamples                   = true;
params.BSplineInterpolationOrder              = 1;
params.FinalBSplineInterpolationOrder         = 3;
params.DefaultPixelValue                      = 0;
params.WriteResultImage                       = true;
params.ResultImagePixelType                   = 'short';
params.ResultImageFormat                      = 'mhd';
params.SP_a                                   = 500.0;
params.SP_alpha                               = 0.60;
params.SP_A                                   = 50.0;
params.WriteTransformParametersEachIteration  = false;
params.WriteTransformParametersEachResolution = false;
params.ShowExactMetricValue                   = false;
params.FixedImageBSplineInterpolationOrder    = 1;
params.RandomSeed                             = 121212;
params.FixedInternalImagePixelType            = 'float';
params.MovingInternalImagePixelType           = 'float';
params.CompressResultImage                    = false;
end
