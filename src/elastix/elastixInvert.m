function elastixInvert(transformDir, outdir, outfile, varargin)
%ELASTIXINVERT Invert a transform computed by ELASTIXREGISTER.
%
%   ELASTIXINVERT(TRANSFORMDIR, OUTDIR, OUTFILE) inverts the registration
%   found in TRANSFORMDIR, the working folder of an ELASTIXREGISTER call, and
%   writes the inverse transform file to OUTFILE. OUTDIR is the working
%   folder of the inversion; it is removed at the end.
%
%   The inverse is found the standard elastix way: the fixed image is
%   registered to itself with the DisplacementMagnitudePenalty metric and the
%   forward transform as initial transform. The settings (transform, grid
%   spacing, optimiser) are those of the forward registration.
%
%   Name/value options
%     'iterfac'     Factor on the number of iterations of the forward
%                   registration (default 1.5).
%     'spause'      SP_A of the optimiser (default 1; with fullpyramid false,
%                   1 leaves the forward value in place).
%     'fullpyramid' true optimises the inverse over all resolutions of the
%                   forward registration instead of only the last one.
%                   Slower, but closer to the true inverse for strongly
%                   deformed samples (default false).
%
%   See also ELASTIXREGISTER, ELASTIXTRANSFORM.

p = inputParser;
p.addParameter('iterfac', 1.5);
p.addParameter('spause', 1);
p.addParameter('fullpyramid', false);
p.parse(varargin{:});
opts = p.Results;

transformDir = char(transformDir);
fixedFile    = fullfile(transformDir, 'fixed.mhd');
forwardFile  = fullfile(transformDir, 'TransformParameters.0.txt');
paramFile    = fullfile(transformDir, 'parameters.txt');
if ~isfile(fixedFile) || ~isfile(forwardFile) || ~isfile(paramFile)
    error('elastixInvert:notARegistrationFolder', ...
        '%s is not the working folder of a finished elastixRegister call.', transformDir);
end

% same settings as the forward registration, other metric
params                  = elastixReadParams(paramFile);
params.Registration     = 'MultiResolutionRegistration';
params.Metric           = 'DisplacementMagnitudePenalty';
params.WriteResultImage = false;   % the fixed image warped onto itself is of no use
if opts.fullpyramid
    params.SP_A = opts.spause;
    params.MaximumNumberOfIterations = round(params.MaximumNumberOfIterations * opts.iterfac);
else
    if opts.spause ~= 1
        params.SP_A = opts.spause;
    end
    params.NumberOfResolutions       = 1;
    params.ImagePyramidSchedule      = params.ImagePyramidSchedule(end);
    params.MaximumNumberOfIterations = round(params.MaximumNumberOfIterations(end) * opts.iterfac);
end

fprintf('Inverting transform with elastix...\n'); invtimer = tic;
[~, stats] = elastixRegister(fixedFile, fixedFile, outdir, params, ...
    't0', forwardFile, 'defaults', false);
fprintf('Done! Took %2.2f s.\n', toc(invtimer));

% The inverse must not chain back to the forward transform. The key is
% spelled with or without "s" depending on the elastix version.
key = regexp(fileread(stats.TransformParametersFname{1}), ...
    'InitialTransformParameters?FileName', 'match', 'once');
if isempty(key)
    error('elastixInvert:unexpectedTransformFile', ...
        'No initial transform entry in %s.', stats.TransformParametersFname{1});
end
elastixEditParams(stats.TransformParametersFname{1}, outfile, struct(key, 'NoInitialTransform'));
rmdir(stats.outputDir, 's');
end
