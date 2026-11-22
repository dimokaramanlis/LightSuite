function stats = elastixInvert(transformDir, outdir, outfile, varargin)
%ELASTIXINVERT Invert a transform computed by ELASTIXREGISTER.
%
%   ELASTIXINVERT(TRANSFORMDIR, OUTDIR, OUTFILE) inverts the (single)
%   registration found in TRANSFORMDIR, the working folder of an
%   ELASTIXREGISTER call, and writes the inverse transform file to OUTFILE.
%   OUTDIR is the working folder of the inversion (a temporary folder if
%   empty). OUTDIR is removed at the end unless 'keep' is true.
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
%     'keep'        Keep OUTDIR (default false).
%
%   STATS = ... returns the STATS of the inversion run (see ELASTIXREGISTER),
%   plus STATS.inverseFile.
%
%   See also ELASTIXREGISTER, ELASTIXTRANSFORM.

p = inputParser;
p.addParameter('iterfac', 1.5, @isnumeric);
p.addParameter('spause', 1, @isnumeric);
p.addParameter('fullpyramid', false, @(x) islogical(x) || isnumeric(x));
p.addParameter('keep', false, @(x) islogical(x) || isnumeric(x));
p.parse(varargin{:});
opts = p.Results;

runfile = fullfile(char(transformDir), 'elastix_run.mat');
if ~isfile(runfile)
    error('elastixInvert:notARegistrationFolder', ...
        '%s is not the working folder of an elastixRegister call (elastix_run.mat is missing).', ...
        char(transformDir));
end
run = load(runfile);
if numel(run.TransformParametersFname) ~= 1
    error('elastixInvert:multipleTransforms', ...
        'Only single-step registrations can be inverted (%d found).', numel(run.TransformParametersFname));
end
% the folder may have been moved since the registration
[~, fname, fext] = fileparts(run.fixedFile);
fixedFile = fullfile(char(transformDir), [fname fext]);
if ~isfile(fixedFile)
    fixedFile = run.fixedFile;
end
[~, fname, fext] = fileparts(run.TransformParametersFname{1});
forwardFile = fullfile(char(transformDir), [fname fext]);
[~, fname, fext] = fileparts(run.parameterFiles{1});
paramFile = fullfile(char(transformDir), [fname fext]);
if ~isfile(paramFile)
    paramFile = run.parameterFiles{1};
end

%--------------------------------------------------------------------------
% same settings as the forward registration, other metric
params              = elastixReadParams(paramFile);
params.Registration = 'MultiResolutionRegistration';
params.Metric       = 'DisplacementMagnitudePenalty';
params.WriteResultImage = false; % the fixed image warped onto itself is of no use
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

if nargin < 2 || isempty(outdir)
    outdir = tempname;
end
fprintf('Inverting transform with elastix...\n'); invtimer = tic;
[~, stats] = elastixRegister(fixedFile, fixedFile, outdir, params, ...
    't0', forwardFile, 'defaults', false);
fprintf('Done! Took %2.2f s.\n', toc(invtimer));

%--------------------------------------------------------------------------
% the inverse must not chain back to the forward transform. The key is
% spelled with and without "s" depending on the elastix version.
txt     = fileread(stats.TransformParametersFname{1});
pattern = '\((InitialTransformParameters?FileName)\s+"[^"]*"\)';
haskey  = ~isempty(regexp(txt, pattern, 'once'));
txt     = regexprep(txt, pattern, '($1 "NoInitialTransform")');
if ~haskey
    warning('elastixInvert:noInitialTransformKey', ...
        'No initial transform entry found in %s.', stats.TransformParametersFname{1});
end
fid = fopen(char(outfile), 'w');
if fid < 0
    error('elastixInvert:cannotWrite', 'Cannot write %s', char(outfile));
end
fwrite(fid, txt);
fclose(fid);
stats.inverseFile = char(outfile);

if ~opts.keep
    rmdir(stats.outputDir, 's');
end
end
