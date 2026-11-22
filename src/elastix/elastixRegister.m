function [registered, stats] = elastixRegister(moving, fixed, outdir, params, varargin)
%ELASTIXREGISTER Register a moving image to a fixed image with elastix.
%
%   [REGISTERED, STATS] = ELASTIXREGISTER(MOVING, FIXED, OUTDIR, PARAMS)
%   writes the images and the parameter file to OUTDIR, runs elastix and
%   returns the resampled moving image.
%
%   Inputs
%     MOVING, FIXED  2D/3D arrays, or paths of existing .mhd files.
%     OUTDIR         Working folder. It is kept: it holds the transform
%                    files, the log and what ELASTIXINVERT needs. If empty, a
%                    temporary folder is used and deleted at the end (unless
%                    STATS is requested).
%     PARAMS         Struct of elastix parameters, merged on top of
%                    ELASTIXDEFAULTPARAMS. A cell array of structs runs
%                    several registrations in sequence. Paths of existing
%                    parameter files (char or cell) are used as they are.
%
%   Name/value options
%     'movingscale', 'fixedscale'   Voxel size [x y z] of the images (default 1).
%     'movingpoints', 'fixedpoints' Corresponding points: N x d arrays in
%                    physical coordinates, (pixel - 1) .* scale, or paths of
%                    elastix point files. Both are needed.
%     't0'           Initial transform file.
%     'threads'      Number of threads (default: all).
%     'defaults'     false to not merge with ELASTIXDEFAULTPARAMS.
%
%   Outputs
%     REGISTERED     The final result image ([] if WriteResultImage is false).
%     STATS          Struct with fields outputDir, TransformParametersFname
%                    (cell, one per registration), parameterFiles, fixedFile,
%                    movingFile, logFile, command, elastixVersion.
%
%   An error is thrown, with the end of the elastix log, if elastix fails.
%
%   See also ELASTIXTRANSFORM, ELASTIXINVERT, ELASTIXDEFAULTPARAMS, SETUPLIGHTSUITE.

p = inputParser;
p.addParameter('movingscale', [], @isnumeric);
p.addParameter('fixedscale', [], @isnumeric);
p.addParameter('movingpoints', []);
p.addParameter('fixedpoints', []);
p.addParameter('t0', '', @(x) ischar(x) || isstring(x));
p.addParameter('threads', [], @isnumeric);
p.addParameter('defaults', true, @(x) islogical(x) || isnumeric(x));
p.parse(varargin{:});
opts = p.Results;

%--------------------------------------------------------------------------
% working folder
istemp = nargin < 3 || isempty(outdir);
if istemp
    outdir = tempname;
end
outdir = char(outdir);
if ~isfolder(outdir)
    [ok, msg] = mkdir(outdir);
    if ~ok
        error('elastixRegister:cannotCreateFolder', 'Cannot create %s: %s', outdir, msg);
    end
end
outdir = absolutePath(outdir);
if istemp && nargout < 2
    cleanupDir = onCleanup(@() removeFolder(outdir));
end
% results of an earlier run in the same folder must not be picked up
delete(fullfile(outdir, 'TransformParameters.*.txt'));
delete(fullfile(outdir, 'result.*'));

%--------------------------------------------------------------------------
% images
fixedFile  = imageFile(fixed,  fullfile(outdir, 'fixed'),  opts.fixedscale);
movingFile = imageFile(moving, fullfile(outdir, 'moving'), opts.movingscale);

%--------------------------------------------------------------------------
% parameter files
if isstruct(params)
    params = num2cell(params);
elseif ischar(params) || isstring(params)
    params = cellstr(params);
end
parameterFiles = cell(1, numel(params));
for ii = 1:numel(params)
    if isstruct(params{ii})
        current = params{ii};
        if opts.defaults
            current = mergeStructs(elastixDefaultParams(), current);
        end
        parameterFiles{ii} = fullfile(outdir, sprintf('parameters_%d.txt', ii));
        elastixWriteParams(parameterFiles{ii}, current);
    else
        parameterFiles{ii} = absolutePath(char(params{ii}));
        if ~isfile(parameterFiles{ii})
            error('elastixRegister:missingParameterFile', 'Parameter file not found: %s', parameterFiles{ii});
        end
    end
end

%--------------------------------------------------------------------------
% command
args = sprintf('-f "%s" -m "%s" -out "%s"', fixedFile, movingFile, outdir);
args = [args sprintf(' -p "%s"', parameterFiles{:})];

haspts = [~isempty(opts.fixedpoints), ~isempty(opts.movingpoints)];
if all(haspts)
    fixedPointsFile  = pointsFile(opts.fixedpoints,  fullfile(outdir, 'fixed_points.txt'));
    movingPointsFile = pointsFile(opts.movingpoints, fullfile(outdir, 'moving_points.txt'));
    args = sprintf('%s -fp "%s" -mp "%s"', args, fixedPointsFile, movingPointsFile);
elseif any(haspts)
    error('elastixRegister:pointsMismatch', 'Give both ''fixedpoints'' and ''movingpoints'', or neither.');
end
if strlength(opts.t0) > 0
    t0 = absolutePath(char(opts.t0));
    if ~isfile(t0)
        error('elastixRegister:missingInitialTransform', 'Initial transform not found: %s', t0);
    end
    args = sprintf('%s -t0 "%s"', args, t0);
end
if ~isempty(opts.threads)
    args = sprintf('%s -threads %d', args, opts.threads);
end

[status, out, cmd] = elastixRun('elastix', args);

%--------------------------------------------------------------------------
% results
logFile = fullfile(outdir, 'elastix.log');
tfiles  = dir(fullfile(outdir, 'TransformParameters.*.txt'));
if status ~= 0 || numel(tfiles) < numel(parameterFiles)
    error('elastixRegister:failed', ...
        'elastix failed (exit status %d). Working folder: %s\nCommand: %s\n--- end of the output ---\n%s', ...
        status, outdir, cmd, lastLines(logFile, out, 30));
end
% TransformParameters.0.txt, .1.txt, ... in registration order
[~, order] = sort(cellfun(@(n) sscanf(n, 'TransformParameters.%d.txt'), {tfiles.name}));
tfiles     = tfiles(order);

[~, binfo] = elastixBinary('elastix');
stats = struct();
stats.outputDir                = outdir;
stats.TransformParametersFname = fullfile(outdir, {tfiles.name});
stats.parameterFiles           = parameterFiles;
stats.fixedFile                = fixedFile;
stats.movingFile               = movingFile;
stats.logFile                  = logFile;
stats.command                  = cmd;
stats.elastixVersion           = binfo.version;
% what elastixInvert needs to find the pieces of this run again
save(fullfile(outdir, 'elastix_run.mat'), '-struct', 'stats');

registered = [];
if nargout > 0
    resultFile = fullfile(outdir, sprintf('result.%d.mhd', numel(tfiles) - 1));
    if isfile(resultFile)
        registered = elastixReadImage(resultFile);
    end
end
end

%==========================================================================
function fname = imageFile(im, basename, spacing)
if ischar(im) || isstring(im)
    fname = absolutePath(char(im));
    if ~isfile(fname)
        error('elastixRegister:missingImage', 'Image file not found: %s', fname);
    end
else
    fname = elastixWriteImage(im, basename, spacing);
end
end

function fname = pointsFile(pts, target)
if ischar(pts) || isstring(pts)
    fname = absolutePath(char(pts));
    if ~isfile(fname)
        error('elastixRegister:missingPoints', 'Point file not found: %s', fname);
    end
else
    fname = target;
    elastixWritePoints(fname, pts);
end
end

function s = mergeStructs(s, overrides)
keys = fieldnames(overrides);
for ii = 1:numel(keys)
    s.(keys{ii}) = overrides.(keys{ii});
end
end

function p = absolutePath(p)
if ~java.io.File(p).isAbsolute()
    p = fullfile(pwd, p);
end
p = char(java.io.File(p).getCanonicalPath());
end

function removeFolder(folder)
if isfolder(folder)
    rmdir(folder, 's');
end
end

function txt = lastLines(logFile, consoleout, n)
txt = consoleout;
if isfile(logFile)
    txt = fileread(logFile);
end
lines = splitlines(strtrim(txt));
txt   = strjoin(lines(max(1, end - n + 1):end), newline);
end
