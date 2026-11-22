function [out, info] = elastixTransform(input, tform, varargin)
%ELASTIXTRANSFORM Apply an elastix transform with transformix.
%
%   OUT = ELASTIXTRANSFORM(IMAGE, TFORM, 'spacing', S) resamples a 2D/3D
%   image (voxel size S along [x y z]) onto the fixed grid of the transform.
%
%   OUT = ELASTIXTRANSFORM(POINTS, TFORM) moves an N x 2 or N x 3 list of
%   physical points, (pixel - 1) .* spacing, and returns the N x d list of
%   transformed points.
%
%   OUT = ELASTIXTRANSFORM([], TFORM) returns the deformation field of the
%   transform on its fixed grid as [ncomp x y z] (or [ncomp x y]) in physical
%   units, components and axes in elastix order (see ELASTIXREADIMAGE).
%
%   TFORM is the path of a transform file (TransformParameters.*.txt), or the
%   STATS struct returned by ELASTIXREGISTER (its last transform is used).
%
%   Remember that elastix transforms map points of the fixed image to the
%   moving image, and therefore resample moving images onto the fixed grid.
%
%   Name/value options
%     'spacing'    Voxel size [x y z] of IMAGE (default 1). 'movingscale' is
%                  accepted as a synonym.
%     'set'        Struct of transform-file keys to change for this call,
%                  e.g. struct('FinalBSplineInterpolationOrder', 0,
%                  'ResultImagePixelType', 'float'). The file itself is not
%                  modified.
%     'pointtype'  'point' (default, physical coordinates) or 'index'.
%     'threads'    Number of threads (default: all).
%
%   [OUT, INFO] = ... also returns the header of the result image (images and
%   fields) or the path-independent transformix log (INFO.log).
%
%   All temporary files are written to the system temporary folder and
%   removed, so read-only data folders are fine.
%
%   See also ELASTIXREGISTER, ELASTIXINVERT, ELASTIXEDITPARAMS.

p = inputParser;
p.addParameter('spacing', [], @isnumeric);
p.addParameter('movingscale', [], @isnumeric);
p.addParameter('set', struct(), @isstruct);
p.addParameter('pointtype', 'point', @(x) ischar(x) || isstring(x));
p.addParameter('threads', [], @isnumeric);
p.parse(varargin{:});
opts = p.Results;
if isempty(opts.spacing)
    opts.spacing = opts.movingscale;
end

if isstruct(tform)
    tform = tform.TransformParametersFname{end};
end
tform = char(tform);
if ~isfile(tform)
    error('elastixTransform:missingTransform', 'Transform file not found: %s', tform);
end
tform = char(java.io.File(tform).getCanonicalPath());

workdir = tempname;
mkdir(workdir);
cleanupDir = onCleanup(@() rmdir(workdir, 's'));

%--------------------------------------------------------------------------
% transform file: used in place unless something has to change
changes = opts.set;
initial = regexp(fileread(tform), ...
    '\(InitialTransformParameters?FileName\s+"([^"]*)"\)', 'tokens', 'once');
if ~isempty(fieldnames(changes)) && ~isempty(initial) ...
        && ~strcmp(initial{1}, 'NoInitialTransform') && ~java.io.File(initial{1}).isAbsolute()
    % a relative link to a previous transform would break in the copy
    error('elastixTransform:relativeInitialTransform', ...
        ['%s links to the initial transform "%s" with a relative path; ' ...
         'the ''set'' option needs an absolute path there.'], tform, initial{1});
end
if ~isempty(fieldnames(changes))
    tformuse = fullfile(workdir, 'transform.txt');
    elastixEditParams(tform, tformuse, changes);
else
    tformuse = tform;
end

%--------------------------------------------------------------------------
% input
ispoints = ~isempty(input) && ismatrix(input) && size(input, 2) <= 3;
isfield_ = isempty(input);
args = sprintf('-out "%s" -tp "%s"', workdir, tformuse);
if isfield_
    args = [args ' -def all'];
elseif ispoints
    ptsfile = fullfile(workdir, 'inputpoints.txt');
    elastixWritePoints(ptsfile, input, opts.pointtype);
    args = sprintf('%s -def "%s"', args, ptsfile);
else
    imfile = elastixWriteImage(input, fullfile(workdir, 'moving'), opts.spacing);
    args   = sprintf('%s -in "%s"', args, imfile);
end
if ~isempty(opts.threads)
    args = sprintf('%s -threads %d', args, opts.threads);
end

[status, console, cmd] = elastixRun('transformix', args);

%--------------------------------------------------------------------------
% output
if isfield_
    resultfile = fullfile(workdir, 'deformationField.mhd');
elseif ispoints
    resultfile = fullfile(workdir, 'outputpoints.txt');
else
    resultfile = fullfile(workdir, 'result.mhd');
end
if status ~= 0 || ~isfile(resultfile)
    logfile = fullfile(workdir, 'transformix.log');
    if isfile(logfile)
        console = fileread(logfile);
    end
    lines = splitlines(strtrim(console));
    error('elastixTransform:failed', ...
        'transformix failed (exit status %d).\nCommand: %s\n--- end of the output ---\n%s', ...
        status, cmd, strjoin(lines(max(1, end - 29):end), newline));
end

if ispoints
    txt  = fileread(resultfile);
    tok  = regexp(txt, 'OutputPoint = \[([^\]]*)\]', 'tokens');
    vals = sscanf(strjoin([tok{:}], ' '), '%f');
    out  = reshape(vals, [], numel(tok))';
    if size(out, 1) ~= size(input, 1)
        error('elastixTransform:pointCount', ...
            'transformix returned %d points for %d input points.', size(out, 1), size(input, 1));
    end
    info = struct();
else
    [out, info] = elastixReadImage(resultfile);
end
end
