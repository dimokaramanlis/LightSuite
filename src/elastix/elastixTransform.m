function out = elastixTransform(input, tform, varargin)
%ELASTIXTRANSFORM Apply an elastix transform with transformix.
%
%   OUT = ELASTIXTRANSFORM(IMAGE, TFORM, 'spacing', S) resamples a 2D/3D
%   image (voxel size S along [x y z], default 1) onto the fixed grid of the
%   transform file TFORM.
%
%   OUT = ELASTIXTRANSFORM(POINTS, TFORM) moves an N x 2 or N x 3 list of
%   physical points, (pixel - 1) .* spacing, and returns the moved points.
%
%   OUT = ELASTIXTRANSFORM([], TFORM) returns the deformation field of the
%   transform on its fixed grid as [ncomp x y z] (or [ncomp x y]) in physical
%   units, components and axes in elastix order (see ELASTIXREADIMAGE).
%
%   Remember that elastix transforms map points of the fixed image to the
%   moving image, and therefore resample moving images onto the fixed grid.
%
%   ELASTIXTRANSFORM(..., 'set', CHANGES) changes keys of the transform file
%   for this call only, e.g. CHANGES = struct('FinalBSplineInterpolationOrder',
%   0, 'ResultImagePixelType', 'float'). The file itself is not modified.
%
%   Temporary files go to the system temporary folder and are removed, so
%   the folder of the transform can be read-only.
%
%   See also ELASTIXREGISTER, ELASTIXINVERT, ELASTIXEDITPARAMS.

p = inputParser;
p.addParameter('spacing', []);
p.addParameter('set', struct());
p.parse(varargin{:});
opts = p.Results;

tform = char(tform);
if ~isfile(tform)
    error('elastixTransform:missingTransform', 'Transform file not found: %s', tform);
end
workdir = tempname;
mkdir(workdir);
cleanup = onCleanup(@() rmdir(workdir, 's'));

if ~isempty(fieldnames(opts.set))
    elastixEditParams(tform, fullfile(workdir, 'transform.txt'), opts.set);
    tform = fullfile(workdir, 'transform.txt');
end

args = sprintf(' -out "%s" -tp "%s"', workdir, tform);
if isempty(input)                                   % deformation field
    args   = [args ' -def all'];
    result = fullfile(workdir, 'deformationField.mhd');
elseif ismatrix(input) && size(input, 2) <= 3       % points
    elastixWritePoints(fullfile(workdir, 'points.txt'), input);
    args   = sprintf('%s -def "%s"', args, fullfile(workdir, 'points.txt'));
    result = fullfile(workdir, 'outputpoints.txt');
else                                                % image
    imfile = elastixWriteImage(input, fullfile(workdir, 'moving'), opts.spacing);
    args   = sprintf('%s -in "%s"', args, imfile);
    result = fullfile(workdir, 'result.mhd');
end

[status, console] = system([elastixBinary('transformix') args]);
if status ~= 0 || ~isfile(result)
    error('elastixTransform:failed', ...
        'transformix failed (exit status %d) on %s\n--- end of the output ---\n%s', ...
        status, tform, console(max(1, end - 2000):end));
end

if endsWith(result, '.mhd')
    out = elastixReadImage(result);
else
    tok = regexp(fileread(result), 'OutputPoint = \[([^\]]*)\]', 'tokens');
    out = reshape(sscanf(strjoin([tok{:}], ' '), '%f'), [], numel(tok))';
    assert(size(out, 1) == size(input, 1), 'elastixTransform:pointCount', ...
        'transformix returned %d points for %d input points.', size(out, 1), size(input, 1));
end
end
