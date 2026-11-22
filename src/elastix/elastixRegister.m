function [registered, stats] = elastixRegister(moving, fixed, outdir, params, varargin)
%ELASTIXREGISTER Register a moving image to a fixed image with elastix.
%
%   [REGISTERED, STATS] = ELASTIXREGISTER(MOVING, FIXED, OUTDIR, PARAMS)
%   writes the images and the parameter file to OUTDIR, runs elastix and
%   returns the resampled moving image.
%
%   Inputs
%     MOVING, FIXED  2D/3D arrays, or paths of existing .mhd files.
%     OUTDIR         Working folder, created if needed and kept: it holds the
%                    transform (TransformParameters.0.txt), the log and what
%                    ELASTIXINVERT needs.
%     PARAMS         Struct of elastix parameters, merged on top of
%                    ELASTIXDEFAULTPARAMS.
%
%   Name/value options
%     'movingscale', 'fixedscale'   Voxel size [x y z] of the images (default 1).
%     'movingpoints', 'fixedpoints' Corresponding points, N x d arrays in
%                    physical coordinates, (pixel - 1) .* scale. Give both.
%     't0'           Initial transform file.
%     'defaults'     false to use PARAMS without ELASTIXDEFAULTPARAMS.
%
%   Outputs
%     REGISTERED     The result image ([] if WriteResultImage is false).
%     STATS          Struct with outputDir and TransformParametersFname (cell
%                    with the path of the transform file).
%
%   An error with the end of the elastix output is thrown if elastix fails.
%
%   See also ELASTIXTRANSFORM, ELASTIXINVERT, ELASTIXDEFAULTPARAMS, SETUPLIGHTSUITE.

p = inputParser;
p.addParameter('movingscale', []);
p.addParameter('fixedscale', []);
p.addParameter('movingpoints', []);
p.addParameter('fixedpoints', []);
p.addParameter('t0', '');
p.addParameter('defaults', true);
p.parse(varargin{:});
opts = p.Results;

outdir = char(outdir);
[~, ~] = mkdir(outdir);
[~, attr] = fileattrib(outdir);
outdir = attr.Name;                                   % absolute path
delete(fullfile(outdir, 'TransformParameters.*.txt')); % nothing left of an earlier run
delete(fullfile(outdir, 'result.*'));

% images (existing .mhd files are used as they are)
fixedFile = char(fixed);
if ~ischar(fixed) && ~isstring(fixed)
    fixedFile = elastixWriteImage(fixed, fullfile(outdir, 'fixed'), opts.fixedscale);
end
movingFile = char(moving);
if ~ischar(moving) && ~isstring(moving)
    movingFile = elastixWriteImage(moving, fullfile(outdir, 'moving'), opts.movingscale);
end

% parameters
if opts.defaults
    defaults = elastixDefaultParams();
    keys     = setdiff(fieldnames(defaults), fieldnames(params));
    for ii = 1:numel(keys)
        params.(keys{ii}) = defaults.(keys{ii});
    end
end
paramFile = fullfile(outdir, 'parameters.txt');
elastixWriteParams(paramFile, params);

args = sprintf(' -f "%s" -m "%s" -out "%s" -p "%s"', fixedFile, movingFile, outdir, paramFile);
if ~all(ismember({'fixedpoints', 'movingpoints'}, p.UsingDefaults))
    elastixWritePoints(fullfile(outdir, 'fixed_points.txt'), opts.fixedpoints);
    elastixWritePoints(fullfile(outdir, 'moving_points.txt'), opts.movingpoints);
    args = sprintf('%s -fp "%s" -mp "%s"', args, ...
        fullfile(outdir, 'fixed_points.txt'), fullfile(outdir, 'moving_points.txt'));
end
if ~isempty(opts.t0)
    args = sprintf('%s -t0 "%s"', args, char(opts.t0));
end

[status, out] = system([elastixBinary('elastix') args]);

tformFile = fullfile(outdir, 'TransformParameters.0.txt');
if status ~= 0 || ~isfile(tformFile)
    error('elastixRegister:failed', ...
        'elastix failed (exit status %d). Full log: %s\n--- end of the output ---\n%s', ...
        status, fullfile(outdir, 'elastix.log'), out(max(1, end - 2000):end));
end
stats = struct('outputDir', outdir, 'TransformParametersFname', {{tformFile}});

registered = [];
if isfile(fullfile(outdir, 'result.0.mhd'))
    registered = elastixReadImage(fullfile(outdir, 'result.0.mhd'));
end
end
