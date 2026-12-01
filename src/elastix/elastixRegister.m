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
%                    1-based pixels of their image. Giving them adds the
%                    distance between corresponding points to the cost
%                    function (they may be empty).
%     'pointweight'  Weight of that distance against the image similarity
%                    (default 0, also used when there are no points).
%     'saveas'       File to copy the resulting transform file to.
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
p.addParameter('movingscale', 1);
p.addParameter('fixedscale', 1);
p.addParameter('movingpoints', []);
p.addParameter('fixedpoints', []);
p.addParameter('pointweight', 0);
p.addParameter('saveas', '');
p.addParameter('t0', '');
p.addParameter('defaults', true);
p.parse(varargin{:});
opts      = p.Results;
usepoints = ~all(ismember({'fixedpoints', 'movingpoints'}, p.UsingDefaults));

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
args = sprintf(' -f "%s" -m "%s" -out "%s" -p "%s"', ...
    fixedFile, movingFile, outdir, fullfile(outdir, 'parameters.txt'));

% corresponding points: a second metric next to the image similarity
if usepoints
    if isempty(opts.fixedpoints) || isempty(opts.movingpoints)
        opts.pointweight = 0;
    end
    params.Registration  = 'MultiMetricMultiResolutionRegistration';
    params.Metric        = {'AdvancedMattesMutualInformation', 'CorrespondingPointsEuclideanDistanceMetric'};
    params.Metric0Weight = 1;
    params.Metric1Weight = opts.pointweight;
    nd = ndims(fixed);
    for side = {'fixed', 'moving'}
        pts   = opts.([side{1} 'points']);
        scale = opts.([side{1} 'scale']);
        if isempty(pts)
            pts = zeros(0, nd);
        end
        % physical position of a pixel: the first one is at 0
        elastixWritePoints(fullfile(outdir, [side{1} '_points.txt']), (pts - 1) .* scale(1:min(nd, end)));
    end
    args = sprintf('%s -fp "%s" -mp "%s"', args, ...
        fullfile(outdir, 'fixed_points.txt'), fullfile(outdir, 'moving_points.txt'));
end
if ~isempty(opts.t0)
    args = sprintf('%s -t0 "%s"', args, char(opts.t0));
end

if opts.defaults
    defaults = elastixDefaultParams(ndims(fixed));
    for key = setdiff(fieldnames(defaults), fieldnames(params))'
        params.(key{1}) = defaults.(key{1});
    end
end
elastixWriteParams(fullfile(outdir, 'parameters.txt'), params);

[status, out] = system([elastixBinary('elastix') args]);

tformFile = fullfile(outdir, 'TransformParameters.0.txt');
if status ~= 0 || ~isfile(tformFile)
    error('elastixRegister:failed', ...
        'elastix failed (exit status %d). Full log: %s\n--- end of the output ---\n%s', ...
        status, fullfile(outdir, 'elastix.log'), out(max(1, end - 2000):end));
end
stats = struct('outputDir', outdir, 'TransformParametersFname', {{tformFile}});
if ~isempty(opts.saveas)
    copyfile(tformFile, opts.saveas);
end

registered = [];
if isfile(fullfile(outdir, 'result.0.mhd'))
    registered = elastixReadImage(fullfile(outdir, 'result.0.mhd'));
elseif ~isfield(params, 'WriteResultImage') || isequal(params.WriteResultImage, true)
    % seen when the computer ran out of memory while elastix resampled the image
    warning('elastixRegister:noResultImage', ...
        ['elastix computed the transform but wrote no result image (often a lack of memory). ' ...
         'The registered image is returned empty. Log: %s'], fullfile(outdir, 'elastix.log'));
end
end
