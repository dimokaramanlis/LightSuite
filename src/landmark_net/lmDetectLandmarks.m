function [pts, H, edge] = lmDetectLandmarks(vol, model, varargin)
%LMDETECTLANDMARKS Landmark point cloud of a 20 um volume or image.
%
%   PTS = LMDETECTLANDMARKS(VOL, MODEL) finds, in the 3D volume VOL, the
%   places where a user would put a landmark for atlas registration, and
%   returns them as a table (see LMEXTRACTPOINTS): columns x, y, z are 1-based
%   voxel coordinates of VOL, [x y z] = [col row plane]; 'score' ranks the
%   points; 'edge' is the local contrast. The cloud is meant as input for
%   point-based registration: run on the atlas template it gives the matching
%   atlas cloud.
%
%   PTS = LMDETECTLANDMARKS(IMG, MODEL) does the same for a 2D image, a
%   section or one plane of a volume. The table then has x, y, score, edge,
%   nx, ny.
%
%   PTS = LMDETECTLANDMARKS({CHAN1, CHAN2, ...}, MODEL) uses several channels
%   of the same sample (volumes or images of equal size, voxel on voxel).
%   Every channel is predicted on its own; the heatmap is the largest value
%   over the channels at every voxel ('ChannelFusion'), and a point may sit
%   on an edge of any channel: at every voxel the edge of the channel in
%   which it is strongest there is used. A structure that only one stain
%   shows is then still found. PTS gets a column 'chan', the channel whose
%   edge the point sits on. Note that the default threshold was calibrated
%   on single channels: a maximum over channels is never lower than any of
%   them, so the same threshold gives a denser cloud. Use 'MaxPoints' or a
%   higher 'Threshold' for a cloud of a given size.
%
%   The input must be sampled at 20 um, the voxel size the network was
%   trained at. It can be a registration volume of a brain or a (straightened)
%   spinal cord, or an atlas template; raw grey levels are fine, it is
%   normalized here. MODEL is the struct saved by LMTRAINNETWORK, or the path
%   of its .mat file.
%
%   How it works
%     1. The network (LMBUILDNETWORK) is two-dimensional, because landmarks
%        are placed on slices. It turns a slice into a map of how likely a
%        user is to put a landmark at each pixel. A volume is sliced along
%        each of its three dimensions and the three predictions of every
%        voxel are averaged (LMPREDICTHEATMAP).
%     2. The points are then taken where that map is high AND the volume has
%        an intensity edge (LMEDGEMAP), thinned so that no two are closer
%        than 'MinDist' (LMEXTRACTPOINTS). The network decides which
%        structures are landmarks, the edge map where exactly the points go,
%        so every point sits on an edge of the data itself.
%   The result is the user's landmarks generalised: every place that looks
%   like one, which is many more than a user would click, and includes the
%   places a user did click.
%
%   Orientation
%     The network was trained on slices of volumes oriented like the atlas.
%     For a volume, pass 'Orientation', the vector LightSuite keeps for every
%     sample (brain_orientation.txt, how_to_perm in transform_params.mat; see
%     LMORIENT). The sample does not have to be straight - training covered
%     tilts of about 25 degrees - but its axes must be in atlas order and
%     direction. The points are returned in the coordinates of VOL as it was
%     passed in. An image must be laid out like a slice of an atlas-oriented
%     volume: coronal with rows dorsoventral and columns mediolateral,
%     horizontal with rows anteroposterior and columns mediolateral, or
%     sagittal with rows anteroposterior and columns dorsoventral.
%
%   [PTS, H, EDGE] = ... also returns the heatmap and the edge map (for
%   several channels the fused ones; EDGE.chan is the channel each voxel's
%   edge was taken from).
%
%   Name-value options (defaults come from MODEL.detect)
%     'Threshold'  lowest score kept. Lower it for a denser cloud.
%     'MinE'       weakest edge a point may sit on
%     'MinDist'    smallest distance between two points, voxels
%     'MaxPoints'  keep at most this many, best first
%     'Orientation' volumes: orientation vector of VOL (default [1 2 3], VOL
%                  is already in atlas orientation)
%     'Fusion'     volumes: how the three slice directions are combined,
%                  'mean' (default), 'max' or 'geomean' (LMPREDICTHEATMAP)
%     'ChannelFusion' several channels: 'max' (default) or 'mean' of the
%                  channel heatmaps
%     'Verbose'    print progress (default true)
%
%   Example
%     vol = readDownStack('sample_register_20um.tif');
%     pts = lmDetectLandmarks(vol, 'landmark_net.mat', 'Orientation', [1 3 2]);
%     scatter3(pts.x, pts.y, pts.z, 4, pts.score, 'filled'); axis equal
%
%   See also LMTRAINNETWORK, LMPREDICTHEATMAP, LMEDGEMAP, LMEXTRACTPOINTS.

if ischar(model) || isstring(model)
    L     = load(model, 'model');
    model = L.model;
end
def = model.detect;
ip  = inputParser;
addParameter(ip, 'Threshold', def.Threshold, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MinE', def.MinE, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MinDist', def.MinDist, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MaxPoints', Inf, @(x) isscalar(x) && x > 0);
addParameter(ip, 'Orientation', [1 2 3], @(x) numel(x) == 3);
addParameter(ip, 'Fusion', 'mean', @(x) any(strcmp(x, {'mean', 'max', 'geomean'})));
addParameter(ip, 'ChannelFusion', 'max', @(x) any(strcmp(x, {'max', 'mean'})));
addParameter(ip, 'Verbose', true, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;
assert(~isnan(opt.Threshold) && ~isnan(opt.MinE), 'lmDetectLandmarks:notCalibrated', ...
    'The model has no detection defaults yet; pass ''Threshold'' and ''MinE''.');
multi = iscell(vol);
if ~multi, vol = {vol}; end
nchan = numel(vol);
assert(nchan >= 1, 'lmDetectLandmarks:empty', 'VOL is an empty cell array.');
for c = 1:nchan
    assert(isnumeric(vol{c}) && ismember(ndims(vol{c}), [2 3]) && all(size(vol{c}) > 1), ...
        'lmDetectLandmarks:dims', 'VOL must be a 3D volume or a 2D image (or a cell array of them).');
    assert(isequal(size(vol{c}), size(vol{1})), 'lmDetectLandmarks:channelSize', ...
        'All channels must have the same size (channel %d differs from channel 1).', c);
end

for c = 1:nchan
    t0 = tic;                               % own timer: do not reset the caller's
    if opt.Verbose && multi, fprintf('Channel %d of %d. ', c, nchan); end
    if opt.Verbose, fprintf('Normalizing and finding edges... '); end
    x  = lmNormalizeVolume(vol{c});
    ec = lmEdgeMap(x);
    if opt.Verbose, fprintf('%.0f s.\nPredicting heatmap... ', toc(t0)); t0 = tic; end
    if ismatrix(x)
        Hc = lmPredictHeatmap(model.net, lmNetInput(x));
    else
        % predict in atlas orientation, then bring the heatmap back onto VOL
        Hc = lmPredictHeatmap(model.net, lmOrient(lmNetInput(x), opt.Orientation), 'Fusion', opt.Fusion);
        Hc = lmOrient(Hc, opt.Orientation, 'unvolume');
    end
    clear x
    if opt.Verbose, fprintf('%.0f s.\n', toc(t0)); end
    if c == 1
        H = Hc; edge = ec;
        if multi, edge.chan = ones(size(H), 'uint8'); end
    else
        % heatmap: best (or mean) over channels. Edge: at every voxel, that
        % of the channel in which the edge is strongest there.
        if strcmp(opt.ChannelFusion, 'max'), H = max(H, Hc); else, H = H + Hc; end
        m = ec.E > edge.E;
        edge.E(m)     = ec.E(m);
        edge.ridge(m) = ec.ridge(m);
        edge.chan(m)  = c;
        m = repmat(m, [ones(1, ndims(H)), size(ec.n, ndims(ec.n))]);
        edge.n(m)     = ec.n(m);
    end
    clear Hc ec m
end
if nchan > 1 && strcmp(opt.ChannelFusion, 'mean'), H = H / nchan; end

pts  = lmExtractPoints(H, edge, 'Threshold', opt.Threshold, 'MinE', opt.MinE, ...
    'MinDist', opt.MinDist, 'MaxPoints', opt.MaxPoints);
if multi
    % the channel whose edge each point sits on
    sz = size(H, 1:3);
    r  = min(max(round(pts.y), 1), sz(1)); q = min(max(round(pts.x), 1), sz(2));
    if ismatrix(H), p = ones(height(pts), 1); else, p = min(max(round(pts.z), 1), sz(3)); end
    pts.chan = double(edge.chan(sub2ind(sz, r, q, p)));
end
if opt.Verbose, fprintf('%d landmarks.\n', height(pts)); end
end
