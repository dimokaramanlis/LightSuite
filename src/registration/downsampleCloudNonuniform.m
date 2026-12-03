function [ptout, idx] = downsampleCloudNonuniform(ptcloud, maxpts, seed)
%DOWNSAMPLECLOUDNONUNIFORM Repeatable non-uniform grid downsampling of a point cloud.
%
%   PTOUT = DOWNSAMPLECLOUDNONUNIFORM(PTCLOUD, MAXPTS) divides the points of
%   PTCLOUD (a pointCloud or an N x d array) into boxes of at most MAXPTS
%   points and keeps one point of every box, so dense parts of the cloud are
%   thinned more than sparse ones. The boxes come from splitting the cloud
%   at the median of its widest dimension, again and again. PTOUT has the
%   type of PTCLOUD.
%
%   This replaces pcdownsample(PTCLOUD, 'nonuniformGridSample', MAXPTS),
%   which picks the point of each box with a random generator that rng does
%   not control: its result differs from call to call, and so did every
%   registration started from it. Here the points are picked with a private
%   random stream, so the same cloud always gives the same result and the
%   global random stream is left untouched.
%
%   [PTOUT, IDX] = DOWNSAMPLECLOUDNONUNIFORM(PTCLOUD, MAXPTS, SEED) also
%   returns the indices of the kept points (increasing) and uses SEED
%   (default 1) for the stream.
%
%   See also PCDOWNSAMPLE, ORIGINALSIMILARITYTFORM, TRIAGEANDMATCHCLOUDS.

if nargin < 3
    seed = 1;
end
iscloud = isa(ptcloud, 'pointCloud');
if iscloud
    X = ptcloud.Location;
    if ~ismatrix(X)                      % organized cloud
        X = reshape(X, [], size(X, 3));
    end
else
    X = ptcloud;
end
X      = double(gather(X));
order  = find(all(isfinite(X), 2));
starts = 1;
stops  = numel(order);
maxpts = max(1, floor(maxpts));

% split the boxes that are too full until none is left
tosplit = find(stops - starts + 1 > maxpts);
while ~isempty(tosplit)
    newstarts = zeros(numel(tosplit), 1);
    for ii = 1:numel(tosplit)
        i0     = starts(tosplit(ii));
        i1     = stops(tosplit(ii));
        pts    = X(order(i0:i1), :);
        [~, dim]     = max(max(pts, [], 1) - min(pts, [], 1));
        [~, isort]   = sort(pts(:, dim));        % stable, so repeatable
        order(i0:i1) = order(i0 - 1 + isort);
        newstarts(ii) = i0 + floor((i1 - i0 + 1)/2);
    end
    % the upper halves become new boxes
    newstops       = stops(tosplit);
    stops(tosplit) = newstarts - 1;
    starts         = [starts; newstarts]; %#ok<AGROW>
    stops          = [stops; newstops];   %#ok<AGROW>
    tosplit        = find(stops - starts + 1 > maxpts);
end

% one point per box
[starts, isort] = sort(starts);
counts = stops(isort) - starts + 1;
keep   = counts > 0;
stream = RandStream('mt19937ar', 'Seed', seed);
pick   = floor(rand(stream, numel(starts), 1) .* counts);
idx    = sort(order(starts(keep) + min(pick(keep), counts(keep) - 1)));

if iscloud
    ptout = select(ptcloud, idx);
else
    ptout = ptcloud(idx, :);
end
end
