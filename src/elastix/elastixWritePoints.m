function elastixWritePoints(fname, pts, pointtype)
%ELASTIXWRITEPOINTS Write an N x 2 or N x 3 point list in elastix format.
%
%   ELASTIXWRITEPOINTS(FNAME, PTS) writes physical coordinates ("point"),
%   one [x y (z)] row per point. For a 1-based pixel position p of an image
%   written by ELASTIXWRITEIMAGE the physical position is (p - 1) .* spacing.
%
%   ELASTIXWRITEPOINTS(FNAME, PTS, 'index') writes 0-based voxel indices.

if nargin < 3 || isempty(pointtype)
    pointtype = 'point';
end
pointtype = validatestring(pointtype, {'point', 'index'});
fid = fopen(char(fname), 'w');
if fid < 0
    error('elastixWritePoints:cannotWrite', 'Cannot write %s', char(fname));
end
closefile = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n%d\n', pointtype, size(pts, 1));
fmt = [strtrim(repmat('%.10f ', 1, size(pts, 2))) '\n'];
fprintf(fid, fmt, double(pts)');
end
