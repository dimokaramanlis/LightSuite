function elastixWritePoints(fname, pts)
%ELASTIXWRITEPOINTS Write an N x 2 or N x 3 point list in elastix format.
%
%   ELASTIXWRITEPOINTS(FNAME, PTS) writes physical coordinates, one [x y (z)]
%   row per point. For a 1-based pixel position p of an image written by
%   ELASTIXWRITEIMAGE the physical position is (p - 1) .* spacing.

fid = fopen(char(fname), 'w');
if fid < 0
    error('elastixWritePoints:cannotWrite', 'Cannot write %s', char(fname));
end
fprintf(fid, 'point\n%d\n', size(pts, 1));
fprintf(fid, [strtrim(repmat('%.10f ', 1, size(pts, 2))) '\n'], double(pts)');
fclose(fid);
end
