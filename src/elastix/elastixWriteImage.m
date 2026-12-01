function mhdpath = elastixWriteImage(im, fname, spacing)
%ELASTIXWRITEIMAGE Write a 2D/3D array as a MetaImage (.mhd + .raw) pair.
%
%   MHDPATH = ELASTIXWRITEIMAGE(IM, FNAME, SPACING) writes IM for elastix /
%   transformix. FNAME is the file name with or without extension, SPACING
%   the voxel size along [x y z] = [columns rows planes] (default 1).
%
%   Conventions (shared by the whole elastix interface):
%     * MATLAB rows are y, columns are x: the array is stored as [x y z].
%     * The origin is 0, so the centre of the 1-based voxel (r, c, p) sits at
%       physical position ([c r p] - 1) .* SPACING.
%
%   See also ELASTIXREADIMAGE, ELASTIXREGISTER, ELASTIXTRANSFORM.

if ~(isnumeric(im) || islogical(im)) || ndims(im) > 3
    error('elastixWriteImage:badInput', 'The image must be a 2D or 3D numeric array.');
end
if islogical(im)
    im = uint8(im);
end
nd = ndims(im);
if nargin < 3 || isempty(spacing)
    spacing = ones(1, nd);
end
spacing = double(spacing(:)');
if isscalar(spacing)
    spacing = repmat(spacing, 1, nd);
end
spacing = spacing(1:nd);

switch class(im)
    case 'uint8',  mettype = 'MET_UCHAR';
    case 'int8',   mettype = 'MET_CHAR';
    case 'uint16', mettype = 'MET_USHORT';
    case 'int16',  mettype = 'MET_SHORT';
    case 'uint32', mettype = 'MET_UINT';
    case 'int32',  mettype = 'MET_INT';
    case 'single', mettype = 'MET_FLOAT';
    case 'double', mettype = 'MET_DOUBLE';
    otherwise
        error('elastixWriteImage:badClass', 'Images of class %s are not supported.', class(im));
end

[fdir, fbase] = fileparts(char(fname));
mhdpath = fullfile(fdir, [fbase '.mhd']);
rawname = [fbase '.raw'];
sz      = size(im, 1:nd);

fid = fopen(fullfile(fdir, rawname), 'w', 'ieee-le');
if fid < 0
    error('elastixWriteImage:cannotWrite', 'Cannot write %s', fullfile(fdir, rawname));
end
closeraw = onCleanup(@() fclose(fid));
% plane by plane, so that no permuted copy of the whole volume is needed
for iz = 1:size(im, 3)
    fwrite(fid, im(:, :, iz).', class(im));
end
clear closeraw

fid = fopen(mhdpath, 'w');
if fid < 0
    error('elastixWriteImage:cannotWrite', 'Cannot write %s', mhdpath);
end
closemhd = onCleanup(@() fclose(fid));
numstr = @(v) strtrim(sprintf('%.17g ', v));
fprintf(fid, 'ObjectType = Image\n');
fprintf(fid, 'NDims = %d\n', nd);
fprintf(fid, 'BinaryData = True\n');
fprintf(fid, 'BinaryDataByteOrderMSB = False\n');
fprintf(fid, 'CompressedData = False\n');
fprintf(fid, 'Offset = %s\n', numstr(zeros(1, nd)));
fprintf(fid, 'ElementSpacing = %s\n', numstr(spacing));
fprintf(fid, 'DimSize = %s\n', numstr(sz([2 1 3:nd])));
fprintf(fid, 'ElementType = %s\n', mettype);
fprintf(fid, 'ElementDataFile = %s\n', rawname);
end
