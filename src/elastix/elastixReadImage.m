function [im, info] = elastixReadImage(mhdpath, what)
%ELASTIXREADIMAGE Read a MetaImage (.mhd/.raw) written by elastix/transformix.
%
%   IM = ELASTIXREADIMAGE(MHDPATH) returns scalar images as [rows cols planes]
%   (the inverse of ELASTIXWRITEIMAGE) in their stored class.
%
%   Vector images (the deformation field of transformix) are returned as
%   [ncomp x y z]: components first and in elastix (x, y, z) order, spatial
%   axes in elastix order too, i.e. NOT swapped to rows/columns.
%
%   [IM, INFO] = ... also returns the header: Size ([x y z]), Spacing,
%   Offset, NumberOfChannels, ElementType.
%
%   INFO = ELASTIXREADIMAGE(MHDPATH, 'header') reads the header only.
%
%   See also ELASTIXWRITEIMAGE, ELASTIXTRANSFORM.

mhdpath = char(mhdpath);
txt = fileread(mhdpath);
hdr = regexp(txt, '(?m)^[ \t]*(\w+)[ \t]*=[ \t]*([^\r\n]*?)[ \t]*\r?$', 'tokens');
hdr = vertcat(hdr{:});
get = @(key) hdr(strcmpi(hdr(:, 1), key), 2);

info.Size             = sscanf(char(get('DimSize')), '%f')';
info.Spacing          = sscanf(char(get('ElementSpacing')), '%f')';
offset                = [get('Offset'); get('Position'); get('Origin')];
info.Offset           = zeros(size(info.Size));
if ~isempty(offset)
    info.Offset       = sscanf(offset{1}, '%f')';
end
info.NumberOfChannels = 1;
nchan = get('ElementNumberOfChannels');
if ~isempty(nchan)
    info.NumberOfChannels = str2double(nchan{1});
end
info.ElementType = char(get('ElementType'));
if isempty(info.Spacing)
    info.Spacing = sscanf(char(get('ElementSize')), '%f')';
end

compressed = get('CompressedData');
if ~isempty(compressed) && strcmpi(compressed{1}, 'true')
    error('elastixReadImage:compressed', ...
        'Compressed MetaImages are not supported (set CompressResultImage to "false"): %s', mhdpath);
end

switch upper(info.ElementType)
    case 'MET_UCHAR',  cls = 'uint8';
    case 'MET_CHAR',   cls = 'int8';
    case 'MET_USHORT', cls = 'uint16';
    case 'MET_SHORT',  cls = 'int16';
    case 'MET_UINT',   cls = 'uint32';
    case 'MET_INT',    cls = 'int32';
    case 'MET_FLOAT',  cls = 'single';
    case 'MET_DOUBLE', cls = 'double';
    otherwise
        error('elastixReadImage:badType', 'Unsupported element type %s in %s', info.ElementType, mhdpath);
end

endian = 'ieee-le';
msb = [get('ElementByteOrderMSB'); get('BinaryDataByteOrderMSB')];
if ~isempty(msb) && strcmpi(msb{1}, 'true')
    endian = 'ieee-be';
end

if nargin > 1 && strcmpi(what, 'header')
    im = info;
    return
end

datafile = char(get('ElementDataFile'));
if strcmpi(datafile, 'LOCAL')
    error('elastixReadImage:localData', 'MetaImages with embedded data (.mha) are not supported: %s', mhdpath);
end
rawpath = fullfile(fileparts(mhdpath), datafile);
fid = fopen(rawpath, 'r', endian);
if fid < 0
    error('elastixReadImage:cannotRead', 'Cannot open %s', rawpath);
end
closeraw = onCleanup(@() fclose(fid));
nexpected = prod(info.Size) * info.NumberOfChannels;
im = fread(fid, nexpected, ['*' cls]);
if numel(im) ~= nexpected
    error('elastixReadImage:truncated', '%s holds %d values, %d expected.', rawpath, numel(im), nexpected);
end

if info.NumberOfChannels > 1
    im = reshape(im, [info.NumberOfChannels, info.Size]);
else
    im = reshape(im, [info.Size, 1]);
    im = permute(im, [2 1 3]);
end
end
