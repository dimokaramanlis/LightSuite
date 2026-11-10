function y = lmNetInput(x, direction)
%LMNETINPUT Compress normalized intensities into the landmark net's input range.
%
%   Y = LMNETINPUT(X) maps the output of LMNORMALIZEVOLUME (background 0,
%   tissue 1, labelled cells and fibres up to 10 and beyond) to
%   sqrt(min(X, 9)), a range of [0 3] in which tissue contrast is not dwarfed
%   by the brightest structures.
%
%   Q = LMNETINPUT(X, 'quantize') returns the same as uint16, with 3 at
%   65535, which is how volumes are kept in memory during training.
%   Y = LMNETINPUT(Q, 'dequantize') undoes it.
%
%   See also LMNORMALIZEVOLUME.

if nargin < 2
    direction = 'forward';
end
switch direction
    case 'forward'
        y = sqrt(min(single(x), 9));
    case 'quantize'
        y = uint16(sqrt(min(single(x), 9)) * (65535 / 3));
    case 'dequantize'
        y = single(x) * (3 / 65535);
    otherwise
        error('lmNetInput:direction', 'Unknown direction ''%s''.', direction);
end
end
