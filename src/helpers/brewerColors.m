function cmap = brewerColors(name, n)
%BREWERCOLORS A few ColorBrewer palettes, without an external toolbox.
%
%   CMAP = BREWERCOLORS(NAME, N) returns N colours (N x 3, values 0-1) of the
%   palette NAME:
%     'Dark2'   8 qualitative colours
%     'Set1'    9 qualitative colours
%     'Paired'  12 qualitative colours, light/dark pairs
%     'YlOrRd'  sequential, yellow to dark red
%   For a qualitative palette the first N colours are returned; if N is
%   larger than the palette, colours are interpolated between its entries
%   (they are then no longer guaranteed to be easy to tell apart). The
%   sequential palette is always interpolated to N steps.
%
%   Colours from www.ColorBrewer.org by Cynthia A. Brewer, Geography,
%   Pennsylvania State University (Apache License 2.0).

switch lower(name)
    case 'dark2'
        base = [27 158 119; 217 95 2; 117 112 179; 231 41 138; 102 166 30; ...
                230 171 2; 166 118 29; 102 102 102];
        qualitative = true;
    case 'set1'
        base = [228 26 28; 55 126 184; 77 175 74; 152 78 163; 255 127 0; ...
                255 255 51; 166 86 40; 247 129 191; 153 153 153];
        qualitative = true;
    case 'paired'
        base = [166 206 227; 31 120 180; 178 223 138; 51 160 44; 251 154 153; ...
                227 26 28; 253 191 111; 255 127 0; 202 178 214; 106 61 154; ...
                255 255 153; 177 89 40];
        qualitative = true;
    case 'ylorrd'
        base = [255 255 204; 255 237 160; 254 217 118; 254 178 76; 253 141 60; ...
                252 78 42; 227 26 28; 189 0 38; 128 0 38];
        qualitative = false;
    otherwise
        error('brewerColors:unknownPalette', ...
            'Unknown palette "%s". Choose Dark2, Set1, Paired or YlOrRd.', name);
end
base = base / 255;
nb   = size(base, 1);
if qualitative && n <= nb
    cmap = base(1:n, :);
elseif n == 1
    cmap = base(1, :);
else
    cmap = interp1(1:nb, base, linspace(1, nb, n), 'linear');
end
end
