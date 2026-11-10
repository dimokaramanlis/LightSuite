function cmap = lmMagma(n)
%LMMAGMA The magma colormap.
%
%   CMAP = LMMAGMA(N) returns an N x 3 colormap (default 256) running from
%   black through purple and orange to pale yellow. It is perceptually
%   uniform and its lightness rises steadily, so on top of a grey image a
%   higher value always reads as brighter. MATLAB does not ship it; this is a
%   linear interpolation between nine anchor colours of the original map
%   (van der Walt and Smith, matplotlib).
%
%   See also LMPLOTSALIENCY.

if nargin < 1
    n = 256;
end
anchors = [ ...
      0   0   4
     29  17  71
     81  18 124
    130  38 129
    182  54 121
    230  81 100
    251 136  97
    254 194 135
    252 253 191] / 255;
cmap = interp1(linspace(0, 1, size(anchors, 1)), anchors, linspace(0, 1, n));
end
