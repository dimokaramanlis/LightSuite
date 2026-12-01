function cptsreg = transformControlPoints(transpath, cpts)
%TRANSFORMCONTROLPOINTS Move physical points through an elastix transform.
%
%   CPTSREG = TRANSFORMCONTROLPOINTS(TRANSPATH, CPTS) applies the transform
%   file TRANSPATH to the N x 2 or N x 3 points CPTS, given in physical units
%   ((pixel - 1) * spacing, origin 0), and returns the transformed points.
%   elastix moves points from the fixed to the moving image.
%
%   See also ELASTIXTRANSFORM.

cptsreg = elastixTransform(cpts, transpath);
end
