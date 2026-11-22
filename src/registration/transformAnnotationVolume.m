function avreg = transformAnnotationVolume(transpath, av, avscale)
%TRANSFORMANNOTATIONVOLUME Warp an annotation (label) image with an elastix transform.
%
%   AVREG = TRANSFORMANNOTATIONVOLUME(TRANSPATH, AV, AVSCALE) resamples the
%   2D/3D label image AV (voxel size AVSCALE, origin 0) with the transform
%   file TRANSPATH using nearest-neighbour interpolation, so that labels are
%   not mixed. The result is double.
%
%   See also ELASTIXTRANSFORM.

changes = struct('ResultImagePixelType', 'double', 'FinalBSplineInterpolationOrder', 0);
avreg   = elastixTransform(av, transpath, 'spacing', avscale.*[1 1 1], 'set', changes);
end
