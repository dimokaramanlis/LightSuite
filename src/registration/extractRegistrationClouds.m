function [ls_cloud, tv_cloud, info] = extractRegistrationClouds(backvol, permvec, tvreg, avreg, method, cloudthres)
%EXTRACTREGISTRATIONCLOUDS Point clouds of the sample and of the atlas.
%
%   [LS_CLOUD, TV_CLOUD] = EXTRACTREGISTRATIONCLOUDS(BACKVOL, PERMVEC, TVREG, AVREG)
%   returns the two point clouds the automatic initialisation matches
%   (initializeRegistration): one of the registration volume of the sample
%   (BACKVOL, any numeric class, as read from the file; it is brought to
%   the orientation of the atlas with PERMVEC, see permuteBrainVolume), and
%   one of the atlas template TVREG with its
%   annotation AVREG, both at the registration voxel size. Points are
%   [x y z] = [column row plane], in voxels.
%
%   [...] = EXTRACTREGISTRATIONCLOUDS(..., METHOD) chooses how:
%     'tissue'    (default) both clouds are made by the same function,
%                 EXTRACTTISSUECLOUD: the tissue is told from the background
%                 first, and the cloud is the surface of the tissue together
%                 with the edges inside it.
%     'gradient'  the method used before: voxels with a large gradient
%                 relative to their intensity (EXTRACTSAMPLEPOINTS for the
%                 sample, EXTRACTVOLUMEPOINTSGRADIENT for the atlas).
%                 CLOUDTHRES (default 5) is its threshold for the sample.
%
%   [..., INFO] = ... also returns what was measured on the way (INFO.sample
%   and INFO.atlas, see EXTRACTTISSUECLOUD; empty for 'gradient').
%
%   See also EXTRACTTISSUECLOUD, INITIALIZEREGISTRATION.

if nargin < 5 || isempty(method)
    method = 'tissue';
end
if nargin < 6 || isempty(cloudthres)
    cloudthres = 5;
end
info = struct('sample', [], 'atlas', []);
switch lower(method)
    case 'gradient'
        % the sample is scaled by the brightest voxels of its central block
        centpx    = round(size(backvol)/2);
        naround   = round(min(centpx)/3);
        centind   = centpx + (-naround:naround)';
        topval    = quantile(backvol(centind(:,1), centind(:,2), centind(:,3)), 0.999, 'all')*2;
        newvol    = single(backvol)/single(topval);
        ls_cloud  = extractSamplePoints(permuteBrainVolume(newvol, permvec), cloudthres);

        tvforpoints             = single(tvreg);
        tvforpoints(avreg == 0) = 0;
        tv_cloud                = extractVolumePointsGradient(tvforpoints, 20, 5);
    case 'tissue'
        [ls_cloud, info.sample] = extractTissueCloud(permuteBrainVolume(backvol, permvec));
        [tv_cloud, info.atlas]  = extractTissueCloud(tvreg, 'Mask', avreg > 0, 'MaxPoints', 4e6);
    otherwise
        error('extractRegistrationClouds:method', 'Unknown method "%s" (''tissue'' or ''gradient'').', method);
end
end
