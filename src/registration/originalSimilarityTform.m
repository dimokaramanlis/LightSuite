function transinit = originalSimilarityTform(samppts, atlaspts, params)
%UNTITLED Summary of this function goes here

%==========================================================================
% downsample clouds to a reasonable size
Ndownls      = max(round(samppts.Count/1e4), 6);
Ndowntv      = max(round(atlaspts.Count/5e4), 6);

% (pcdownsample 'nonuniformGridSample' is not controlled by rng and gave a
% different transform on every run)
ls_cloud_use = downsampleCloudNonuniform(samppts, Ndownls);
tv_cloud_use = downsampleCloudNonuniform(atlaspts, Ndowntv);
tvpoints = tv_cloud_use.Location;
lspoints = ls_cloud_use.Location;
%==========================================================================
% Perform basic similarity transform
[yreg,bfit] = pcregisterBCPD(tvpoints, lspoints, 'TransformType','Similarity',...
    'BCPDPath', params.bpcdpath, 'OutlierRatio', params.outlierratio, ...
    'Gamma', 1, Verbose = false, ConvergenceTolerance=1e-8);
% % remove points that seem off
[~, Dclosest]  = knnsearch(yreg, lspoints);
[~, Dclosest2] = knnsearch(lspoints, yreg);
irem = Dclosest >25;
irem2 = Dclosest2 >25;
%==========================================================================
% % repeat transform estimation
[yreg,bfit] = pcregisterBCPD(tvpoints(~irem2,:), lspoints(~irem,:), 'TransformType','Similarity',...
    'BCPDPath', params.bpcdpath, 'OutlierRatio', params.outlierratio, ...
    'Gamma', 1, Verbose = false, ConvergenceTolerance=1e-8);
% [~, Dclosest2] = knnsearch(yreg, lspoints);

tformfit  = bfit.invert;
transinit = affinetform3d(tformfit.A);
%==========================================================================
end