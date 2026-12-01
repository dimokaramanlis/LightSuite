function [volumecounts, volumeareas, cellatlasids] = groupCellsIntoLeafRegions(cellcoords, annvol, groupinds, atlasres)
%GROUPCELLSINTOLEAFREGIONS Count atlas-space points per region and hemisphere.
%
%   [COUNTS, VOLUMES, IDS] = GROUPCELLSINTOLEAFREGIONS(CELLCOORDS, ANNVOL,
%   GROUPINDS, ATLASRES) counts the points CELLCOORDS ([x y z] voxels of the
%   annotation volume ANNVOL) in the regions GROUPINDS (annotation values).
%   COUNTS has one column per half of dimension 3 (first half, second half),
%   VOLUMES is the region volume in mm3, for the voxel size ATLASRES in um
%   (default 10, the Allen atlas).

if nargin < 4 || isempty(atlasres)
    atlasres = 10;
end
voxelmm3 = 1e-6;                       % 10 um voxel, the exact historical value
if atlasres ~= 10
    voxelmm3 = (atlasres * 1e-3)^3;
end
% the region table may list values that do not occur in the volume
Ngroups = max(double(max(annvol, [], 'all')), max(double(groupinds(:)))) + 1;
%--------------------------------------------------------------------------
ileft          = cellcoords(:, 3) > size(annvol, 3)/2;
linearIndicesL = sub2ind(size(annvol),  cellcoords(ileft, 2),  cellcoords(ileft, 1),  cellcoords(ileft, 3));
linearIndicesR = sub2ind(size(annvol), cellcoords(~ileft, 2), cellcoords(~ileft, 1), cellcoords(~ileft, 3));
cellatlasidsR  = annvol(linearIndicesR);
cellatlasidsL  = annvol(linearIndicesL);
cellatlasids   = {[find(~ileft) uint64(cellatlasidsR)], [find(ileft) uint64(cellatlasidsL)]};
%--------------------------------------------------------------------------
% calculate areas
volumeareas = accumarray(reshape(annvol+1, numel(annvol), 1), 1, [Ngroups 1], @sum);
volumeareas = volumeareas*voxelmm3; % in mm3
%--------------------------------------------------------------------------
% calculate counts
volumecountsR = accumarray(cellatlasidsR+1, 1, [Ngroups 1], @sum);
volumecountsL = accumarray(cellatlasidsL+1, 1, [Ngroups 1], @sum);
volumecounts  = [volumecountsR volumecountsL];
%--------------------------------------------------------------------------
volumecounts = volumecounts(groupinds+1,:);
volumeareas  = volumeareas(groupinds+1,:);
%--------------------------------------------------------------------------
end