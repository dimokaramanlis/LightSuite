function sliceinfo = checkSliceAtlasSettings(sliceinfo, atlas)
%CHECKSLICEATLASSETTINGS Make the slice settings agree with the chosen atlas.
%
%   SLICEINFO = CHECKSLICEATLASSETTINGS(SLICEINFO, ATLAS) takes the settings
%   of a slice volume (local_settings.txt) and the atlas loaded with
%   LOADBRAINATLAS, and
%     - sets px_atlas to the voxel size of the atlas (with a note if the
%       settings said something else),
%     - checks that atlasaplims, the range of atlas planes along the
%       anteroposterior axis that the slices can come from, lies inside the
%       atlas. The default, [180 1079], is meant for the 10 um Allen atlas.
%
%   See also ALIGNSLICEVOLUME, LOADBRAINATLAS, PARSESETTINGSFILE.

sliceinfo.atlasid = atlas.id;
if ~isfield(sliceinfo, 'px_atlas') || sliceinfo.px_atlas ~= atlas.res
    if isfield(sliceinfo, 'px_atlas')
        fprintf('px_atlas = %g in the settings, but atlas %s has %g um voxels: using %g.\n', ...
            sliceinfo.px_atlas, atlas.id, atlas.res, atlas.res);
    end
    sliceinfo.px_atlas = atlas.res;
end

nap  = atlas.size(1);
lims = sliceinfo.atlasaplims;
if numel(lims) ~= 2 || lims(1) < 1 || lims(2) > nap || lims(1) >= lims(2) || any(lims ~= round(lims))
    error('checkSliceAtlasSettings:aplims', ...
        ['atlasaplims = %s does not fit atlas %s, which has %d planes along the anteroposterior ' ...
         'axis. Set atlasaplims in local_settings.txt to the first and last plane of the atlas ' ...
         'that your slices can come from, e.g. atlasaplims = [1 %d] for the whole atlas.'], ...
        mat2str(lims), atlas.id, nap, nap);
end
end
