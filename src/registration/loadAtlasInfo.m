function [tv, av, pinfo, atlasres] = loadAtlasInfo(atlasid)
%LOADATLASINFO Template, annotation and region table of an atlas.
%
%   [TV, AV, PINFO, ATLASRES] = LOADATLASINFO(ATLASID) with ATLASID one of
%       'allen2020_10um'      Allen CCFv3 (2020 parcellation), 10 um
%       'allen2020fusi_50um'  vessel atlas for fUS, 50 um
%       'spinalcord'          spinal cord atlas (Fiederling et al. 2021),
%                             native 10 x 10 x 20 um
%       any other id          an atlas added with ADDLIGHTSUITEATLAS
%   ATLASRES is the voxel size in mm. PINFO is the region table: the Allen
%   parcellation_to_parcellation_term_membership.csv, Atlas_Regions.csv for
%   the cord, or the region table of your own atlas (columns index, name,
%   ...). Use atlasNameLookup(PINFO) to get region names from AV values.
%
%   The fUS vessel atlas (vessel_atlas_template.nii.gz and
%   vessel_atlas_annotation.nii.gz, see prepare_fusi_atlas and the LightSuite
%   dataset) is looked for in <.lightsuite>/atlases/allen2020fusi_50um.
%
%   See also LOADBRAINATLAS, ADDLIGHTSUITEATLAS, ATLASNAMELOOKUP.

loadav = nargout > 1;
av     = [];

switch atlasid
    case 'allen2020_10um'
        parts = 'template';
        if loadav
            parts = 'all';
        end
        atlas    = loadBrainAtlas(atlasid, parts);
        tv       = atlas.tv;
        av       = atlas.av;
        pinfo    = atlas.parcelinfo;
        atlasres = [1 1 1]*0.01;
    case 'allen2020fusi_50um'
        fusiatlaspath = fusiAtlasFolder();
        tv       = niftiread(fullfile(fusiatlaspath, 'vessel_atlas_template.nii.gz'));
        if loadav
            av   = niftiread(fullfile(fusiatlaspath, 'vessel_atlas_annotation.nii.gz'));
        end
        pinfo    = readtable(lightsuiteAtlasFile('parcellation_to_parcellation_term_membership.csv'));
        atlasres = [1 1 1]*0.05;
    case 'spinalcord'
        % volumes at native resolution, as distributed (no long-axis flip)
        [tv, av, pinfo, ~, atlasresum] = loadSpinalCordAtlas();
        atlasres = atlasresum * 1e-3;
    otherwise
        % an atlas added with addLightSuiteAtlas
        parts = 'template';
        if loadav
            parts = 'all';
        end
        atlas    = loadBrainAtlas(atlasid, parts);
        tv       = atlas.tv;
        av       = atlas.av;
        pinfo    = atlas.regions;
        atlasres = [1 1 1] * atlas.res * 1e-3;
end
end

%==========================================================================
function folder = fusiAtlasFolder()
candidates = {lightsuiteHome('atlases', 'allen2020fusi_50um'), ...
    fileparts(which('vessel_atlas_template.nii.gz')), ...
    'D:\fusi_test\new_atlas'};   % where prepare_fusi_atlas writes it
for ii = 1:numel(candidates)
    if ~isempty(candidates{ii}) && isfile(fullfile(candidates{ii}, 'vessel_atlas_template.nii.gz'))
        folder = candidates{ii};
        return
    end
end
error('loadAtlasInfo:noFusiAtlas', ...
    ['The fUS vessel atlas was not found. Copy vessel_atlas_template.nii.gz and ' ...
     'vessel_atlas_annotation.nii.gz (folder fUS_vascular_atlas of the LightSuite dataset, ' ...
     'or the output of prepare_fusi_atlas) into %s.'], candidates{1});
end
