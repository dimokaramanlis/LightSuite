function atlas = loadBrainAtlas(atlasid, parts)
%LOADBRAINATLAS The brain atlas a sample is registered to, in one struct.
%
%   ATLAS = LOADBRAINATLAS(ATLASID) loads the atlas ATLASID: the Allen mouse
%   brain atlas ('allen2020_10um', the default when ATLASID is empty) or an
%   atlas added with ADDLIGHTSUITEATLAS. ATLASID can also be a struct that
%   names the atlas in its field 'atlasid' (regopts, transform_params, the
%   options of a slice volume); a struct without that field means the Allen
%   atlas, so that samples processed before atlases could be chosen still
%   work.
%
%   ATLAS = LOADBRAINATLAS(ATLASID, PARTS) loads only what is needed. PARTS is
%   'all' (default), 'template', 'annotation' or 'info' (no volumes).
%
%   Fields of ATLAS
%     id        atlas id
%     title     description
%     folder    folder of the atlas files
%     res       voxel size in um (isotropic)
%     size      size of the volumes, [AP DV ML]
%     tv        template volume ([] if not loaded)
%     av        annotation volume ([] if not loaded): one integer per voxel,
%               0 outside the brain, the values of REGIONS.index elsewhere
%     regions   table with one row per region, sorted by index:
%                 index      value in AV
%                 name       region name
%                 acronym    short name
%                 structure  name of the region one level up
%                 division   name of the major division
%                 red, green, blue   colour, 0-255
%     isallen   true for the Allen CCF, which the Allen-only functions
%               (flatmaps, reference densities, brain outline) check
%     parcelinfo  Allen only: the full parcellation table
%
%   All volumes are arranged as [AP DV ML], with the midline in the middle of
%   the third dimension.
%
%   See also ADDLIGHTSUITEATLAS, LISTLIGHTSUITEATLASES, BRAINATLASID, LOADATLASINFO.

if nargin < 2 || isempty(parts)
    parts = 'all';
end
parts   = validatestring(parts, {'all', 'template', 'annotation', 'info'});
if nargin < 1
    atlasid = '';
end
atlasid = brainAtlasId(atlasid);
loadtv  = any(strcmp(parts, {'all', 'template'}));
loadav  = any(strcmp(parts, {'all', 'annotation'}));

atlas = struct('id', atlasid, 'title', '', 'folder', '', 'res', [], 'size', [], ...
    'tv', [], 'av', [], 'regions', table(), 'isallen', false, 'parcelinfo', []);

if strcmp(atlasid, 'allen2020_10um')
    tvfile = lightsuiteAtlasFile('average_template_10.nii.gz');
    avfile = lightsuiteAtlasFile('annotation_10.nii.gz');
    atlas.title      = 'Allen mouse brain atlas (CCF 2020, 10 um)';
    atlas.folder     = fileparts(avfile);
    atlas.res        = 10;
    atlas.isallen    = true;
    atlas.parcelinfo = readtable(lightsuiteAtlasFile('parcellation_to_parcellation_term_membership.csv'));
    atlas.regions    = allenRegions(atlas.parcelinfo);
else
    folder = lightsuiteHome('atlases', atlasid);
    meta   = fullfile(folder, 'atlas.json');
    if ~isfile(meta)
        known = listLightSuiteAtlases();
        error('loadBrainAtlas:unknownAtlas', ...
            ['Atlas "%s" was not found (no %s).\nAvailable atlases: %s.\n' ...
             'Add your own with addLightSuiteAtlas.'], atlasid, meta, strjoin({known.id}, ', '));
    end
    info   = jsondecode(fileread(meta));
    tvfile = fullfile(folder, 'template.nii.gz');
    avfile = fullfile(folder, 'annotation.nii.gz');
    atlas.title   = info.title;
    atlas.folder  = folder;
    atlas.res     = info.resolution_um;
    atlas.regions = userRegions(fullfile(folder, 'regions.csv'));
end

if loadtv
    atlas.tv = niftiread(tvfile);
end
if loadav
    atlas.av = niftiread(avfile);
end
if loadav
    atlas.size = size(atlas.av);
elseif loadtv
    atlas.size = size(atlas.tv);
else
    hdr        = niftiinfo(avfile);
    atlas.size = hdr.ImageSize;
end
end

%==========================================================================
function regions = allenRegions(parcelinfo)
% One row per value of annotation_10 (the 'substructure' level), with the
% names of the levels above it. Same order as the tables LightSuite has
% always written.
level = @(name) strcmp(parcelinfo.parcellation_term_set_name, name);
sub   = parcelinfo(level('substructure'), :);
[index, ib] = unique(sub.parcellation_index);
sub         = sub(ib, :);
regions = table(index, sub.parcellation_term_name, sub.parcellation_term_acronym, ...
    'VariableNames', {'index', 'name', 'acronym'});
for lv = {'structure', 'division'}
    rows     = parcelinfo(level(lv{1}), :);
    [~, ibl] = unique(rows.parcellation_index);
    regions.(lv{1}) = rows.parcellation_term_name(ibl);
end
regions.red   = sub.red;
regions.green = sub.green;
regions.blue  = sub.blue;
end

%--------------------------------------------------------------------------
function regions = userRegions(csvfile)
opts    = detectImportOptions(csvfile, 'Delimiter', ';');
textual = intersect({'name', 'acronym', 'structure', 'division'}, opts.VariableNames);
opts    = setvartype(opts, textual, 'char');
regions = readtable(csvfile, opts);
regions = sortrows(regions, 'index');
end
