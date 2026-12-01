function atlases = listLightSuiteAtlases()
%LISTLIGHTSUITEATLASES Brain atlases that can be given as opts.atlasid.
%
%   LISTLIGHTSUITEATLASES() prints the Allen atlas and every atlas added with
%   ADDLIGHTSUITEATLAS (the folders below <.lightsuite>/atlases that hold an
%   atlas.json).
%
%   ATLASES = LISTLIGHTSUITEATLASES() returns them as a struct array with the
%   fields id, title, res (um) and folder instead.
%
%   See also ADDLIGHTSUITEATLAS, LOADBRAINATLAS.

allenfile = lightsuiteAtlasFile('annotation_10.nii.gz', false);
atlases   = struct('id', 'allen2020_10um', 'title', 'Allen mouse brain atlas (CCF 2020, 10 um)', ...
    'res', 10, 'folder', fileparts(allenfile));
if isempty(allenfile)
    atlases.folder = '(not installed: run setupLightSuite)';
end
found = dir(fullfile(lightsuiteHome('atlases'), '*', 'atlas.json'));
for ii = 1:numel(found)
    info = jsondecode(fileread(fullfile(found(ii).folder, found(ii).name)));
    [~, id] = fileparts(found(ii).folder);
    atlases(end+1) = struct('id', id, 'title', info.title, ...
        'res', info.resolution_um, 'folder', found(ii).folder); %#ok<AGROW>
end
if nargout == 0
    for ii = 1:numel(atlases)
        fprintf('  %-24s %s, %g um  (%s)\n', atlases(ii).id, atlases(ii).title, ...
            atlases(ii).res, atlases(ii).folder);
    end
    clear atlases
end
end
