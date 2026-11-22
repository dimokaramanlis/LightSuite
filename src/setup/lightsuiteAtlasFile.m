function fpath = lightsuiteAtlasFile(fname, required)
%LIGHTSUITEATLASFILE Full path of an atlas (or other downloaded) file.
%
%   FPATH = LIGHTSUITEATLASFILE(FNAME) looks for FNAME, for example
%   'annotation_10.nii.gz' or 'Segments.csv', in
%     1. the folders filled by setupLightSuite (below lightsuiteHome()),
%     2. the MATLAB path (installations that predate setupLightSuite),
%   and throws an error that says how to get the file if it is not found.
%
%   FPATH = LIGHTSUITEATLASFILE(FNAME, false) returns '' instead of an error.
%
%   Files of one atlas sit in one folder, so FILEPARTS(FPATH) is the atlas
%   folder.
%
%   See also SETUPLIGHTSUITE, LIGHTSUITEHOME, LIGHTSUITERESOURCES.

persistent resources
if isempty(resources)
    resources = lightsuiteResources();
end
if nargin < 2
    required = true;
end
fname = char(fname);

fpath     = '';
component = '';
for ii = 1:numel(resources)
    if any(strcmp(fname, {resources(ii).files.name}))
        component = resources(ii).name;
        candidate = fullfile(lightsuiteHome(), resources(ii).folder, fname);
        if isfile(candidate)
            fpath = candidate;
            return
        end
    end
end

onpath = which(fname);
if ~isempty(onpath)
    fpath = onpath;
    return
end

if required
    if isempty(component)
        error('lightsuiteAtlasFile:notFound', ...
            '%s was not found in %s or on the MATLAB path.', fname, lightsuiteHome());
    else
        error('lightsuiteAtlasFile:notFound', ...
            ['%s was not found. Run setupLightSuite (or setupLightSuite(''components'', ''%s'')) ' ...
             'to download it into %s.'], fname, component, lightsuiteHome());
    end
end
end
