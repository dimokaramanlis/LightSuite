function atlasid = brainAtlasId(source)
%BRAINATLASID Id of the brain atlas named by an option struct or a string.
%
%   ATLASID = BRAINATLASID(SOURCE) returns SOURCE itself if it is an atlas id,
%   the field 'atlasid' if SOURCE is a struct (regopts, transform_params,
%   slice options), and 'allen2020_10um' if SOURCE is empty or a struct
%   without that field: samples processed before atlases could be chosen
%   were registered to the Allen atlas.
%
%   See also LOADBRAINATLAS, ADDLIGHTSUITEATLAS.

default = 'allen2020_10um';
if isstruct(source)
    atlasid = default;
    if isfield(source, 'atlasid') && ~isempty(source.atlasid)
        atlasid = source.atlasid;
    end
elseif isempty(source)
    atlasid = default;
else
    atlasid = source;
end
atlasid = char(atlasid);
end
