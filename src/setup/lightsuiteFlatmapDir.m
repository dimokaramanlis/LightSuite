function folder = lightsuiteFlatmapDir()
%LIGHTSUITEFLATMAPDIR Default folder of the Allen cortical flatmap files.
%
%   FOLDER = LIGHTSUITEFLATMAPDIR() returns the folder filled by
%   setupLightSuite('components', 'flatmap') if it exists, otherwise the
%   location used before setupLightSuite existed (D:\AllenAtlas\flatmaps).
%   The flatmap functions also write their caches there.
%
%   See also SETUPLIGHTSUITE, CELLSTOFLATMAP, FUSIVOLUMETOFLATMAP.

found = lightsuiteAtlasFile('flatmap_butterfly.h5', false);
if ~isempty(found)
    folder = fileparts(found);
else
    folder = 'D:\AllenAtlas\flatmaps';
end
end
