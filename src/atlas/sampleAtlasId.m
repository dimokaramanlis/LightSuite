function atlasid = sampleAtlasId(procpath)
%SAMPLEATLASID Id of the atlas a sample (brain or slice volume) was registered to.
%
%   ATLASID = SAMPLEATLASID(PROCPATH) reads it from transform_params.mat or
%   regopts.mat in the LightSuite folder of the sample. Samples registered
%   before atlases could be chosen give 'allen2020_10um'.
%
%   See also BRAINATLASID, LOADBRAINATLAS.

atlasid = brainAtlasId([]);
for fname = {'transform_params.mat', 'regopts.mat'}
    fpath = fullfile(procpath, fname{1});
    if isfile(fpath) && ismember('atlasid', who('-file', fpath))
        saved   = load(fpath, 'atlasid');
        atlasid = brainAtlasId(saved);
        return
    end
end
end
