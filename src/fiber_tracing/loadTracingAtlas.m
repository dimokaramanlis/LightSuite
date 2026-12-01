function atlas = loadTracingAtlas(source)
% LOADTRACINGATLAS  Load the annotation volume and region look-up used by
%   the tracing tools (GRIN lens / Neuropixels probes).
%
%   ATLAS = loadTracingAtlas(SOURCE)
%
%   SOURCE names the atlas: an atlas id, or the transform_params / regopts
%   struct of the sample (its field 'atlasid'). Without SOURCE, or for
%   samples registered before atlases could be chosen, the Allen CCF is
%   loaded. See LOADBRAINATLAS.
%
%   Output struct ATLAS
%   -------------------
%   .id        – atlas id.
%   .res       – voxel size in um.
%   .isallen   – true for the Allen CCF (the brain outline drawn in the 3-D
%                plots exists for that atlas only).
%   .av        – 3-D annotation volume of region indices, indexed as
%                av(AP, DV, ML).  Outside-brain voxels are 0.
%   .areaidx   – column vector of region indices.
%   .acronyms  – cell array of region acronyms, aligned with .areaidx.
%   .names     – cell array of full region names, aligned with .areaidx.
%   .colors    – N×3 RGB (0–255) region colours, aligned with .areaidx.

    if nargin < 1
        source = '';
    end
    full = loadBrainAtlas(source, 'annotation');

    atlas.id       = full.id;
    atlas.res      = full.res;
    atlas.isallen  = full.isallen;
    atlas.av       = full.av;
    atlas.areaidx  = full.regions.index;
    atlas.acronyms = full.regions.acronym;
    atlas.names    = full.regions.name;
    atlas.colors   = [full.regions.red, full.regions.green, full.regions.blue];
end
