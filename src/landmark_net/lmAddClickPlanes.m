function report = lmAddClickPlanes(dataroot, datasetdir)
%LMADDCLICKPLANES Add the GUI slice plane of every landmark to a dataset.
%
%   REPORT = LMADDCLICKPLANES(DATAROOT, DATASETDIR) goes through the brains
%   and cords of a dataset written by LMBUILDDATASET (from DATAROOT, with the
%   options stored in its index.mat) and appends to each sample file
%
%     planedim   N x 1, the GUI dimension each landmark's slice was
%                perpendicular to (0: unknown)
%     planeQ     3 x 3 rotation, GUI volume offsets -> stored volume offsets
%
%   (see LMCLICKPLANES). LMTRAINNETWORK uses them to cut training slices on
%   the planes the users saw. Nothing else in the files is touched. The
%   atlases need no entry: an atlas landmark was clicked on a cardinal slice
%   and carries its slice number as an integer coordinate.
%
%   REPORT is a table with one row per sample: the fraction of landmarks
%   with a known plane, the largest distance of a landmark from its plane
%   (voxels), and the angle in degrees between the GUI frame and the atlas
%   orientation the dataset already holds (R0).
%
%   LMBUILDDATASET calls this at the end of a build.
%
%   See also LMCLICKPLANES, LMBUILDDATASET, LMTRAINNETWORK.

L = load(fullfile(datasetdir, 'index.mat'));
o = L.buildopts;
S = lmListSamples(dataroot, 'WorkRoot', o.WorkRoot, 'SliceRoot', o.SliceRoot, 'ExtraBrains', o.ExtraBrains);
S = S(ismember({S.kind}, {'brain', 'cord'}));
rows = cell(0, 1);
for ii = 1:numel(S)
    f = fullfile(datasetdir, [S(ii).name '.mat']);
    if ~exist(f, 'file')
        continue
    end
    if strcmp(S(ii).kind, 'brain')
        sp = lmBrainClicks(S(ii).folder, 'WorkFolder', S(ii).work);
    else
        sp = lmCordClicks(S(ii).folder);
    end
    D = load(f, 'pts', 'R0');
    assert(isequal(size(D.pts), size(sp)) && max(abs(D.pts - sp), [], 'all') < 1e-6, ...
        'lmAddClickPlanes:mismatch', 'The landmarks in %s are not those of %s.', f, S(ii).folder);
    pl = lmClickPlanes(S(ii).kind, S(ii).folder, sp);
    planedim = pl.dim;  %#ok<NASGU>
    planeQ   = pl.Q;    %#ok<NASGU>
    save(f, 'planedim', 'planeQ', '-append');
    ang = acosd(min(max((trace(pl.Q' * D.R0) - 1) / 2, -1), 1));
    rows{end+1, 1} = table({S(ii).name}, {S(ii).kind}, mean(pl.dim > 0), pl.resid, pl.scale, ang, ...
        'VariableNames', {'name', 'kind', 'fracknown', 'resid', 'scale', 'angleToR0'}); %#ok<AGROW>
end
report = vertcat(rows{:});
end
