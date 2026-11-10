function vol = lmCordVolume(folder)
%LMCORDVOLUME Rebuild the straightened 20 um cord volume of a registration.
%
%   VOL = LMCORDVOLUME(FOLDER) returns the volume the cord control point GUI
%   showed and the B-spline registration ran on (what
%   initializeCordRegistration saves as cord_straight_register_20um.tif). It is
%   rebuilt from the stored registration channel in the registration folder
%   FOLDER by replaying the steps recorded in transform_params.mat: permute
%   the long axis last, crop to the cord, and apply the per-slice rigid
%   transforms into the cross-sectional frame of the atlas.
%
%   See also LMCORDCLICKS, INITIALIZECORDREGISTRATION, TRANSFORMCORDIMAGESLICES.

regopts = loadRegOpts(folder);
tr      = load(fullfile(folder, 'transform_params.mat'));

regchan = getOr(regopts, 'regchan', 1);
volfile = dir(fullfile(folder, sprintf('chan_%d_sample_register_*um.tif', regchan)));
assert(~isempty(volfile), 'lmCordVolume:noVolume', ...
    'No registration volume for channel %d in %s.', regchan, folder);
regvol  = readDownStack(fullfile(volfile(1).folder, volfile(1).name));
regvol  = permute(regvol, tr.how_to_perm);

% as prepareCordSampleForRegistration: empty voxels take the background level
vals    = regvol(1:max(1, floor(numel(regvol) / 2e5)):end);
backval = mode(vals(vals > 0));
regvol(regvol == 0) = backval;

cropvol = regvol(tr.samp_ikeepy(1):tr.samp_ikeepy(2), ...
                 tr.samp_ikeepx(1):tr.samp_ikeepx(2), ...
                 tr.samp_ikeeplong(1):tr.samp_ikeeplong(2));
assert(size(cropvol, 3) == numel(tr.slicetforms), 'lmCordVolume:sliceMismatch', ...
    'The cropped volume has %d slices but there are %d straightening transforms.', ...
    size(cropvol, 3), numel(tr.slicetforms));
vol = transformCordImageSlices(cropvol, tr.slicetforms, imref2d(tr.atlassize([1 2])));
end
