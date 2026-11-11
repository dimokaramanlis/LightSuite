function [img, info] = lmSliceRecoverImages(folder, varargin)
%LMSLICERECOVERIMAGES Rebuild the 20 um sections of a sectioned brain from volume_centered.
%
%   IMG = LMSLICERECOVERIMAGES(FOLDER) returns the sections of a brain
%   registered with the slice module as an H x W x Nsec x Nchan uint16 array
%   on the 20 um grid the landmarks were placed on (see LMSLICECLICKS), for
%   registration folders that no longer hold the aligned sections
%   (sample_register_20um.tif, volume_aligned) but still have
%
%     volume_centered/    the sections as imaged, one file per channel
%     volume_registered/  the sections warped into the atlas
%     volume_for_ordering_processing_decisions.txt (if sections were
%                         reordered, flipped or removed)
%
%   How
%     alignSliceVolume makes the aligned sections from volume_centered by
%     reordering and flipping them and moving each one rigidly in its plane.
%     That rigid motion was not saved. It is estimated again here, per
%     section: the section is first reconstructed approximately on the
%     landmark grid by pulling volume_registered back through the
%     registration (rigid and per-section affine; the B-spline too when
%     elastix_forward is there), and the original section is then registered
%     rigidly to that reconstruction (phase correlation, then intensity
%     based). The reconstruction only serves as the target of a 3-parameter
%     fit, so its blur and the missing B-spline matter little; the returned
%     images are the original ones, all channels, moved rigidly.
%
%   [IMG, INFO] = ... also returns
%     INFO.corr      Nsec x 1 correlation between each recovered section
%                    (registration channel) and its reconstruction
%     INFO.tform     Nsec x 1 rigidtform2d, 20 um section -> landmark grid
%     INFO.page      Nsec x 1 page of volume_centered used
%     INFO.flipped   Nsec x 1 whether it was mirrored first
%     INFO.channels  names of the channels, in the order of IMG
%     INFO.target    the reconstructions, H x W x Nsec single (for checks)
%
%   Name-value options
%     'Sections'  recover only these sections (the others stay 0)
%     'Channels'  channel numbers to return (default: all)
%     'Pages', 'Flipped'  Nsec x 1 page of volume_centered of every section
%                 and whether it is mirrored, when the decisions file was
%                 changed after the registration and no longer says so.
%                 When exactly one section too many is marked as removed,
%                 this is worked out here: each removed page is put back in
%                 turn, and the choice under which ten sections spread over
%                 the brain fit their reconstructions best is taken.
%
%   See also LMSLICEIMAGES, LMSLICECLICKS, ALIGNSLICEVOLUME.

ip = inputParser;
addParameter(ip, 'Sections', [], @isnumeric);
addParameter(ip, 'Channels', [], @isnumeric);
addParameter(ip, 'Pages', [], @isnumeric);
addParameter(ip, 'Flipped', [], @(x) islogical(x) || isnumeric(x));
addParameter(ip, 'Vreg', [], @isnumeric);          % internal: volume_registered, already read
parse(ip, varargin{:});
opt = ip.Results;

tr   = load(fullfile(folder, 'transform_params.mat'));
si   = load(fullfile(folder, 'sliceinfo.mat'));
if isfield(si, 'sliceinfo'), si = si.sliceinfo; end
Nsec = numel(tr.sliceids_in_sample_space);
if isempty(opt.Sections), opt.Sections = 1:Nsec; end
sz   = tr.space_atlas_20um.ImageSize;
s    = si.px_process / si.px_register;

% which page of volume_centered each registered section is
order = (1:si.Nslices)';
flips = false(si.Nslices, 1);
gone  = false(si.Nslices, 1);
of    = fullfile(folder, 'volume_for_ordering_processing_decisions.txt');
if exist(of, 'file')
    T     = readtable(of);
    order = T.NewOrderOriginalIndex;
    flips = T.FlipState == 1;
    gone  = T.FlipState == -1;
end
page  = order(~gone(order));
flipped = flips(page);
if ~isempty(opt.Pages), page = opt.Pages(:); flipped = flips(page); end
if ~isempty(opt.Flipped), flipped = logical(opt.Flipped(:)); end

cf = dir(fullfile(folder, 'volume_centered', 'chan*.tif*'));
[~, io] = sort({cf.name}); cf = cf(io);
if isempty(opt.Channels), opt.Channels = 1:numel(cf); end
rf = dir(fullfile(folder, 'volume_registered', 'chan01_*.tif*'));
assert(~isempty(cf) && ~isempty(rf), 'lmSliceRecoverImages:noFile', ...
    '%s needs volume_centered and volume_registered.', folder);
vreg = opt.Vreg;
if isempty(vreg)
    vreg = single(readDownStack(fullfile(rf(1).folder, rf(1).name))); % [AP DV ML], 10 um
end
if numel(page) ~= Nsec
    % sections were removed in the decisions file after the registration:
    % find which of them the registration still had
    nback = Nsec - numel(page);
    rem   = find(gone)';
    assert(nback == 1 && ~isempty(rem), 'lmSliceRecoverImages:sections', ...
        '%s: %d sections after ordering, %d in the registration.', folder, numel(page), Nsec);
    probe = unique(round(linspace(1, Nsec, 10)));
    best  = -Inf;
    for r = rem
        g2 = gone; g2(r) = false;
        pg = order(~g2(order));
        for fl = [false true]
            fp = flips(pg); fp(pg == r) = fl;
            [~, pinfo] = lmSliceRecoverImages(folder, 'Sections', probe, 'Channels', 1, ...
                'Pages', pg, 'Flipped', fp, 'Vreg', vreg);
            score = mean(pinfo.corr(probe), 'omitnan');
            fprintf('    with removed page %d back (mirrored %d): mean correlation %.3f\n', r, fl, score);
            if score > best
                best = score; page = pg; flipped = fp;
            end
        end
    end
end

usebspline = exist(fullfile(folder, 'elastix_forward'), 'dir') == 7;
img    = zeros([sz Nsec numel(opt.Channels)], 'uint16');
target = zeros([sz Nsec], 'single');
tforms(Nsec, 1) = rigidtform2d;
cc     = nan(Nsec, 1);
[yy, xx] = ndgrid(1:sz(1), 1:sz(2));
u      = ([xx(:), yy(:)] - 0.5) / s + 0.5;                 % px_process pixel of every 20 um pixel
Rfix   = imref2d(sz);
[optimizer, metric] = imregconfig('monomodal');
optimizer.MaximumIterations = 200;

for ci = 1:numel(opt.Channels)
    c    = opt.Channels(ci);
    info = imfinfo(fullfile(cf(c).folder, cf(c).name));
    for k = opt.Sections(:)'
        src = imread(fullfile(cf(c).folder, cf(c).name), page(k), 'Info', info);
        if flipped(k), src = flip(src, 2); end
        src = imresize(single(src), s);
        if ci == 1
            % the reconstruction of this section on the landmark grid
            if usebspline
                a = slicePointsToAtlas([u, k * ones(size(u, 1), 1)], tr, folder);
            else
                a = sectionToAtlasAffine(u, k, tr, si);
            end
            t = reshape(interpn(vreg, a(:, 2) - (tr.atlasaplims(1) - 1), a(:, 1), a(:, 3), 'linear', 0), sz);
            target(:, :, k) = t;
            tforms(k) = fitRigid(src, t, Rfix, optimizer, metric);
            w  = imwarp(src, tforms(k), 'OutputView', Rfix);
            m  = t > 0;
            if nnz(m) > 100
                r = corrcoef(double(w(m)), double(t(m)));
                cc(k) = r(1, 2);
            end
        else
            w  = imwarp(src, tforms(k), 'OutputView', Rfix);
        end
        img(:, :, k, ci) = uint16(w);
    end
end
info = struct('corr', cc, 'tform', tforms, 'page', page, 'flipped', flipped, ...
    'channels', {regexprep({cf(opt.Channels).name}, '^chan\d+_|\.tiff?$', '')}, 'target', target, ...
    'source', 'centered', 'file', fullfile(folder, 'volume_centered'));
end

%==========================================================================
function tf = fitRigid(mov, fix, Rfix, optimizer, metric)
% rigid motion taking the section MOV onto its reconstruction FIX: brought
% centre of mass on centre of mass, then the best of several starting
% angles refined on the intensities (both images blurred for the search)
g  = @(x) imgaussfilt(x / max(prctile(x(x > 0), 99), eps), 2);
if ~any(fix(:) > 0) || ~any(mov(:) > 0)
    tf = rigidtform2d;
    return
end
fm = g(fix); mm = g(mov);
cm = centroid(mm); cf = centroid(fm);
best = -Inf; tf = rigidtform2d;
Rmov = imref2d(size(mov));
for ang = [0 -8 8 -16 16 180]
    % rotate about the section's centre of mass, then move it onto the target's
    R0 = [cosd(ang) -sind(ang); sind(ang) cosd(ang)];
    t0 = rigidtform2d(R0, (cf' - R0 * cm')');
    try
        t1 = imregtform(mm, Rmov, fm, Rfix, 'rigid', optimizer, metric, ...
            'InitialTransformation', t0, 'PyramidLevels', 3);
    catch
        t1 = t0;
    end
    w  = imwarp(mm, Rmov, t1, 'OutputView', Rfix);
    r  = corrcoef(double(w(:)), double(fm(:)));
    if r(1, 2) > best
        best = r(1, 2); tf = t1;
    end
end
end

function c = centroid(x)
[yy, xx] = ndgrid(1:size(x, 1), 1:size(x, 2));
w = double(x) / sum(double(x(:)));
c = [sum(xx(:) .* w(:)), sum(yy(:) .* w(:))];
end

%--------------------------------------------------------------------------
function atlas = sectionToAtlasAffine(u, k, tr, si)
% SLICEPOINTSTOATLAS without the B-spline: [col row] pixels of the aligned
% px_process section k -> 10 um atlas voxels [DV AP ML]
Ra0 = tr.space3d_atlas_20um;
Ra  = imref3d(Ra0.ImageSize * 2, Ra0.XWorldLimits, Ra0.YWorldLimits, Ra0.ZWorldLimits);
Rs0 = tr.space3d_sample_20um;
Rs  = imref3d([ceil(Rs0.ImageExtentInWorldY), Ra.ImageSize(2:3)], ...
    Rs0.XWorldLimits, Rs0.YWorldLimits, Rs0.ZWorldLimits);
sc  = si.px_register / si.px_atlas;
b   = (u - 1) * si.px_process / si.px_atlas + 1;           % [col row] on the 10 um plane
w   = tr.tformaffine_tform_atlas_to_image(k).transformPointsInverse(b / sc);
pml = w(:, 1) * sc;  cdv = w(:, 2) * sc;
sid = tr.sliceids_in_sample_space(k);
[xs, ys, zs] = intrinsicToWorld(Rs, cdv, sid * ones(size(cdv)), pml);
aw  = tr.tformrigid_allen_to_samp_20um.transformPointsInverse([xs ys zs]);
[dv, apr, ml] = worldToIntrinsic(Ra, aw(:, 1), aw(:, 2), aw(:, 3));
atlas = [dv, apr + tr.atlasaplims(1) - 1, ml];
end
