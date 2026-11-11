function [img, info] = lmSliceImages(folder, varargin)
%LMSLICEIMAGES The 20 um sections of a sectioned brain, as the landmarks were placed on them.
%
%   IMG = LMSLICEIMAGES(FOLDER) returns the sections of a brain registered
%   with the slice module as an H x W x Nsec uint16 stack, 20 um pixels,
%   section k in IMG(:, :, k). Rows run dorsoventral and columns mediolateral,
%   as in the control point GUI. LMSLICECLICKS gives the landmarks in pixels
%   of this stack.
%
%   The GUI showed volume_for_inspection.tiff: the first three channels as an
%   RGB composite, each scaled to 8 bit. By default IMG is the registration
%   channel (sliceinfo.regchan, DAPI in all samples so far) from
%   sample_register_20um.tif, which alignSliceVolume resamples from the same
%   aligned sections onto the same 20 um grid as the inspection volume, at
%   16 bit. Its pages correlate with the first channel of the inspection
%   volume at 0.97-1.00 with no shift.
%
%   IMG = LMSLICEIMAGES(FOLDER, 'Channels', 'all') returns every channel, as
%   H x W x Nsec x Nchan with the registration channel first. The other
%   channels are read from volume_aligned/ (the aligned sections at the
%   processing resolution) and resized onto the same grid.
%
%   Sources ('Source')
%     'register'    sample_register_20um.tif (and volume_aligned). Needs one
%                   page per registered section.
%     'centered'    for folders without the aligned sections, or whose
%                   sections were processed again after the registration:
%                   the original sections of volume_centered/, put back on
%                   the landmark grid by a rigid fit per section
%                   (LMSLICERECOVERIMAGES). Real images, all channels.
%     'registered'  rebuild every section from volume_registered/ (the
%                   sections warped into the atlas, 10 um) by mapping each
%                   20 um pixel into the atlas with the registration
%                   (SLICEPOINTSTOATLAS), 2 x 2 points per pixel averaged.
%                   Needs the B-spline files; the result is blurred and
%                   shows interpolation patterns, so 'centered' is
%                   preferred. Registration channel only.
%     'auto'        the first of these three that the folder allows
%
%   [IMG, INFO] = ... also returns INFO.source, INFO.file and INFO.channels
%   (names, in the order of IMG).
%
%   Name-value options
%     'Source'   see above (default 'register')
%     'Channels' 'first' (default) or 'all'
%     'Channel'  volume_registered channel file pattern for 'registered'
%                (default 'chan01_*.tif*', the registration channel)
%     'Sections' 'registered' and 'centered': rebuild only these sections
%                (the others stay 0)
%
%   See also LMSLICECLICKS, LMSLICERECOVERIMAGES, LMSLICEATLASTOSECTION,
%   SLICEPOINTSTOATLAS, GENERATEREGISTEREDSLICEVOLUME.

ip = inputParser;
addParameter(ip, 'Source', 'register', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Channels', 'first', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Channel', 'chan01_*.tif*', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Sections', [], @isnumeric);
parse(ip, varargin{:});
opt = ip.Results;
src = validatestring(opt.Source, {'register', 'registered', 'centered', 'auto'});
allchan = strcmp(validatestring(opt.Channels, {'first', 'all'}), 'all');

tr   = load(fullfile(folder, 'transform_params.mat'));
Nsec = numel(tr.sliceids_in_sample_space);
if isempty(opt.Sections), opt.Sections = 1:Nsec; end
regf = fullfile(folder, 'sample_register_20um.tif');
if strcmp(src, 'auto')
    if exist(regf, 'file') && numel(imfinfo(regf)) == Nsec
        src = 'register';
    elseif ~isempty(dir(fullfile(folder, 'volume_centered', 'chan*.tif*'))) && ...
            ~isempty(dir(fullfile(folder, 'volume_registered', 'chan01_*.tif*')))
        src = 'centered';
    else
        src = 'registered';
    end
end

switch src
    case 'register'
        assert(exist(regf, 'file') == 2, 'lmSliceImages:noFile', '%s not found.', regf);
        img = readDownStack(regf);
        assert(size(img, 3) == Nsec, 'lmSliceImages:pages', ['%s has %d pages but the ' ...
            'registration has %d sections; use ''Source'', ''centered''.'], regf, size(img, 3), Nsec);
        info = struct('source', 'register', 'file', regf, 'channels', {{'registration'}});
        cf   = dir(fullfile(folder, 'volume_aligned', 'chan*.tif*'));
        [~, io] = sort({cf.name}); cf = cf(io);
        if ~isempty(cf)
            info.channels = regexprep({cf.name}, '^chan\d+_|\.tiff?$', '');
        end
        if allchan && numel(cf) > 1
            % the other channels: aligned sections, resized like the first
            img = cat(4, img, zeros([size(img) numel(cf) - 1], 'uint16'));
            for c = 2:numel(cf)
                fn = fullfile(cf(c).folder, cf(c).name);
                fi = imfinfo(fn);
                assert(numel(fi) == Nsec, 'lmSliceImages:pages', '%s has %d pages, expected %d.', fn, numel(fi), Nsec);
                for k = 1:Nsec
                    img(:, :, k, c) = uint16(imresize(single(imread(fn, k, 'Info', fi)), size(img, [1 2])));
                end
            end
        else
            info.channels = info.channels(1);
        end

    case 'centered'
        chans = 1;
        if allchan, chans = []; end
        [img, info] = lmSliceRecoverImages(folder, 'Sections', opt.Sections, 'Channels', chans);

    case 'registered'
        f = dir(fullfile(folder, 'volume_registered', opt.Channel));
        assert(~isempty(f), 'lmSliceImages:noFile', 'No %s in %s.', opt.Channel, ...
            fullfile(folder, 'volume_registered'));
        vfile = fullfile(f(1).folder, f(1).name);
        vol   = single(readDownStack(vfile));             % [AP DV ML], 10 um, AP cropped
        si    = load(fullfile(folder, 'sliceinfo.mat'));
        if isfield(si, 'sliceinfo'), si = si.sliceinfo; end
        sz    = tr.space_atlas_20um.ImageSize;            % the 20 um section grid
        pp    = si.px_process;
        % 20 um pixel v -> pixel u of the aligned px_process sections, with
        % imresize's pixel-centre rule v = s (u - 0.5) + 0.5, s = pp / 20
        s     = pp / si.px_register;
        [yy, xx] = ndgrid(1:sz(1), 1:sz(2));
        img   = zeros([sz Nsec], 'uint16');
        for k = opt.Sections(:)'
            acc = zeros(sz, 'single');
            for o = [-0.25 0.25; -0.25 -0.25; 0.25 0.25; 0.25 -0.25]'
                u  = ([xx(:) + o(1), yy(:) + o(2)] - 0.5) / s + 0.5;
                a  = slicePointsToAtlas([u, k * ones(numel(xx), 1)], tr, folder);  % [DV AP ML], 10 um
                v  = interpn(vol, a(:, 2) - (tr.atlasaplims(1) - 1), a(:, 1), a(:, 3), 'linear', 0);
                acc = acc + reshape(v, sz) / 4;
            end
            img(:, :, k) = uint16(acc);
        end
        info = struct('source', 'registered', 'file', vfile, 'channels', {{'registration'}});
end
end
