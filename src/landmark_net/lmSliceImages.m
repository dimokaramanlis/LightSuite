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
%   RGB composite, each scaled to 8 bit. The network takes one channel, so
%   IMG is the registration channel (sliceinfo.regchan, DAPI in all samples
%   so far) from sample_register_20um.tif, which alignSliceVolume resamples
%   from the same aligned sections onto the same 20 um grid as the
%   inspection volume, at 16 bit. Its pages correlate with the first channel
%   of the inspection volume at 0.97-1.00 with no shift.
%
%   When the sections were processed again after the registration (fewer or
%   more pages than the registration has sections), the stored stack is no
%   longer the one the landmarks belong to. 'Source', 'registered' then
%   rebuilds every section from volume_registered/ (the sections warped into
%   the atlas by the registration, 10 um) by mapping each 20 um section
%   pixel into the atlas with the registration (SLICEPOINTSTOATLAS) and
%   sampling there, 2 x 2 points per pixel averaged. This inverts the
%   registration's own image warp, so it is exact up to the inversion error
%   of the B-spline (a few um) and the 10 um resolution of that volume;
%   the rebuilt sections are blurrier than the originals, and empty where
%   the section lies outside the atlas volume.
%
%   [IMG, INFO] = ... also returns INFO.source and INFO.file.
%
%   Name-value options
%     'Source'   'register' (default: sample_register_20um.tif, which must
%                have one page per registered section), 'registered'
%                (rebuild from volume_registered), or 'auto' (the first
%                one if its page count matches, else the second)
%     'Channel'  volume_registered channel file pattern for 'registered'
%                (default 'chan01_*.tif*', the registration channel)
%     'Sections' rebuild only these sections ('registered'; the others
%                stay 0)
%
%   See also LMSLICECLICKS, LMSLICEATLASTOSECTION, SLICEPOINTSTOATLAS,
%   GENERATEREGISTEREDSLICEVOLUME.

ip = inputParser;
addParameter(ip, 'Source', 'register', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Channel', 'chan01_*.tif*', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Sections', [], @isnumeric);
parse(ip, varargin{:});
opt = ip.Results;
src = validatestring(opt.Source, {'register', 'registered', 'auto'});

tr   = load(fullfile(folder, 'transform_params.mat'));
Nsec = numel(tr.sliceids_in_sample_space);
if isempty(opt.Sections), opt.Sections = 1:Nsec; end
regf = fullfile(folder, 'sample_register_20um.tif');
if strcmp(src, 'auto')
    src = 'registered';
    if exist(regf, 'file') && numel(imfinfo(regf)) == Nsec
        src = 'register';
    end
end

switch src
    case 'register'
        assert(exist(regf, 'file') == 2, 'lmSliceImages:noFile', '%s not found.', regf);
        img = readDownStack(regf);
        assert(size(img, 3) == Nsec, 'lmSliceImages:pages', ['%s has %d pages but the ' ...
            'registration has %d sections; use ''Source'', ''registered''.'], regf, size(img, 3), Nsec);
        info = struct('source', 'register', 'file', regf);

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
        info = struct('source', 'registered', 'file', vfile);
end
end
