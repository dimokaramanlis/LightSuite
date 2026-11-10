function H = lmPredictHeatmap(net, xin, varargin)
%LMPREDICTHEATMAP Apply the landmark network to a whole volume or image, tile by tile.
%
%   H = LMPREDICTHEATMAP(NET, XIN) returns a single array the size of XIN
%   with, at every voxel, the probability that a user would place a landmark
%   there. XIN is a 3D volume or a 2D image on the scale of LMNETINPUT
%   (single, or uint16 from LMNETINPUT(..., 'quantize')).
%
%   A volume is processed in overlapping cubic tiles on the GPU. Only the
%   centre of each tile is kept, so every output voxel is predicted with at
%   least 'Margin' voxels of context on all sides and tile borders leave no
%   seams. Outside the volume the tiles are padded with 0, the background
%   level. Tiles without tissue are skipped and return 0.
%
%   An image goes through the same 3D network: every tile is repeated along
%   the axis the image lacks to a slab 'Depth' voxels thick, and the central
%   plane of the prediction is kept. 'Normal' says which axis that is. The
%   network has to have been trained for this (LMTRAINNETWORK,
%   'ExtrudeFraction'); one that only ever saw volumes has no reason to
%   respond sensibly to a volume that is constant along an axis.
%
%   The network expects atlas orientation: for a brain, dimension 1
%   anteroposterior, 2 dorsoventral, 3 mediolateral (see LMORIENT).
%
%   Name-value options
%     'TileSize'  edge of a tile, divisible by 16 (default 144 for a volume,
%                 256 for an image)
%     'Margin'    voxels discarded on every side of a tile (default 24)
%     'Depth'     images only: thickness of the slab an image is repeated to,
%                 divisible by 16 (default 32)
%     'Normal'    images only: the dimension of the atlas-oriented volume the
%                 image is perpendicular to. 1 (default): a coronal section,
%                 rows dorsoventral, columns mediolateral. 2: a horizontal
%                 section, rows anteroposterior, columns mediolateral. 3: a
%                 sagittal section, rows anteroposterior, columns dorsoventral.
%     'Downsample' factor between the grid of XIN and the grid the network was
%                 trained on (MODEL.downsample of LMTRAINNETWORK; default 1).
%                 XIN is reduced by it, and the heatmap is interpolated back
%                 to the size of XIN. The tile sizes are in network voxels.
%     'Verbose'   print progress (default false)
%
%   See also LMDETECTLANDMARKS, LMBUILDNETWORK.

ip = inputParser;
addParameter(ip, 'TileSize', [], @(x) isempty(x) || (isscalar(x) && mod(x, 16) == 0));
addParameter(ip, 'Margin', 24, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Depth', 32, @(x) isscalar(x) && mod(x, 16) == 0);
addParameter(ip, 'Normal', 1, @(x) isscalar(x) && ismember(x, 1:3));
addParameter(ip, 'Downsample', 1, @(x) isscalar(x) && x >= 1 && x == round(x));
addParameter(ip, 'Verbose', false, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;

is2d = ismatrix(xin);
if opt.Downsample > 1
    % the network works on a coarser grid: reduce, predict, bring the
    % heatmap back. Padding to a multiple of the factor keeps the two grids
    % exactly aligned.
    f = opt.Downsample;
    if isa(xin, 'uint16')
        xin = lmNetInput(xin, 'dequantize');
    else
        xin = single(xin);
    end
    szo  = size(xin);
    xin  = padarray(xin, mod(-szo, f), 0, 'post');
    args = {'TileSize', opt.TileSize, 'Margin', opt.Margin, 'Depth', opt.Depth, ...
        'Normal', opt.Normal, 'Verbose', opt.Verbose};
    if is2d
        H = lmPredictHeatmap(net, imresize(xin, 1 / f), args{:});
        H = imresize(H, f, 'bilinear');
        H = H(1:szo(1), 1:szo(2));
    else
        H = lmPredictHeatmap(net, imresize3(xin, 1 / f), args{:});
        H = imresize3(H, f, 'linear');
        H = H(1:szo(1), 1:szo(2), 1:szo(3));
    end
    H = min(max(H, 0), 1);
    return
end
if isempty(opt.TileSize)
    if is2d, opt.TileSize = 256; else, opt.TileSize = 144; end
end
isq  = isa(xin, 'uint16');
sz   = size(xin, 1:3);                          % [rows cols 1] for an image
ts   = opt.TileSize;
mg   = opt.Margin;
core = ts - 2 * mg;
assert(core > 0, 'lmPredictHeatmap:margin', 'Margin must be less than half the tile size.');
if is2d
    tsz   = [ts ts 1];                          % tile as cut from the input
    cores = [core core 1];
    mgs   = [mg mg 0];
else
    tsz   = [ts ts ts];
    cores = [core core core];
    mgs   = [mg mg mg];
end

slabperm = [1 2 3];                             % image dims and the repeated axis
if is2d
    perms    = {[3 1 2], [1 3 2], [1 2 3]};
    slabperm = perms{opt.Normal};
end
H      = zeros(sz, 'single');
starts = arrayfun(@(n, c) 1:c:n, sz, cores, 'UniformOutput', false);
ntiles = prod(cellfun(@numel, starts));
tissue = 0.3;                                   % LMNETINPUT units, ~0.1 of the tissue level
done   = 0;
for r0 = starts{1}
    for c0 = starts{2}
        for p0 = starts{3}
            done = done + 1;
            % core block [r0, r0+core-1] etc; tile adds the margin around it
            lo  = [r0 c0 p0] - mgs;
            hi  = lo + tsz - 1;
            slo = max(lo, 1);
            shi = min(hi, sz);
            blk = xin(slo(1):shi(1), slo(2):shi(2), slo(3):shi(3));
            if isq
                blk = lmNetInput(blk, 'dequantize');
            else
                blk = single(blk);
            end
            if max(blk, [], 'all') < tissue
                continue
            end
            tile = zeros(tsz, 'single');
            o    = slo - lo;
            tile(o(1) + (1:size(blk, 1)), o(2) + (1:size(blk, 2)), o(3) + (1:size(blk, 3))) = blk;
            if is2d
                tile = repmat(tile, 1, 1, opt.Depth);
                tile = permute(tile, slabperm);     % repeated axis to its place
            end

            X = dlarray(gpuArray(tile), 'SSSCB');
            Y = sigmoid(predict(net, X));
            Y = gather(extractdata(Y));
            if is2d
                Y = ipermute(Y, slabperm);
                Y = Y(:, :, opt.Depth / 2);         % a central plane of the slab
            end

            % keep the core, as far as it lies inside the volume
            ehi = min([r0 c0 p0] + cores - 1, sz);
            n   = ehi - [r0 c0 p0] + 1;
            H(r0:ehi(1), c0:ehi(2), p0:ehi(3)) = ...
                Y(mgs(1) + (1:n(1)), mgs(2) + (1:n(2)), mgs(3) + (1:n(3)));
            if opt.Verbose && mod(done, 25) == 0
                fprintf('  tile %d of %d\n', done, ntiles);
            end
        end
    end
end
end
