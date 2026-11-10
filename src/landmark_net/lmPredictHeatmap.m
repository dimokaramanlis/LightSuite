function H = lmPredictHeatmap(net, xin, varargin)
%LMPREDICTHEATMAP Apply the landmark network to a whole volume, tile by tile.
%
%   H = LMPREDICTHEATMAP(NET, XIN) returns a single volume the size of XIN
%   with, at every voxel, the probability that a user would place a landmark
%   there. XIN is a volume on the scale of LMNETINPUT (single, or uint16 from
%   LMNETINPUT(..., 'quantize')).
%
%   The volume is processed in overlapping cubic tiles on the GPU. Only the
%   centre of each tile is kept, so every output voxel is predicted with at
%   least 'Margin' voxels of context on all sides and tile borders leave no
%   seams. Outside the volume the tiles are padded with 0, the background
%   level. Tiles without tissue are skipped and return 0.
%
%   Name-value options
%     'TileSize'  edge of a tile, divisible by 8 (default 144)
%     'Margin'    voxels discarded on every side of a tile (default 24)
%     'Flip'      also predict the mirror image of every tile (all three axes
%                 reversed) and average the two, which evens out the small
%                 orientation preferences a network keeps, at twice the
%                 run time (default false)
%     'Verbose'   print progress (default false)
%
%   See also LMDETECTLANDMARKS, LMBUILDNETWORK.

ip = inputParser;
addParameter(ip, 'TileSize', 144, @(x) isscalar(x) && mod(x, 8) == 0);
addParameter(ip, 'Margin', 24, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'Flip', false, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'Verbose', false, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;

isq  = isa(xin, 'uint16');
sz   = size(xin, 1:3);
ts   = opt.TileSize;
mg   = opt.Margin;
core = ts - 2 * mg;
assert(core > 0, 'lmPredictHeatmap:margin', 'Margin must be less than half the tile size.');

H      = zeros(sz, 'single');
starts = arrayfun(@(n) 1:core:n, sz, 'UniformOutput', false);
ntiles = prod(cellfun(@numel, starts));
tissue = 0.3;                                   % LMNETINPUT units, ~0.1 of the tissue level
done   = 0;
for r0 = starts{1}
    for c0 = starts{2}
        for p0 = starts{3}
            done = done + 1;
            % core block [r0, r0+core-1] etc; tile adds the margin around it
            lo  = [r0 c0 p0] - mg;
            hi  = lo + ts - 1;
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
            tile = zeros(ts, ts, ts, 'single');
            o    = slo - lo;
            tile(o(1) + (1:size(blk, 1)), o(2) + (1:size(blk, 2)), o(3) + (1:size(blk, 3))) = blk;

            X = dlarray(gpuArray(tile), 'SSSCB');
            Y = sigmoid(predict(net, X));
            if opt.Flip
                Yf = sigmoid(predict(net, flip(flip(flip(X, 1), 2), 3)));
                Y  = 0.5 * (Y + flip(flip(flip(Yf, 1), 2), 3));
            end
            Y = gather(extractdata(Y));

            % keep the core, as far as it lies inside the volume
            ehi = min([r0 c0 p0] + core - 1, sz);
            n   = ehi - [r0 c0 p0] + 1;
            H(r0:ehi(1), c0:ehi(2), p0:ehi(3)) = ...
                Y(mg + (1:n(1)), mg + (1:n(2)), mg + (1:n(3)));
            if opt.Verbose && mod(done, 25) == 0
                fprintf('  tile %d of %d\n', done, ntiles);
            end
        end
    end
end
end
