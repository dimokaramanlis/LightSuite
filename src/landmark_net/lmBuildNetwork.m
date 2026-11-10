function net = lmBuildNetwork(varargin)
%LMBUILDNETWORK Residual U-Net that turns a volume or an image into a landmark heatmap.
%
%   NET = LMBUILDNETWORK() returns an initialized 3D dlnetwork. Its input is
%   a single-channel volume ('SSSCB', any size divisible by 2^Depth) on the
%   scale of LMNETINPUT, its output one channel of the same size holding
%   logits: sigmoid(output) is the probability that a user would place a
%   landmark at that voxel.
%
%   NET = LMBUILDNETWORK('Dims', 2) returns the same architecture with 2D
%   layers, for images ('SSCB').
%
%   The network is a residual U-Net. It has a global and a local path: the
%   encoder halves the resolution 'Depth' times, so its coarsest features see
%   a neighbourhood 2^Depth times wider than the finest and tell where in the
%   anatomy a voxel is, while the skip connections carry the fine features
%   across to the decoder, which tell what the voxel looks like. Every level
%   is a residual block: two 3x3(x3) convolutions, each followed by group
%   normalization, added to a 1x1(x1) projection of the block's input. Levels
%   are joined by 2x max pooling on the way down and 2x transposed
%   convolutions on the way up. Group normalization is used instead of batch
%   normalization because 3D patches only fit a few to a batch. The network is
%   fully convolutional, so it is trained on patches and applied to tiles of
%   any size divisible by 2^Depth.
%
%   Name-value options
%     'Dims'         2 or 3 (default 3)
%     'BaseFilters'  filters at the first level, doubled at each level below
%                    (default 24; must be a multiple of 8).
%     'Depth'        number of pooling steps (default 4).
%     'PriorProb'    probability the untrained network outputs everywhere
%                    (default 0.01). Landmarks are rare, so starting near
%                    zero keeps the first iterations from being dominated by
%                    the background.
%
%   See also LMTRAINNETWORK, LMPREDICTHEATMAP.

ip = inputParser;
addParameter(ip, 'Dims', 3, @(x) isscalar(x) && ismember(x, [2 3]));
addParameter(ip, 'BaseFilters', 24, @(x) isscalar(x) && mod(x, 8) == 0);
addParameter(ip, 'Depth', 4, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'PriorProb', 0.01, @(x) isscalar(x) && x > 0 && x < 1);
parse(ip, varargin{:});
opt = ip.Results;
nd  = opt.Dims;

% the size given here is nominal: a dlnetwork accepts any spatial size
if nd == 3
    lg = layerGraph(image3dInputLayer([32 32 32 1], 'Normalization', 'none', 'Name', 'in'));
else
    lg = layerGraph(imageInputLayer([32 32 1], 'Normalization', 'none', 'Name', 'in'));
end
prev = 'in';
nf   = opt.BaseFilters;

% encoder
for d = 1:opt.Depth
    [lg, prev] = addBlock(lg, prev, sprintf('enc%d', d), nf, nd);
    pl = sprintf('pool%d', d);
    if nd == 3
        lg = addLayers(lg, maxPooling3dLayer(2, 'Stride', 2, 'Name', pl));
    else
        lg = addLayers(lg, maxPooling2dLayer(2, 'Stride', 2, 'Name', pl));
    end
    lg   = connectLayers(lg, prev, pl);
    prev = pl;
    nf   = nf * 2;
end
[lg, prev] = addBlock(lg, prev, 'bottom', nf, nd);

% decoder
for d = opt.Depth:-1:1
    nf = nf / 2;
    up = sprintf('up%d', d);
    ct = sprintf('cat%d', d);
    if nd == 3
        lg = addLayers(lg, transposedConv3dLayer(2, nf, 'Stride', 2, 'Name', up, 'WeightsInitializer', 'he'));
    else
        lg = addLayers(lg, transposedConv2dLayer(2, nf, 'Stride', 2, 'Name', up, 'WeightsInitializer', 'he'));
    end
    lg = connectLayers(lg, prev, up);
    lg = addLayers(lg, concatenationLayer(nd + 1, 2, 'Name', ct));    % along channels
    lg = connectLayers(lg, up, [ct '/in1']);
    lg = connectLayers(lg, sprintf('enc%d_relu2', d), [ct '/in2']);
    [lg, prev] = addBlock(lg, ct, sprintf('dec%d', d), nf, nd);
end

b0   = log(opt.PriorProb / (1 - opt.PriorProb));
args = {'Name', 'logit', 'BiasInitializer', @(sz) b0 * ones(sz, 'single')};
if nd == 3
    lg = addLayers(lg, convolution3dLayer(1, 1, args{:}));
else
    lg = addLayers(lg, convolution2dLayer(1, 1, args{:}));
end
lg = connectLayers(lg, prev, 'logit');

net = dlnetwork(lg);
end

%--------------------------------------------------------------------------
function [lg, last] = addBlock(lg, prev, name, nf, nd)
% residual block: two 3x3(x3) convolutions with group normalization, added to
% a 1x1(x1) projection of the block's input, then a ReLU
if nd == 3
    conv = @(n, k) convolution3dLayer(k, nf, 'Padding', 'same', 'Name', n, 'WeightsInitializer', 'he');
else
    conv = @(n, k) convolution2dLayer(k, nf, 'Padding', 'same', 'Name', n, 'WeightsInitializer', 'he');
end
layers = [
    conv([name '_conv1'], 3)
    groupNormalizationLayer(nf / 8, 'Name', [name '_gn1'])
    reluLayer('Name', [name '_relu1'])
    conv([name '_conv2'], 3)
    groupNormalizationLayer(nf / 8, 'Name', [name '_gn2'])
    additionLayer(2, 'Name', [name '_add'])
    reluLayer('Name', [name '_relu2'])];
lg   = addLayers(lg, layers);
lg   = connectLayers(lg, prev, [name '_conv1']);
lg   = addLayers(lg, conv([name '_proj'], 1));
lg   = connectLayers(lg, prev, [name '_proj']);
lg   = connectLayers(lg, [name '_proj'], [name '_add/in2']);
last = [name '_relu2'];
end
