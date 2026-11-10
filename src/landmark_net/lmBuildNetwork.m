function [net, pretrained] = lmBuildNetwork(varargin)
%LMBUILDNETWORK ResNet-18 U-Net that turns an image into a landmark heatmap.
%
%   NET = LMBUILDNETWORK() returns a 2D dlnetwork. Its input is a
%   single-channel image ('SSCB', sides divisible by 32) on the scale of
%   LMNETINPUT, its output one channel of the same size holding logits:
%   sigmoid(output) says how likely a user is to place a landmark there.
%
%   The network works on 2D images because that is how landmarks are placed:
%   a user looks at one slice at a time. A volume is handled slice by slice
%   (LMPREDICTHEATMAP).
%
%   Encoder: ResNet-18, with the ImageNet weights when the "Deep Learning
%   Toolbox Model for ResNet-18 Network" support package is installed. Its
%   residual stages halve the resolution five times, so the deepest features
%   see a whole section (the global part: where in the anatomy a pixel is),
%   the shallowest only a few pixels (the local part: what it looks like).
%   Decoder: at each scale the features are upsampled, joined with the
%   encoder features of that scale and passed through two 3x3 convolutions,
%   back up to the resolution of the input.
%
%   ResNet-18 expects a colour image. A 1x1 convolution at the input turns
%   the single channel into three and brings it into the range the pretrained
%   filters were trained for.
%
%   [NET, PRETRAINED] = ... also returns whether the pretrained weights were
%   found. Without them the encoder starts from random weights and a warning
%   says so.
%
%   Name-value options
%     'Pretrained'  use the ImageNet weights if installed (default true)
%     'PriorProb'   probability the new network outputs everywhere (default
%                   0.02)
%
%   See also LMTRAINNETWORK, LMPREDICTHEATMAP.

ip = inputParser;
addParameter(ip, 'Pretrained', true, @(x) islogical(x) || isscalar(x));
addParameter(ip, 'PriorProb', 0.02, @(x) isscalar(x) && x > 0 && x < 1);
parse(ip, varargin{:});
opt = ip.Results;

pretrained = false;
if opt.Pretrained
    try
        enc = imagePretrainedNetwork('resnet18');
        pretrained = true;
    catch
        warning('lmBuildNetwork:noPretrainedWeights', ...
            ['The ResNet-18 support package is not installed; the encoder starts from ' ...
             'random weights. Install "Deep Learning Toolbox Model for ResNet-18 ' ...
             'Network" from the Add-On Explorer to start from ImageNet weights.']);
    end
end
if ~pretrained
    enc = imagePretrainedNetwork('resnet18', Weights='none');
end

% keep the convolutional trunk
lg    = layerGraph(enc);
names = {enc.Layers.Name};
ilast = find(strcmp(names, 'res5b_relu'));
lg    = removeLayers(lg, names(ilast + 1:end));

% single-channel input, mapped onto three channels in the pretrained range
% (tissue is about 1 on the LMNETINPUT scale, the brightest structures 3)
lg  = replaceLayer(lg, 'data', imageInputLayer([224 224 1], 'Normalization', 'none', 'Name', 'data'));
g2c = convolution2dLayer(1, 3, 'Name', 'gray2rgb', ...
    'Weights', ones(1, 1, 1, 3, 'single') / 0.6, 'Bias', -ones(1, 1, 3, 'single') / 0.6);
lg  = addLayers(lg, g2c);
lg  = disconnectLayers(lg, 'data', 'conv1');
lg  = connectLayers(lg, 'data', 'gray2rgb');
lg  = connectLayers(lg, 'gray2rgb', 'conv1');

% decoder
taps = {'res4b_relu', 'res3b_relu', 'res2b_relu', 'conv1_relu'};   % 1/16, 1/8, 1/4, 1/2
nfs  = [256 128 64 64];
prev = 'res5b_relu';
for d = 1:4
    nm = sprintf('dec%d', d);
    lg = addLayers(lg, transposedConv2dLayer(2, nfs(d), 'Stride', 2, 'Name', [nm '_up'], 'WeightsInitializer', 'he'));
    lg = connectLayers(lg, prev, [nm '_up']);
    lg = addLayers(lg, depthConcatenationLayer(2, 'Name', [nm '_cat']));
    lg = connectLayers(lg, [nm '_up'], [nm '_cat/in1']);
    lg = connectLayers(lg, taps{d}, [nm '_cat/in2']);
    lg = addLayers(lg, convBlock(nm, nfs(d)));
    lg = connectLayers(lg, [nm '_cat'], [nm '_conv1']);
    prev = [nm '_relu2'];
end
b0 = log(opt.PriorProb / (1 - opt.PriorProb));
lg = addLayers(lg, [
    transposedConv2dLayer(2, 32, 'Stride', 2, 'Name', 'dec5_up', 'WeightsInitializer', 'he')
    convBlock('dec5', 32)
    convolution2dLayer(1, 1, 'Name', 'logit', 'BiasInitializer', @(sz) b0 * ones(sz, 'single'))]);
lg = connectLayers(lg, prev, 'dec5_up');

net = dlnetwork(lg);
end

%--------------------------------------------------------------------------
function layers = convBlock(name, nf)
layers = [
    convolution2dLayer(3, nf, 'Padding', 'same', 'Name', [name '_conv1'], 'WeightsInitializer', 'he')
    groupNormalizationLayer(nf / 8, 'Name', [name '_gn1'])
    reluLayer('Name', [name '_relu1'])
    convolution2dLayer(3, nf, 'Padding', 'same', 'Name', [name '_conv2'], 'WeightsInitializer', 'he')
    groupNormalizationLayer(nf / 8, 'Name', [name '_gn2'])
    reluLayer('Name', [name '_relu2'])];
end
