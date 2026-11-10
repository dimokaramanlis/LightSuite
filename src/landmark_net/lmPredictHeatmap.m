function [H, Hplanes] = lmPredictHeatmap(net, xin, varargin)
%LMPREDICTHEATMAP Apply the landmark network to an image or, slice by slice, to a volume.
%
%   H = LMPREDICTHEATMAP(NET, IMG) returns, for the 2D image IMG, a single
%   array of the same size that says for every pixel how likely a user is to
%   place a landmark there. IMG is on the scale of LMNETINPUT (single, or
%   uint16 from LMNETINPUT(..., 'quantize')).
%
%   H = LMPREDICTHEATMAP(NET, VOL) does the same for a 3D volume. The network
%   is two-dimensional, because landmarks are placed on slices; the volume is
%   therefore cut into slices three times, once along each of its dimensions,
%   every slice is predicted on its own, and the three stacks are put back
%   together. Each voxel then has three predictions, one from each of the
%   three planes through it, and H combines them (see 'Fusion').
%
%   The network expects atlas orientation (see LMORIENT): for a brain,
%   dimension 1 anteroposterior, 2 dorsoventral, 3 mediolateral. An image is
%   expected the way a slice of such a volume is laid out: a coronal section
%   with rows dorsoventral and columns mediolateral, a horizontal section
%   with rows anteroposterior and columns mediolateral, a sagittal section
%   with rows anteroposterior and columns dorsoventral.
%
%   [H, HPLANES] = LMPREDICTHEATMAP(NET, VOL) also returns the three stacks
%   before they are combined, as a 1 x 3 cell: HPLANES{k} was predicted on
%   the slices perpendicular to dimension k.
%
%   Name-value options
%     'Fusion'     how the three predictions of a voxel are combined:
%                  'mean' (default) their average. The three are estimates of
%                  the same thing - is this a landmark site - from three
%                  views, so averaging them is the estimate with the least
%                  noise; a voxel scores high when it looks like a landmark
%                  in most views.
%                  'max' the largest, i.e. a landmark in any one view counts.
%                  'geomean' the geometric mean, i.e. all views must agree.
%     'Planes'     which dimensions to slice along (default [1 2 3])
%     'BatchSize'  slices predicted at a time (default 8)
%     'Verbose'    print progress (default false)
%
%   See also LMDETECTLANDMARKS, LMBUILDNETWORK, LMORIENT.

ip = inputParser;
addParameter(ip, 'Fusion', 'mean', @(x) any(strcmp(x, {'mean', 'max', 'geomean'})));
addParameter(ip, 'Planes', [1 2 3], @(x) all(ismember(x, 1:3)));
addParameter(ip, 'BatchSize', 8, @(x) isscalar(x) && x >= 1);
addParameter(ip, 'Verbose', false, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;

if ismatrix(xin)
    H = predictStack(net, reshape(toSingle(xin), size(xin, 1), size(xin, 2), 1), opt.BatchSize);
    Hplanes = {};
    return
end
assert(ndims(xin) == 3, 'lmPredictHeatmap:dims', 'Input must be a 2D image or a 3D volume.');

sz      = size(xin);
planes  = unique(opt.Planes(:))';
Hplanes = cell(1, 3);
order   = {[2 3 1], [1 3 2], [1 2 3]};          % slices perpendicular to dim k, stacked along dim 3
for k = planes
    if opt.Verbose
        fprintf('  slices along dimension %d (%d)... ', k, sz(k)); tic;
    end
    stack      = permute(xin, order{k});        % squeeze(vol(i,:,:)), squeeze(vol(:,i,:)), vol(:,:,i)
    Hk         = predictStack(net, stack, opt.BatchSize);
    Hplanes{k} = ipermute(Hk, order{k});
    if opt.Verbose, fprintf('%.0f s\n', toc); end
end

switch opt.Fusion
    case 'mean'
        H = zeros(sz, 'single');
        for k = planes, H = H + Hplanes{k}; end
        H = H / numel(planes);
    case 'max'
        H = zeros(sz, 'single');
        for k = planes, H = max(H, Hplanes{k}); end
    case 'geomean'
        H = zeros(sz, 'single');
        for k = planes, H = H + log(max(Hplanes{k}, 1e-6)); end
        H = exp(H / numel(planes));
end
if nargout < 2
    Hplanes = {};
end
end

%==========================================================================
function H = predictStack(net, stack, batchsize)
% stack: rows x cols x n slices, each predicted as an image of its own
[nr, nc, n] = size(stack);
pr = mod(-nr, 32);                              % the network needs sides divisible by 32
pc = mod(-nc, 32);
H  = zeros(nr, nc, n, 'single');
tissue = 0.3;                                   % LMNETINPUT units; slices without tissue stay 0
isq    = isa(stack, 'uint16');
if isq
    tissue = lmNetInput(tissue^2, 'quantize');
end
has = squeeze(max(stack, [], [1 2])) >= tissue;
idx = find(has)';
for b = 1:batchsize:numel(idx)
    ii = idx(b:min(b + batchsize - 1, numel(idx)));
    x  = toSingle(stack(:, :, ii));
    x  = padarray(x, [pr pc 0], 0, 'post');
    X  = dlarray(gpuArray(reshape(x, nr + pr, nc + pc, 1, numel(ii))), 'SSCB');
    Y  = gather(extractdata(sigmoid(predict(net, X))));
    H(:, :, ii) = reshape(Y(1:nr, 1:nc, 1, :), nr, nc, numel(ii));
end
end

%--------------------------------------------------------------------------
function x = toSingle(x)
if isa(x, 'uint16')
    x = lmNetInput(x, 'dequantize');
else
    x = single(x);
end
end
