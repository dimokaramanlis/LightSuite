function [samplepts, atlaspts, info] = lmBrainClicks(folder, varargin)
%LMBRAINCLICKS User landmarks of a registered brain, in volume voxel coordinates.
%
%   [SAMPLEPTS, ATLASPTS] = LMBRAINCLICKS(FOLDER) reads the landmark pairs a
%   user placed in the control point GUI (atlas2histology_tform.mat in the
%   registration folder FOLDER) and returns them as N x 3 arrays of 1-based
%   voxel coordinates, [x y z] = [col row plane]:
%
%     SAMPLEPTS  in the 20 um registration volume as it is stored on disk
%                (sample_register_20um.tif, native orientation).
%     ATLASPTS   in the 20 um Allen template, imresize3(average_template_10, 0.5),
%                which is the volume the GUI shows.
%
%   Row k of both arrays is the same landmark.
%
%   The atlas side is stored directly. The sample side is not: the GUI shows
%   the sample after a similarity pre-alignment S (regopts.original_trans), so
%   the stored clicks h are S(s). S is taken from, in this order:
%
%     1. 'ori_trans' in the landmark file (saved by the GUI since April 2026).
%     2. An exact reconstruction from transform_params.mat. The registration
%        affine A (atlas -> sample) was a least-squares fit of the atlas clicks
%        a onto S^-1(h), and a least-squares affine fit commutes with an affine
%        change of the target, so S = fit(a -> h) o A^-1. Two fitting rules were
%        in use (all landmarks, or the half farthest from their main axis); the
%        right one is recognised because only it returns a similarity.
%     3. The point file elastix received at registration,
%        <WorkFolder>/elastix_temp/fixed.txt, when 'WorkFolder' is given. This
%        is needed for registrations whose affine also used automatic points.
%
%   INFO reports which source was used ('method') and, when the elastix point
%   file is available, the largest disagreement with it in voxels ('checkerr').
%
%   Name-value options
%     'WorkFolder'  folder holding elastix_temp/fixed.txt (default '').
%     'SimTol'      relative spread of the singular values still accepted as
%                   a similarity (default 1e-6).
%
%   See also LMCORDCLICKS, BRAINPOINTTRANSFORM, MATCHCONTROLPOINTS.

ip = inputParser;
addParameter(ip, 'WorkFolder', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'SimTol', 1e-6, @(x) isscalar(x) && x > 0);
parse(ip, varargin{:});
opt = ip.Results;

cp = load(fullfile(folder, 'atlas2histology_tform.mat'));
tr = load(fullfile(folder, 'transform_params.mat'));

np1   = cellfun(@(x) size(x, 1), cp.atlas_control_points);
np2   = cellfun(@(x) size(x, 1), cp.histology_control_points);
ikeep = np1 == np2 & np1 > 0;
a     = cat(1, cp.atlas_control_points{ikeep});
h     = cat(1, cp.histology_control_points{ikeep});
a     = a(:, [2 1 3]);                      % [dim1 dim2 dim3] -> [x y z]
h     = h(:, [2 1 3]);
N     = size(a, 1);

downfac = tr.atlasres / 20;                 % atlas voxel / registration voxel
a10     = a / downfac;                      % the convention of multiobjRegistration
P       = tr.tform_affine_samp20um_to_atlas_10um_px;   % sample -> atlas

info = struct('npairs', N, 'method', '', 'checkerr', NaN, 'simspread', NaN);
%--------------------------------------------------------------------------
% the points elastix was given, if the working folder still has them
truth = [];
if ~isempty(opt.WorkFolder)
    fx = fullfile(char(opt.WorkFolder), 'elastix_temp', 'fixed.txt');
    if exist(fx, 'file')
        t = readElastixPoints(fx);
        if size(t, 1) == N
            truth = t;
        end
    end
end
%--------------------------------------------------------------------------
q = [];
if isfield(cp, 'ori_trans')
    q           = cp.ori_trans.transformPointsInverse(h);
    info.method = 'ori_trans';
    info.simspread = simSpread(cp.ori_trans.A);
else
    cands = {fitAffineTrans3D(a10, h).A * P.A, 'reconstructed (all landmarks)'};
    isub  = farFromAxis(h);
    cands(2, :) = {fitAffineTrans3D(a10(isub, :), h(isub, :)).A * P.A, ...
        'reconstructed (half farthest from axis)'};
    spread      = cellfun(@simSpread, cands(:, 1));
    [smin, ib]  = min(spread);
    if smin < opt.SimTol
        S           = cands{ib, 1};
        q           = [h, ones(N, 1)] / S';
        q           = q(:, 1:3);
        info.method = cands{ib, 2};
        info.simspread = smin;
    end
end
if isempty(q)
    if isempty(truth)
        error('lmBrainClicks:noPrealignment', ...
            ['The GUI pre-alignment of %s is not stored and cannot be ' ...
             'reconstructed from transform_params.mat. Pass ''WorkFolder'' with ' ...
             'the registration folder that still holds elastix_temp/fixed.txt.'], folder);
    end
    q           = truth;
    info.method = 'elastix fixed.txt';
end
if ~isempty(truth)
    info.checkerr = max(sqrt(sum((q - truth).^2, 2)));
end
%--------------------------------------------------------------------------
% q is in the permuted registration volume; the stored tif is unpermuted
tr1            = tr;
tr1.ori_pxsize = 2 * tr.atlasres * [1 1 1];      % scale 1: stay on the 20 um grid
samplepts      = brainPointTransform(q, tr1, 'reg2raw');
atlaspts       = a;
end

%==========================================================================
function p = readElastixPoints(fn)
% elastix point file -> 1-based voxels (written as (p - 1) * 0.02 mm)
fid = fopen(fn);
cl  = onCleanup(@() fclose(fid));
fgetl(fid);
n = str2double(fgetl(fid));
p = fscanf(fid, '%f', [3 n])';
p = p / 0.02 + 1;
end

%--------------------------------------------------------------------------
function s = simSpread(A)
% 0 for a similarity: relative spread of the singular values of the linear part
sv = svd(A(1:3, 1:3));
s  = (max(sv) - min(sv)) / mean(sv);
end

%--------------------------------------------------------------------------
function ikeep = farFromAxis(pts)
% the rule of selectPtsForAffine as it was in 2025: half of the points, the
% ones farthest from the main axis of the cloud. Distances are unchanged by a
% rigid motion of the cloud, so the GUI-frame clicks select the same subset.
c         = pts - mean(pts, 1);
[~, ~, V] = svd(c, 'econ');
v         = V(:, 1);
perp      = c - (c * v) * v';
[~, isort] = sort(sqrt(sum(perp.^2, 2)), 'descend');
ikeep     = isort(1:floor(size(pts, 1) / 2));
end
