function atlas = lmCoronalAtlasCloud(model, varargin)
%LMCORONALATLASCLOUD Landmark points of the coronal planes of the Allen template.
%
%   ATLAS = LMCORONALATLASCLOUD(MODEL) runs the landmark network on coronal
%   planes of the 20 um Allen template, each plane on its own as a 2D image,
%   exactly as LMDETECTLANDMARKS treats a physical section. The result is
%   the atlas side for matching sections to the atlas (LMSLICECUTTING): a
%   section shows only what a 2D image shows, so its points are compared
%   with points found the same way, not with the 3D cloud of the template.
%
%   ATLAS is a struct:
%     pts     M x 4 [x y ap score]: x = mediolateral column and y =
%             dorsoventral row of the coronal plane (1-based pixels, 20 um),
%             ap = index of the plane along the anteroposterior axis of the
%             20 um template imresize3(average_template_10, 0.5). In the
%             convention of LMSLICECLICKS the point is [y ap x].
%     planes  the plane indices that were used (every 'Step'-th)
%     step    their spacing, in planes
%     size    size of the 20 um template [AP DV ML]
%     threshold, mindist   detection settings used
%
%   MODEL is the struct saved by LMTRAINNETWORK or the path of its file.
%
%   Name-value options
%     'Step'       use every Step-th plane (default 2, i.e. 40 um)
%     'Threshold'  lowest score kept (default MODEL.detect.Threshold)
%     'MaxPoints'  most points per plane, best first (default 1000)
%     'CacheFile'  .mat file to read the result from if it exists and was
%                  made with the same settings, and to write it to otherwise
%                  (default '': no cache)
%     'Verbose'    print progress (default true)
%
%   Takes a few minutes with a GPU.
%
%   See also LMSLICECUTTING, LMDETECTLANDMARKS.

if ischar(model) || isstring(model)
    L     = load(model, 'model');
    model = L.model;
end
ip = inputParser;
addParameter(ip, 'Step', 2, @(x) isscalar(x) && x >= 1 && x == round(x));
addParameter(ip, 'Threshold', model.detect.Threshold, @(x) isscalar(x) && x >= 0);
addParameter(ip, 'MaxPoints', 1000, @(x) isscalar(x) && x > 0);
addParameter(ip, 'CacheFile', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'Verbose', true, @(x) islogical(x) || isscalar(x));
parse(ip, varargin{:});
opt = ip.Results;

cachefile = char(opt.CacheFile);
if ~isempty(cachefile) && exist(cachefile, 'file')
    L = load(cachefile, 'atlas');
    a = L.atlas;
    if a.step == opt.Step && a.threshold == opt.Threshold && a.maxpoints == opt.MaxPoints
        atlas = a;
        return
    end
end

apath = fileparts(which('average_template_10.nii.gz'));
assert(~isempty(apath), 'lmCoronalAtlasCloud:noAtlas', ...
    'average_template_10.nii.gz is not on the MATLAB path.');
tv = imresize3(niftiread(fullfile(apath, 'average_template_10.nii.gz')), 0.5);
x  = lmNormalizeVolume(tv);                 % one intensity scale for the whole template
clear tv
planes = 1:opt.Step:size(x, 1);
P  = cell(numel(planes), 1);
t0 = tic;
for i = 1:numel(planes)
    img = squeeze(x(planes(i), :, :));      % rows dorsoventral, columns mediolateral
    if nnz(img > 0.3) < 200
        continue
    end
    edge = lmEdgeMap(img);
    H    = lmPredictHeatmap(model.net, lmNetInput(img));
    p    = lmExtractPoints(H, edge, 'Threshold', opt.Threshold, 'MinE', model.detect.MinE, ...
        'MinDist', model.detect.MinDist, 'MaxPoints', opt.MaxPoints);
    P{i} = [p.x, p.y, planes(i) * ones(height(p), 1), p.score];
    if opt.Verbose && mod(i, 50) == 0
        fprintf('lmCoronalAtlasCloud: plane %d of %d, %.0f s\n', i, numel(planes), toc(t0));
    end
end
atlas = struct('pts', cat(1, P{:}), 'planes', planes, 'step', opt.Step, 'size', size(x), ...
    'threshold', opt.Threshold, 'mindist', model.detect.MinDist, 'maxpoints', opt.MaxPoints);
if ~isempty(cachefile)
    save(cachefile, 'atlas');
end
end
