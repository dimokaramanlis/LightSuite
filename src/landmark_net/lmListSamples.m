function samples = lmListSamples(dataroot, varargin)
%LMLISTSAMPLES Registered samples with user landmarks under a data folder.
%
%   SAMPLES = LMLISTSAMPLES(DATAROOT) looks through the LightSuite dataset
%   layout (DATAROOT/brains_*/<mouse>, DATAROOT/spinal_cords/<cord>) and
%   returns a struct array with one element per sample that has a 20 um
%   registration volume, a transform_params.mat and a landmark file:
%
%     name     unique name, '<mouse>' or '<cord>'
%     kind     'brain' or 'cord'
%     folder   registration folder
%     volfile  the 20 um registration volume
%     work     folder that may hold elastix_temp/fixed.txt ('' if none)
%
%   A mouse that appears in more than one brains_* folder is listed once,
%   with the volume its landmarks were placed on: the first folder in
%   alphabetical order that has a 'sample_register_20um.tif', otherwise the
%   first folder.
%
%   Name-value options
%     'WorkRoot'  folder with one subfolder per mouse, <WorkRoot>/<mouse>/Anatomy,
%                 searched for the elastix point file that LMBRAINCLICKS falls
%                 back on (default '').
%
%   See also LMBUILDDATASET, LMBRAINCLICKS, LMCORDCLICKS.

ip = inputParser;
addParameter(ip, 'WorkRoot', '', @(x) ischar(x) || isstring(x));
parse(ip, varargin{:});
workroot = char(ip.Results.WorkRoot);

samples = struct('name', {}, 'kind', {}, 'folder', {}, 'volfile', {}, 'work', {});
%--------------------------------------------------------------------------
sets = dir(fullfile(dataroot, 'brains_*'));
sets = sets([sets.isdir]);
for is = 1:numel(sets)
    dd = dir(fullfile(sets(is).folder, sets(is).name));
    dd = dd([dd.isdir] & ~startsWith({dd.name}, '.'));
    for ii = 1:numel(dd)
        folder = fullfile(dd(ii).folder, dd(ii).name);
        if ~exist(fullfile(folder, 'atlas2histology_tform.mat'), 'file') || ...
                ~exist(fullfile(folder, 'transform_params.mat'), 'file')
            continue
        end
        vf = dir(fullfile(folder, '*register_20um.tif'));
        if isempty(vf)
            continue
        end
        ismain = strcmp(vf(1).name, 'sample_register_20um.tif');
        iold   = find(strcmp({samples.name}, dd(ii).name), 1);
        if ~isempty(iold)
            % same mouse again: keep the folder with the registration channel
            oldmain = endsWith(samples(iold).volfile, 'sample_register_20um.tif');
            if oldmain || ~ismain
                continue
            end
            samples(iold) = [];
        end
        work = '';
        if ~isempty(workroot)
            cand = fullfile(workroot, dd(ii).name, 'Anatomy');
            if exist(cand, 'dir')
                work = cand;
            end
        end
        samples(end+1) = struct('name', dd(ii).name, 'kind', 'brain', 'folder', folder, ...
            'volfile', fullfile(folder, vf(1).name), 'work', work); %#ok<AGROW>
    end
end
%--------------------------------------------------------------------------
dd = dir(fullfile(dataroot, 'spinal_cords'));
dd = dd([dd.isdir] & ~startsWith({dd.name}, '.'));
for ii = 1:numel(dd)
    folder = fullfile(dd(ii).folder, dd(ii).name);
    if ~exist(fullfile(folder, 'corresponding_points.mat'), 'file') || ...
            ~exist(fullfile(folder, 'transform_params.mat'), 'file')
        continue
    end
    samples(end+1) = struct('name', dd(ii).name, 'kind', 'cord', 'folder', folder, ...
        'volfile', '', 'work', ''); %#ok<AGROW>
end
%--------------------------------------------------------------------------
[~, isort] = sort(lower({samples.name}));
samples    = samples(isort);
end
