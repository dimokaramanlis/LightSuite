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
%     extravol further channels of the same volume on the same grid (cell
%              of files; only for 'ExtraBrains' folders with one
%              chan_N_sample_register_20um.tif per channel)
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
%     'ExtraBrains' cell array of registration folders of further light-sheet
%                 brains (each with atlas2histology_tform.mat,
%                 transform_params.mat, bspline_atlas_to_samp_20um.txt and
%                 the 20 um registration volume). The animal's name is
%                 taken from the path (e.g. YX068); an animal already
%                 listed is skipped. With one volume per channel, the
%                 channel the registration ran on is used.
%     'SliceRoot' folder, or cell array of folders, searched (three levels deep) for brains that were
%                 physically sectioned and registered with the slice module
%                 (default '': none). These are listed with kind 'section':
%
%       name       the animal: the folder holding the registration, or its
%                  parent when the registration folder is called 'lightsuite*'
%       folder     the registration folder: transform_params.mat with
%                  'sliceids_in_sample_space' (elastix_forward/ with one
%                  B-spline file per section is used when it is there)
%       clickfile  the landmark file: atlas2histology_tform.mat in the
%                  registration folder, or the one in its parent folder when
%                  only that one has one entry per registered section (the
%                  sections were processed again after registering, and the
%                  GUI then saved a new, nearly empty file)
%       imgsource  'register' when sample_register_20um.tif has one page per
%                  registered section; else 'centered' (the original
%                  sections of volume_centered/, re-aligned, see
%                  LMSLICERECOVERIMAGES); else 'registered' (rebuilt from
%                  volume_registered/, needs the B-spline files)
%
%                 A folder without any of these images is skipped.
%                 When an animal has several registrations (e.g. 'lightsuite'
%                 and 'lightsuite_old'), the most recent transform_params.mat
%                 wins. The other fields of a section sample are '' (volfile,
%                 work); brains and cords have clickfile and imgsource ''.
%
%   See also LMBUILDDATASET, LMBRAINCLICKS, LMCORDCLICKS, LMSLICECLICKS.

ip = inputParser;
addParameter(ip, 'WorkRoot', '', @(x) ischar(x) || isstring(x));
addParameter(ip, 'SliceRoot', '', @(x) ischar(x) || isstring(x) || iscell(x));
addParameter(ip, 'ExtraBrains', {}, @iscell);
parse(ip, varargin{:});
workroot = char(ip.Results.WorkRoot);

samples = struct('name', {}, 'kind', {}, 'folder', {}, 'volfile', {}, 'work', {}, ...
    'clickfile', {}, 'imgsource', {}, 'extravol', {});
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
            'volfile', fullfile(folder, vf(1).name), 'work', work, 'clickfile', '', 'imgsource', '', 'extravol', {{}}); %#ok<AGROW>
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
        'volfile', '', 'work', '', 'clickfile', '', 'imgsource', '', 'extravol', {{}}); %#ok<AGROW>
end
%--------------------------------------------------------------------------
% registered light-sheet brains given by their registration folder
for ee = 1:numel(ip.Results.ExtraBrains)
    folder = char(ip.Results.ExtraBrains{ee});
    name   = regexp(folder, '(AM|AV|DK|YX|CGF)\d+', 'match', 'once');
    if isempty(name) || any(strcmp({samples.name}, name)) || ...
            ~exist(fullfile(folder, 'atlas2histology_tform.mat'), 'file') || ...
            ~exist(fullfile(folder, 'transform_params.mat'), 'file') || ...
            ~exist(fullfile(folder, 'bspline_atlas_to_samp_20um.txt'), 'file')
        continue
    end
    vf = dir(fullfile(folder, 'sample_register_20um.tif'));
    if isempty(vf)
        % several channels: the one the registration ran on
        chan = 1;
        rf   = fullfile(folder, 'regopts.mat');
        if exist(rf, 'file')
            R = load(rf);
            if isfield(R, 'opts') && isfield(R.opts, 'channelforregister')
                chan = R.opts.channelforregister;
            end
        end
        vf = dir(fullfile(folder, sprintf('chan_%d_sample_register_20um.tif', chan)));
    end
    if isempty(vf)
        continue
    end
    % the other channels of the same volume, for training on several channels
    ev = dir(fullfile(folder, 'chan_*_sample_register_20um.tif'));
    ev = ev(~strcmp({ev.name}, vf(1).name));
    samples(end+1) = struct('name', name, 'kind', 'brain', 'folder', folder, ...
        'volfile', fullfile(folder, vf(1).name), 'work', folder, 'clickfile', '', 'imgsource', '', ...
        'extravol', {fullfile(folder, {ev.name})}); %#ok<AGROW>
end
%--------------------------------------------------------------------------
sliceroots = cellstr(ip.Results.SliceRoot);
for rr = 1:numel(sliceroots)
    if isempty(sliceroots{rr}), continue; end
    new = listSliceSamples(sliceroots{rr});
    new = new(~ismember({new.name}, {samples(strcmp({samples.kind}, 'section')).name}));
    samples = [samples, new]; %#ok<AGROW>
end
%--------------------------------------------------------------------------
[~, isort] = sort(lower({samples.name}));
samples    = samples(isort);
end

%==========================================================================
function S = listSliceSamples(root)
S = struct('name', {}, 'kind', {}, 'folder', {}, 'volfile', {}, 'work', {}, ...
    'clickfile', {}, 'imgsource', {}, 'extravol', {});
f = [dir(fullfile(root, 'transform_params.mat')); dir(fullfile(root, '*', 'transform_params.mat')); ...
    dir(fullfile(root, '*', '*', 'transform_params.mat')); dir(fullfile(root, '*', '*', '*', 'transform_params.mat'))];
when = zeros(0, 1);
for ii = 1:numel(f)
    folder = f(ii).folder;
    if ~ismember('sliceids_in_sample_space', who('-file', fullfile(folder, 'transform_params.mat')))
        continue                                   % not a slice-module registration
    end
    T    = load(fullfile(folder, 'transform_params.mat'), 'sliceids_in_sample_space');
    Nsec = numel(T.sliceids_in_sample_space);
    nfwd = numel(dir(fullfile(folder, 'elastix_forward', '*_slice_bspline_atlas_to_samp_20um.txt')));
    % the landmark file with one entry per registered section
    [parent, leaf] = fileparts(folder);
    cand = {fullfile(folder, 'atlas2histology_tform.mat'), fullfile(parent, 'atlas2histology_tform.mat')};
    clickfile = '';
    for c = cand
        if exist(c{1}, 'file') && ismember('histology_control_points', who('-file', c{1}))
            C = load(c{1}, 'histology_control_points');
            if numel(C.histology_control_points) == Nsec
                clickfile = c{1};
                break
            end
        end
    end
    if isempty(clickfile)
        continue
    end
    regf = fullfile(folder, 'sample_register_20um.tif');
    if exist(regf, 'file') && numel(imfinfo(regf)) == Nsec
        imgsource = 'register';
    elseif ~isempty(dir(fullfile(folder, 'volume_registered', 'chan01_*.tif*'))) && ...
            ~isempty(dir(fullfile(folder, 'volume_centered', 'chan*.tif*')))
        imgsource = 'centered';                    % the original sections, re-aligned
    elseif ~isempty(dir(fullfile(folder, 'volume_registered', 'chan01_*.tif*'))) && nfwd == Nsec
        imgsource = 'registered';
    else
        continue
    end
    name = leaf;
    if startsWith(lower(leaf), 'lightsuite')
        [~, name] = fileparts(parent);
    end
    s = struct('name', name, 'kind', 'section', 'folder', folder, 'volfile', '', 'work', '', ...
        'clickfile', clickfile, 'imgsource', imgsource, 'extravol', {{}});
    iold = find(strcmp({S.name}, name), 1);
    if ~isempty(iold)
        if f(ii).datenum <= when(iold)
            continue                               % keep the most recent registration
        end
        S(iold) = s; when(iold) = f(ii).datenum;
    else
        S(end+1) = s; when(end+1, 1) = f(ii).datenum; %#ok<AGROW>
    end
end
end
