function out = volumeToFlatmap(vol, opts)
%VOLUMETOFLATMAP Project a 10 um Allen-space volume onto the cortical flatmap.
%   out = volumeToFlatmap(vol, opts) reduces the volume along every cortical
%   streamline (mean by default) and paints the result on the butterfly
%   flatmap, with the two hemispheres on separate wings. It uses the same
%   image frame as cellsToFlatmap, so cells from that function overlay the
%   result directly:
%       imagesc(out.flatmap.'); axis image; hold on
%       plot(fm.flatxy(:,1), fm.flatxy(:,2), '.')
%
%   It is the same projection as ccf_streamlines Isocortex2dProjector
%   (each flatmap pixel takes the streamline that owns it), as also used by
%   fusiVolumeToFlatmap, with these differences:
%     - the volume is passed as a raw file and read through a memory map, so it
%       can be over the 2 GB .mat limit (a 10 um volume is 2.4 GB as uint16,
%       4.8 GB as single);
%     - streamlines are processed in chunks, so memory stays low;
%     - it gives both wings, or one wing if only one hemisphere is given;
%     - it can be limited to some cortical layers or to a depth window.
%   Streamlines that own pixels come from the cellsToFlatmap cache
%   (<resourcedir>/cells_flatmap_cache). If the cache is missing, the first
%   call builds it (~1-2 min).
%
%   Input:
%     vol   10 um volume in CCF orientation (dim1 = AP, dim2 = DV, dim3 = ML),
%           as annotation_10.nii.gz, any numeric or logical class:
%             [1320 800 1140]  whole brain, or
%             [1320 800  570]  one hemisphere (set opts.hemisphere): CCF ML
%                              planes 1:570 ('left') or 571:1140 ('right').
%           NaN voxels are ignored by every reduction, so NaN-mask voxels to
%           exclude them.
%     opts:
%        .pythonexe   REQUIRED path to the python(.exe) with ccf_streamlines.
%        .resourcedir flatmap resources, as in cellsToFlatmap
%                     (default 'D:\AllenAtlas\flatmaps').
%        .kind        'mean' (default), 'max', 'min' or 'sum' along the streamline.
%        .hemisphere  for a single-hemisphere volume: 'left' or 'right'
%                     (required then; ignored for a whole-brain volume).
%        .layers      cell array of layers to keep, a subset of
%                     {'L1','L2/3','L4','L5','L6a','L6b'} taken from each
%                     streamline's own layer extents (default {} = whole depth).
%        .depthrange_um [min max] depth below pia along the streamline
%                     (default [] = whole depth). Combined with .layers by AND.
%        .rowchunk    streamlines per chunk (default 20000).
%        .boundaries  also return area outlines (default true).
%        .scriptpath  worker path (default: py/volume_flatmap_project.py).
%        .tempdir     scratch dir for the exchange files (default tempdir); needs
%                     space for one copy of vol.
%        .keeptemp    keep the exchange files (default false).
%        .verbose     default true.
%
%   Output struct out:
%     .flatmap     single image of size(.viewmask), the reduced value per flatmap
%                  pixel. Display with imagesc(out.flatmap.'). NaN outside
%                  cortex, on a wing that was not given, and where a streamline
%                  has no finite voxel in the selected layers or depths.
%     .nvox        voxels that contributed to each pixel.
%     .viewmask    butterfly image, true where cortex exists.
%     .midline_x   x separating the wings (left x < midline_x).
%     .hemispheres {'left','right'} or the single one projected.
%     .regionBoundaries  .names, .coords {Mx2 [x y]}, .isright: area outlines,
%                  in the units of cellsToFlatmap's flatxy.
%     .kind, .layers, .depthrange_um   settings used.
%
%   Example:
%     o  = struct('pythonexe', 'C:\...\envs\allensdk\python.exe');
%     fm = volumeToFlatmap(density10um, o);
%     imagesc(fm.flatmap.', 'AlphaData', ~isnan(fm.flatmap.')); axis image off
%   See demos/ls_volume_flatmap.m.
%
%   See also CELLSTOFLATMAP, FUSIVOLUMETOFLATMAP.

if nargin < 2, opts = struct(); end
opts = setdefault(opts, 'pythonexe',     '');
opts = setdefault(opts, 'resourcedir',   'D:\AllenAtlas\flatmaps');
opts = setdefault(opts, 'kind',          'mean');
opts = setdefault(opts, 'hemisphere',    '');
opts = setdefault(opts, 'layers',        {});
opts = setdefault(opts, 'depthrange_um', []);
opts = setdefault(opts, 'rowchunk',      20000);
opts = setdefault(opts, 'boundaries',    true);
opts = setdefault(opts, 'scriptpath',    fullfile(fileparts(mfilename('fullpath')), ...
    'py', 'volume_flatmap_project.py'));
opts = setdefault(opts, 'tempdir',       tempdir);
opts = setdefault(opts, 'keeptemp',      false);
opts = setdefault(opts, 'verbose',       true);

% ---- validate inputs ---------------------------------------------------
if isempty(opts.pythonexe)
    error('volumeToFlatmap:noPython', ...
        'opts.pythonexe is required: the python(.exe) of the env with ccf_streamlines.');
end
if exist(opts.pythonexe, 'file') ~= 2
    error('volumeToFlatmap:badPython', 'python not found: %s', opts.pythonexe);
end
if exist(opts.scriptpath, 'file') ~= 2
    error('volumeToFlatmap:noScript', 'worker script not found: %s', opts.scriptpath);
end
if exist(opts.resourcedir, 'dir') ~= 7
    error('volumeToFlatmap:noResources', 'resourcedir not found: %s', opts.resourcedir);
end
if ~any(strcmpi(opts.kind, {'mean', 'max', 'min', 'sum'}))
    error('volumeToFlatmap:kind', 'kind must be mean, max, min or sum.');
end
sz = size(vol, 1:3);
if ndims(vol) > 3 || ~isequal(sz(1:2), [1320 800]) || ~any(sz(3) == [1140 570])
    error('volumeToFlatmap:shape', ...
        ['vol is %s; a 10 um CCF (AP,DV,ML) volume is [1320 800 1140], or ', ...
         '[1320 800 570] for one hemisphere.'], mat2str(size(vol)));
end
if sz(3) == 570
    switch lower(opts.hemisphere)
        case 'left',  ml0 = 0;
        case 'right', ml0 = 570;
        otherwise
            error('volumeToFlatmap:hemisphere', ...
                'single-hemisphere volume: set opts.hemisphere to ''left'' or ''right''.');
    end
    hemis = {lower(opts.hemisphere)};
else
    ml0 = 0;
    hemis = {'left', 'right'};
end
layers = cellstr(opts.layers);
okl = {'L1', 'L2/3', 'L4', 'L5', 'L6a', 'L6b'};
if ~all(ismember(layers, okl))
    error('volumeToFlatmap:layers', 'layers must be among %s.', strjoin(okl, ', '));
end
dr = double(opts.depthrange_um);
if ~isempty(dr) && numel(dr) ~= 2
    error('volumeToFlatmap:depth', 'depthrange_um must be [min max] in um.');
end

% ---- raw exchange file (no 2 GB .mat limit, memory-mapped by the worker) --
if islogical(vol), vol = uint8(vol); end
cls = class(vol);
dtypes = struct('uint8','uint8','int8','int8','uint16','uint16','int16','int16', ...
    'uint32','uint32','int32','int32','single','float32','double','float64');
if ~isfield(dtypes, cls)
    error('volumeToFlatmap:class', 'unsupported class %s.', cls);
end
tag     = sprintf('%s_%09d', datestr(now, 'yyyymmddHHMMSS'), randi(1e9)); %#ok<TNOW1,DATST>
infile  = fullfile(opts.tempdir, sprintf('volflat_in_%s.bin',  tag));
outfile = fullfile(opts.tempdir, sprintf('volflat_out_%s.mat', tag));
cleaner = onCleanup(@() cleanupTemp(infile, outfile, opts.keeptemp));
fid = fopen(infile, 'w', 'l');
if fid < 0, error('volumeToFlatmap:tempfile', 'cannot write %s', infile); end
cnt = fwrite(fid, vol, cls);
fclose(fid);
if cnt ~= numel(vol)
    error('volumeToFlatmap:tempfile', 'wrote %d of %d voxels to %s (disk full?)', ...
        cnt, numel(vol), infile);
end

args = sprintf(['"%s" --input "%s" --dtype %s --nml %d --ml0 %d --output "%s" ', ...
    '--resourcedir "%s" --kind %s --rowchunk %d'], ...
    opts.scriptpath, infile, dtypes.(cls), sz(3), ml0, outfile, ...
    opts.resourcedir, lower(opts.kind), round(opts.rowchunk));
if ~isempty(layers), args = sprintf('%s --layers "%s"', args, strjoin(layers, ',')); end
if ~isempty(dr),     args = sprintf('%s --depthmin %g --depthmax %g', args, dr(1), dr(2)); end
if ~opts.boundaries, args = [args ' --no-boundaries']; end

cmd = sprintf('"%s" -u %s', opts.pythonexe, args);
if ispc
    % conda DLLs (VTK etc.) resolve only with the env dirs on PATH
    envroot = fileparts(opts.pythonexe);
    pathadd = strjoin({envroot, fullfile(envroot, 'Library', 'bin'), ...
        fullfile(envroot, 'Library', 'mingw-w64', 'bin'), ...
        fullfile(envroot, 'Library', 'usr', 'bin'), ...
        fullfile(envroot, 'Scripts'), fullfile(envroot, 'bin')}, ';');
    cmd = sprintf('set "PATH=%s;%%PATH%%" && %s', pathadd, cmd);
end

if opts.verbose, fprintf('volumeToFlatmap: running Python worker...\n'); end
[status, cmdout] = system(cmd);
if opts.verbose && ~isempty(strtrim(cmdout)), fprintf('%s\n', strtrim(cmdout)); end
if status ~= 0
    error('volumeToFlatmap:pythonFailed', 'Python worker failed (status %d):\n%s', status, cmdout);
end
if exist(outfile, 'file') ~= 2
    error('volumeToFlatmap:noOutput', 'Python worker produced no output. Log:\n%s', cmdout);
end

% ---- collect results (python 0-based pixel -> MATLAB 1-based) -----------
R   = load(outfile);
out = struct();
out.flatmap     = single(R.flatmap);
out.nvox        = single(R.nvox);
out.viewmask    = logical(R.viewmask);
out.midline_x   = double(R.midline_x) + 1;
out.hemispheres = hemis;
out.regionBoundaries = struct('names', {{}}, 'coords', {{}}, 'isright', false(1, 0));
if isfield(R, 'region_names') && isfield(R, 'region_coords')
    nm = R.region_names; co = R.region_coords;
    if ~iscell(nm), nm = num2cell(nm); end
    if ~iscell(co), co = num2cell(co); end
    out.regionBoundaries.names  = cellfun(@(s) char(string(s)), nm(:).', 'UniformOutput', false);
    out.regionBoundaries.coords = cellfun(@(c) double(c) + 1, co(:).', 'UniformOutput', false);
    out.regionBoundaries.isright = logical(R.region_isright(:).');
end
out.kind          = lower(opts.kind);
out.layers        = layers;
out.depthrange_um = dr;
if opts.verbose
    fprintf('volumeToFlatmap: %d flatmap pixels with values (%s, %s).\n', ...
        nnz(~isnan(out.flatmap)), out.kind, strjoin(hemis, '+'));
end
end

% =========================================================================
function cleanupTemp(infile, outfile, keep)
if keep, return; end
if exist(infile,  'file') == 2, delete(infile);  end
if exist(outfile, 'file') == 2, delete(outfile); end
end

function s = setdefault(s, f, v)
if ~isfield(s, f) || isempty(s.(f)), s.(f) = v; end
end
