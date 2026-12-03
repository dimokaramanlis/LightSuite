function folder = addLightSuiteAtlas(atlasid, template, annotation, regions, resolution, varargin)
%ADDLIGHTSUITEATLAS Make your own brain atlas available to LightSuite.
%
%   ADDLIGHTSUITEATLAS(ATLASID, TEMPLATE, ANNOTATION, REGIONS, RESOLUTION)
%   checks the atlas and stores it in <.lightsuite>/atlases/ATLASID. After
%   that, set opts.atlasid = ATLASID before the registration of a sample and
%   every later step (control points, registration, counting, tracing) uses
%   this atlas.
%
%   Inputs
%     ATLASID     Name of the atlas: letters, digits and underscores, e.g.
%                 'rat_waxholm_39um'.
%     TEMPLATE    Reference image the samples are registered to: a 3D array,
%                 or the path of a NIfTI (.nii, .nii.gz) or TIFF stack.
%     ANNOTATION  Region label of every voxel, same size as TEMPLATE: a 3D
%                 array of non-negative integers (0 = outside the brain), or
%                 a file as above.
%     REGIONS     Table (or the path of a .csv file) with one row per region
%                 and the columns
%                   index      value of the region in ANNOTATION ('id' is
%                              accepted as the column name too)
%                   name       region name
%                 and optionally
%                   acronym    short name (default: the name)
%                   structure  name of the region one level up, and
%                   division   name of the major division; both are written
%                              next to every region in the result tables
%                              (default: the name)
%                   red, green, blue   colour, 0-255 (default: generated)
%     RESOLUTION  Voxel size in micrometres. The atlas must be isotropic.
%
%   Orientation. LightSuite expects the volumes arranged as the Allen atlas:
%   dimension 1 runs from anterior to posterior, dimension 2 from dorsal to
%   ventral and dimension 3 from one side to the other, with the midline in
%   the middle of dimension 3 (results are split into two hemispheres
%   there). Use 'permute' and 'flip' if your files are arranged differently,
%   and check the figure this function shows.
%
%   Name/value options
%     'permute'    Order of the dimensions of your volumes that gives
%                  [AP DV ML], e.g. [3 2 1] (default [1 2 3]).
%     'flip'       Dimensions to reverse after permuting, e.g. [1 2].
%     'title'      Description shown by LISTLIGHTSUITEATLASES.
%     'overwrite'  true to replace an atlas with the same id (default false).
%     'show'       false to skip the check figure (default true).
%
%   Annotation values larger than 65535 (e.g. raw Allen structure ids) are
%   replaced by compact indices; the original value is kept in the column
%   'original_id' of the region table.
%
%   Example: the Allen atlas at 25 um as a separate atlas
%     a  = loadBrainAtlas('allen2020_10um');
%     addLightSuiteAtlas('allen_25um', imresize3(a.tv, 0.4), ...
%         imresize3(a.av, 0.4, 'nearest'), a.regions, 25);
%
%   See also LOADBRAINATLAS, LISTLIGHTSUITEATLASES, SETUPLIGHTSUITE.

p = inputParser;
p.addParameter('permute', [1 2 3], @(x) isequal(sort(x(:))', 1:3));
p.addParameter('flip', [], @(x) all(ismember(x, 1:3)));
p.addParameter('title', '');
p.addParameter('overwrite', false);
p.addParameter('show', true);
p.parse(varargin{:});
opts = p.Results;

%--------------------------------------------------------------------------
% id and target folder
atlasid = char(atlasid);
if isempty(regexp(atlasid, '^[A-Za-z][A-Za-z0-9_]*$', 'once'))
    error('addLightSuiteAtlas:badId', ...
        'The atlas id "%s" must start with a letter and contain only letters, digits and underscores.', atlasid);
end
reserved = [{'allen2020_10um', 'allen2020fusi_50um', 'spinalcord'}, ...
    arrayfun(@(r) lastFolder(r.folder), lightsuiteResources(), 'UniformOutput', false)];
if ismember(atlasid, reserved)
    error('addLightSuiteAtlas:reservedId', 'The atlas id "%s" is used by LightSuite itself.', atlasid);
end
folder = lightsuiteHome('atlases', atlasid);
if isfile(fullfile(folder, 'atlas.json')) && ~opts.overwrite
    error('addLightSuiteAtlas:exists', ...
        'Atlas "%s" already exists in %s. Pass ''overwrite'', true to replace it.', atlasid, folder);
end
if ~(isnumeric(resolution) && isscalar(resolution) && resolution > 0)
    error('addLightSuiteAtlas:badResolution', ...
        'RESOLUTION must be one number, the voxel size in micrometres (the atlas must be isotropic).');
end

%--------------------------------------------------------------------------
% volumes
tv = readVolume(template, 'TEMPLATE');
av = readVolume(annotation, 'ANNOTATION');
if ~isequal(size(tv), size(av))
    error('addLightSuiteAtlas:sizeMismatch', ...
        'TEMPLATE is %s and ANNOTATION is %s: they must have the same size.', ...
        mat2str(size(tv)), mat2str(size(av)));
end
if any(av(:) < 0) || any(av(:) ~= round(av(:)))
    error('addLightSuiteAtlas:badAnnotation', ...
        'ANNOTATION must contain non-negative integers (0 outside the brain).');
end
tv = permute(tv, opts.permute);
av = permute(av, opts.permute);
for d = opts.flip(:)'
    tv = flip(tv, d);
    av = flip(av, d);
end
if mod(size(av, 3), 2) ~= 0
    error('addLightSuiteAtlas:oddWidth', ...
        ['Dimension 3 (left-right) has %d voxels. It must be even, with the midline in the ' ...
         'middle: pad or crop the volumes by one plane.'], size(av, 3));
end

%--------------------------------------------------------------------------
% region table
if ~istable(regions)
    regions = readtable(char(regions));
end
vars = regions.Properties.VariableNames;
if ~ismember('index', vars) && ismember('id', vars)
    regions = renamevars(regions, 'id', 'index');
    vars    = regions.Properties.VariableNames;
end
if ~all(ismember({'index', 'name'}, vars))
    error('addLightSuiteAtlas:badRegions', ...
        'REGIONS needs the columns "index" (or "id") and "name". It has: %s.', strjoin(vars, ', '));
end
regions.index = double(regions.index);
if numel(unique(regions.index)) ~= height(regions)
    error('addLightSuiteAtlas:duplicateRegions', 'REGIONS lists some values of "index" more than once.');
end
regions.name = cellstr(string(regions.name));
for col = {'acronym', 'structure', 'division'}
    if ismember(col{1}, vars)
        regions.(col{1}) = cellstr(string(regions.(col{1})));
    else
        regions.(col{1}) = regions.name;
    end
end

present = unique(av(:));
present = double(present(present > 0));
missing = setdiff(present, regions.index);
if ~isempty(missing)
    warning('addLightSuiteAtlas:unnamedRegions', ...
        ['%d value(s) of ANNOTATION have no row in REGIONS (first ones: %s). ' ...
         'They are added with the name "region <value>".'], numel(missing), mat2str(missing(1:min(5, end))'));
    extra = regions(ones(numel(missing), 1), :);
    extra.index = missing;
    for col = {'name', 'acronym', 'structure', 'division'}
        extra.(col{1}) = arrayfun(@(v) sprintf('region %d', v), missing, 'UniformOutput', false);
    end
    regions = [regions; extra];
end
if ~ismember(0, regions.index)
    outside = regions(1, :);
    outside.index = 0;
    for col = {'name', 'acronym', 'structure', 'division'}
        outside.(col{1}) = {'outside'};
    end
    regions = [outside; regions];
end
regions = sortrows(regions, 'index');

% LightSuite counts with the annotation value as array index: keep it small
if max(regions.index) > 65535
    regions.original_id = regions.index;
    newindex            = (0:height(regions) - 1)';     % 0 stays 0
    [~, loc]            = ismember(double(av), regions.index);
    av                  = reshape(newindex(loc), size(av));
    regions.index       = newindex;
    fprintf('Annotation values replaced by indices 0..%d (original values in "original_id").\n', ...
        height(regions) - 1);
end
if ~all(ismember({'red', 'green', 'blue'}, vars))
    rgb           = round(255 * hsv2rgb([mod((0:height(regions) - 1)' * 0.618, 1), ...
        0.55 * ones(height(regions), 1), 0.9 * ones(height(regions), 1)]));
    rgb(regions.index == 0, :) = 255;
    regions.red   = rgb(:, 1);
    regions.green = rgb(:, 2);
    regions.blue  = rgb(:, 3);
end
keep = [{'index', 'name', 'acronym', 'structure', 'division', 'red', 'green', 'blue'}, ...
    intersect({'original_id'}, regions.Properties.VariableNames)];
regions = regions(:, keep);

%--------------------------------------------------------------------------
% write: volumes first, atlas.json last, so that a half-written atlas is not found
[~, ~] = mkdir(folder);
if isfile(fullfile(folder, 'atlas.json'))
    delete(fullfile(folder, 'atlas.json'));
end
if max(regions.index) <= 65535
    av = uint16(av);
else
    av = uint32(av);
end
if ~(isa(tv, 'uint8') || isa(tv, 'uint16') || isa(tv, 'single'))
    tv = single(tv);
end
niftiwrite(tv, fullfile(folder, 'template.nii'), 'Compressed', true);
niftiwrite(av, fullfile(folder, 'annotation.nii'), 'Compressed', true);
writetable(regions, fullfile(folder, 'regions.csv'), 'Delimiter', ';');
info = struct('id', atlasid, 'title', char(opts.title), 'resolution_um', resolution, ...
    'size', size(av), 'orientation', 'AP DV ML', 'added', char(datetime('now', 'Format', 'yyyy-MM-dd')));
if isempty(info.title)
    info.title = atlasid;
end
fid = fopen(fullfile(folder, 'atlas.json'), 'w');
fwrite(fid, jsonencode(info, 'PrettyPrint', true));
fclose(fid);

fprintf('Atlas "%s" added: %s voxels of %g um, %d regions, in %s\n', ...
    atlasid, mat2str(size(av)), resolution, height(regions) - 1, folder);
fprintf('Use it with opts.atlasid = ''%s''.\n', atlasid);

if opts.show
    showAtlasCheck(tv, av, atlasid);
end
if nargout == 0
    clear folder
end
end

%==========================================================================
function vol = readVolume(source, label)
if isnumeric(source)
    vol = source;
else
    source = char(source);
    if ~isfile(source)
        error('addLightSuiteAtlas:fileNotFound', '%s file not found: %s', label, source);
    end
    if endsWith(lower(source), {'.nii', '.nii.gz'})
        vol = niftiread(source);
    elseif endsWith(lower(source), {'.tif', '.tiff'})
        vol = tiffreadVolume(source);
    else
        error('addLightSuiteAtlas:fileType', ...
            '%s: %s is not a NIfTI or TIFF file. Read it yourself and pass the array.', label, source);
    end
end
if ndims(vol) ~= 3
    error('addLightSuiteAtlas:notAVolume', '%s must be a 3D volume, it has size %s.', label, mat2str(size(vol)));
end
end

%--------------------------------------------------------------------------
function name = lastFolder(folder)
[~, name] = fileparts(folder);
end

%--------------------------------------------------------------------------
function showAtlasCheck(tv, av, atlasid)
% Middle plane along every dimension with the region borders, to check the
% orientation by eye.
sz     = size(tv);
titles = {'dimension 1 (AP) middle: coronal plane, dorsal up, midline vertical in the middle', ...
          'dimension 2 (DV) middle: horizontal plane, anterior up', ...
          'dimension 3 (ML) middle: sagittal plane at the midline, anterior left, dorsal up'};
figure('Name', sprintf('Atlas check: %s', atlasid), 'Color', 'w', 'Position', [60 60 1500 480]);
for d = 1:3
    idx    = {':', ':', ':'};
    idx{d} = round(sz(d) / 2);
    im     = squeeze(tv(idx{:}));
    lab    = single(squeeze(av(idx{:})));
    if d == 3
        im  = im';            % [AP DV] -> rows DV, columns AP
        lab = lab';
    end
    [gx, gy] = gradient(lab);
    border   = (gx ~= 0 | gy ~= 0) & lab > 0;
    subplot(1, 3, d);
    imagesc(im, double(quantile(single(im(:)), [0.01 0.999]))); colormap(gca, gray); axis image off; hold on;
    [r, c] = find(border);
    plot(c, r, '.', 'Color', [1 0.8 0.3], 'MarkerSize', 2);
    title(titles{d}, 'FontSize', 8);
end
sgtitle(sprintf('%s: check that the three views look as described', strrep(atlasid, '_', '\_')));
end
