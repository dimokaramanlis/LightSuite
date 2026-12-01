function ok = check_lightsuite_installation()
%CHECK_LIGHTSUITE_INSTALLATION Report whether LightSuite has all it needs.
%
%   CHECK_LIGHTSUITE_INSTALLATION() checks the MATLAB version and toolboxes,
%   the Bio-Formats readers, elastix, the atlases and BCPD, prints one line
%   per item and says how to fix what is missing. All items are checked;
%   nothing is changed.
%
%   OK = CHECK_LIGHTSUITE_INSTALLATION() returns true if nothing required is
%   missing.
%
%   See also SETUPLIGHTSUITE, UPDATELIGHTSUITE.

bar   = repmat('=', 1, 60);
items = cell(0, 3);   % name, found?, where it is / how to fix it
fprintf('\n%s\nLightSuite installation check\n%s\n', bar, bar);

% 1. MATLAB
items(end+1, :) = {'MATLAB R2022b or newer', ~isMATLABReleaseOlderThan("R2022b"), version('-release')};
installed = ver;
for name = {'Computer Vision Toolbox', 'Image Processing Toolbox', 'Optimization Toolbox', ...
            'Parallel Computing Toolbox', 'Statistics and Machine Learning Toolbox'}
    has = any(strcmp(name{1}, {installed.Name}));
    fix = {'install it with the MATLAB Add-On Explorer', 'installed'};
    items(end+1, :) = {name{1}, has, fix{1 + has}}; %#ok<AGROW>
end

% 2. Bio-Formats (installed by hand, see docs/installation.md)
addons = {'Bioformats Image Toolbox', 'BioformatsImage.m'; 'Bio-Formats functions (bfmatlab)', 'bfopen.m'};
for ii = 1:size(addons, 1)
    found = fileparts(which(addons{ii, 2}));
    if isempty(found)
        items(end+1, :) = {addons{ii, 1}, false, 'not on the MATLAB path, see docs/installation.md'}; %#ok<AGROW>
    else
        items(end+1, :) = {addons{ii, 1}, true, found}; %#ok<AGROW>
    end
end

% 3. elastix
release = elastixRelease();
try
    warnstate = warning('off', 'elastixBinary:systemPath');
    [~, info] = elastixBinary('elastix');
    elastixBinary('transformix');
    warning(warnstate);
    note = sprintf('%s in %s', info.version, fileparts(info.exe));
    if ~strcmp(info.version, release.version)
        note = sprintf('%s (LightSuite is tested with %s: run setupLightSuite)', note, release.version);
    end
    items(end+1, :) = {'elastix / transformix', true, note};
catch err
    warning(warnstate);
    items(end+1, :) = {'elastix / transformix', false, [err.message ' Run setupLightSuite.']};
end

% 4. atlases and BCPD (BCPD is only distributed for Windows)
for res = lightsuiteResources()
    if strcmp(res.name, 'bcpd') && ~ispc
        continue
    end
    found = cellfun(@(f) lightsuiteAtlasFile(f, false), {res.files.name}, 'UniformOutput', false);
    if ~any(cellfun(@isempty, found))
        items(end+1, :) = {res.title, true, fileparts(found{1})}; %#ok<AGROW>
    elseif res.default
        items(end+1, :) = {res.title, false, sprintf('run setupLightSuite(''components'', ''%s'')', res.name)}; %#ok<AGROW>
    else
        fprintf('  [optional] %s: setupLightSuite(''components'', ''%s'')\n', res.title, res.name);
    end
end

labels = {'MISSING', ' ok '};
for ii = 1:size(items, 1)
    fprintf('  [%s] %s: %s\n', labels{1 + items{ii, 2}}, items{ii, 1}, items{ii, 3});
end
% atlases added by the user (addLightSuiteAtlas)
useratlases = listLightSuiteAtlases();
for ii = 2:numel(useratlases)
    fprintf('  [ ok ] Your atlas "%s" (%s, %g um): %s\n', useratlases(ii).id, ...
        useratlases(ii).title, useratlases(ii).res, useratlases(ii).folder);
end
nmissing = nnz(~[items{:, 2}]);
fprintf('%s\n', bar);
if nmissing == 0
    fprintf('LightSuite is ready to use.\n');
else
    fprintf('%d item(s) need attention (marked MISSING above).\n', nmissing);
end
fprintf('%s\n\n', bar);
if nargout > 0
    ok = nmissing == 0;
end
end
