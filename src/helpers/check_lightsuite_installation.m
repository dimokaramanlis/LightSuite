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

bar      = repmat('=', 1, 60);
nmissing = 0;
fprintf('\n%s\nLightSuite installation check\n%s\n', bar, bar);

%--------------------------------------------------------------------------
% 1. MATLAB
if isMATLABReleaseOlderThan("R2022b")
    nmissing = nmissing + report(false, 'MATLAB version', 'R2022b or newer is needed');
else
    report(true, 'MATLAB version', version('-release'));
end
installed = ver;
toolboxes = {'Computer Vision Toolbox', 'Image Processing Toolbox', 'Optimization Toolbox', ...
             'Parallel Computing Toolbox', 'Statistics and Machine Learning Toolbox'};
for ii = 1:numel(toolboxes)
    has = any(strcmp(toolboxes{ii}, {installed.Name}));
    nmissing = nmissing + report(has, toolboxes{ii}, 'install it with the MATLAB Add-On Explorer');
end

%--------------------------------------------------------------------------
% 2. Bio-Formats (installed as MATLAB add-ons, see the installation page)
addons = {'Bioformats Image Toolbox', 'BioformatsImage.m'; 'Bio-Formats functions (bfmatlab)', 'bfopen.m'};
for ii = 1:size(addons, 1)
    found = which(addons{ii, 2});
    if isempty(found)
        nmissing = nmissing + report(false, addons{ii, 1}, 'not on the MATLAB path, see docs/installation.md');
    else
        report(true, addons{ii, 1}, fileparts(found));
    end
end

%--------------------------------------------------------------------------
% 3. elastix
release = elastixRelease();
try
    warnstate = warning('off', 'elastixBinary:systemPath');
    restore   = onCleanup(@() warning(warnstate));
    [exe, info] = elastixBinary('elastix');
    elastixBinary('transformix');
    clear restore
    note = sprintf('%s in %s', info.version, fileparts(exe));
    if ~strcmp(info.version, release.version)
        note = sprintf('%s (LightSuite is tested with %s: run setupLightSuite)', note, release.version);
    end
    report(true, 'elastix / transformix', note);
catch err
    nmissing = nmissing + report(false, 'elastix / transformix', [err.message ' Run setupLightSuite.']);
end

%--------------------------------------------------------------------------
% 4. atlases and BCPD
resources = lightsuiteResources();
for ires = 1:numel(resources)
    res = resources(ires);
    if (strcmp(res.name, 'bcpd') && ~ispc)
        continue
    end
    found = cellfun(@(f) lightsuiteAtlasFile(f, false), {res.files.name}, 'UniformOutput', false);
    has   = ~cellfun(@isempty, found);
    if all(has)
        report(true, res.title, fileparts(found{1}));
    elseif res.default
        nmissing = nmissing + report(false, res.title, ...
            sprintf('run setupLightSuite(''components'', ''%s'')', res.name));
    else
        fprintf('  [    ] %s: optional, setupLightSuite(''components'', ''%s'')\n', res.title, res.name);
    end
end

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

%--------------------------------------------------------------------------
function missing = report(has, name, note)
missing = ~has;
if has
    if any(strcmp(note, {'install it with the MATLAB Add-On Explorer'}))
        note = 'found';
    end
    fprintf('  [ ok ] %s: %s\n', name, note);
else
    fprintf('  [MISSING] %s: %s\n', name, note);
end
end
