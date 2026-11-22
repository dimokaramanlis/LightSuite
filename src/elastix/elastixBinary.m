function [exe, info] = elastixBinary(tool)
%ELASTIXBINARY Locate the elastix or transformix executable used by LightSuite.
%
%   EXE = ELASTIXBINARY('elastix') or ELASTIXBINARY('transformix') returns the
%   full path of the executable. The search order is:
%     1. the folder in the environment variable LIGHTSUITE_ELASTIX_DIR,
%     2. the copy installed by setupLightSuite in <.lightsuite>/elastix
%        (the version LightSuite is tested with first, otherwise the newest),
%     3. the system PATH (a warning is shown: that version is not tested).
%
%   [EXE, INFO] = ... also returns INFO.source ('environment', 'lightsuite' or
%   'path'), INFO.libdir (folder of the shared libraries, may be empty) and
%   INFO.version (e.g. '5.2.0', read from the executable).
%
%   ELASTIXBINARY('reset') forgets the cached locations (e.g. after
%   installing another version).
%
%   See also SETUPLIGHTSUITE, ELASTIXRUN, LIGHTSUITEHOME.

persistent cache
if isempty(cache)
    cache = struct();
end
if nargin < 1
    tool = 'elastix';
end
tool = char(tool);
if strcmp(tool, 'reset')
    cache = struct();
    return
end
tool = validatestring(tool, {'elastix', 'transformix'});

% the cache is only valid for the home folder / override it was built with
cachekey = [lightsuiteHome() '|' getenv('LIGHTSUITE_ELASTIX_DIR')];
if isfield(cache, tool) && strcmp(cache.(tool).key, cachekey) && isfile(cache.(tool).exe)
    exe  = cache.(tool).exe;
    info = cache.(tool).info;
    return
end

if ispc
    exename = [tool '.exe'];
else
    exename = tool;
end

exe  = '';
info = struct('source', '', 'libdir', '', 'version', '');

% 1. explicit override
envdir = getenv('LIGHTSUITE_ELASTIX_DIR');
if ~isempty(envdir)
    exe = findExecutable(envdir, exename);
    if isempty(exe)
        error('elastixBinary:badOverride', ...
            'LIGHTSUITE_ELASTIX_DIR is set to %s, but %s was not found there.', envdir, exename);
    end
    info.source = 'environment';
end

% 2. installed by setupLightSuite
if isempty(exe)
    root     = fullfile(lightsuiteHome(), 'elastix');
    release  = elastixRelease();
    versdirs = dir(root);
    versdirs = versdirs([versdirs.isdir] & ~startsWith({versdirs.name}, '.'));
    names    = sort({versdirs.name});
    names    = [{release.version}, flip(setdiff(names, {release.version}))];
    for ii = 1:numel(names)
        exe = findExecutable(fullfile(root, names{ii}), exename);
        if ~isempty(exe)
            info.source = 'lightsuite';
            break
        end
    end
end

% 3. system PATH
if isempty(exe)
    if ispc
        [status, out] = system(['where ' exename]);
    else
        [status, out] = system(['command -v ' exename]);
    end
    if status == 0
        found = strtrim(splitlines(strtrim(out)));
        found = found(cellfun(@isfile, found));
        if ~isempty(found)
            exe = found{1};
            info.source = 'path';
        end
    end
end

if isempty(exe)
    error('elastixBinary:notFound', ...
        ['The %s executable was not found. Run setupLightSuite to download ' ...
         'elastix into %s.'], tool, fullfile(lightsuiteHome(), 'elastix'));
end

% shared libraries shipped next to the executables (Linux / macOS)
exedir = fileparts(exe);
for cand = {fullfile(fileparts(exedir), 'lib'), fullfile(exedir, 'lib'), exedir}
    if isfolder(cand{1}) && ~isempty(dir(fullfile(cand{1}, 'lib*ANNlib*')))
        info.libdir = cand{1};
        break
    end
end

[status, out] = elastixRun(exe, '--version', info.libdir);
tok = regexp(out, 'version:?\s*([\d\.]+)', 'tokens', 'once');
if status ~= 0 || isempty(tok)
    error('elastixBinary:cannotRun', '%s was found but does not run:\n%s', exe, out);
end
info.version = tok{1};

if strcmp(info.source, 'path')
    release = elastixRelease();
    warning('elastixBinary:systemPath', ...
        ['Using %s %s from the system PATH (%s). LightSuite is tested with ' ...
         'elastix %s; run setupLightSuite to install it in %s.'], ...
        tool, info.version, exe, release.version, lightsuiteHome());
end

cache.(tool) = struct('key', cachekey, 'exe', exe, 'info', info);
end

%--------------------------------------------------------------------------
function exe = findExecutable(folder, exename)
exe = '';
if ~isfolder(folder)
    return
end
hits = dir(fullfile(folder, '**', exename));
hits = hits(~[hits.isdir]);
if ~isempty(hits)
    exe = fullfile(hits(1).folder, hits(1).name);
end
end
