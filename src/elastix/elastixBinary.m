function [cmd, info] = elastixBinary(tool)
%ELASTIXBINARY Command that runs the elastix or transformix program.
%
%   CMD = ELASTIXBINARY('elastix') or ELASTIXBINARY('transformix') returns the
%   start of a system command (the quoted full path of the program), to be
%   followed by its arguments: system([CMD ' -f ...']). The program is looked
%   for in
%     1. the folder in the environment variable LIGHTSUITE_ELASTIX_DIR,
%     2. the copy installed by setupLightSuite in <.lightsuite>/elastix
%        (the version LightSuite is tested with first, otherwise the newest),
%     3. the system PATH (with a warning: that version is not tested).
%
%   [CMD, INFO] = ... also returns INFO.exe (full path), INFO.version and
%   INFO.source ('environment', 'lightsuite' or 'path').
%
%   The result is remembered; ELASTIXBINARY('reset') forgets it (e.g. after
%   installing another version).
%
%   See also SETUPLIGHTSUITE, ELASTIXREGISTER, ELASTIXTRANSFORM.

persistent cache
if strcmp(tool, 'reset')
    cache = [];
    return
end
tool = validatestring(tool, {'elastix', 'transformix'});
key  = [lightsuiteHome() '|' getenv('LIGHTSUITE_ELASTIX_DIR')];
if isfield(cache, tool) && strcmp(cache.(tool).key, key) && isfile(cache.(tool).info.exe)
    cmd  = cache.(tool).cmd;
    info = cache.(tool).info;
    return
end

exename = tool;
if ispc
    exename = [tool '.exe'];
end
release = elastixRelease();
root    = fullfile(lightsuiteHome(), 'elastix');
envdir  = getenv('LIGHTSUITE_ELASTIX_DIR');
if ~isempty(envdir)
    hits   = dir(fullfile(envdir, '**', exename));
    source = 'environment';
else
    % tested version first, then the others from new to old
    hits   = [dir(fullfile(root, release.version, '**', exename)); ...
              flipud(dir(fullfile(root, '*', '**', exename)))];
    source = 'lightsuite';
end
if ~isempty(hits)
    exe = fullfile(hits(1).folder, hits(1).name);
elseif ~isempty(envdir)
    error('elastixBinary:notFound', '%s was not found in LIGHTSUITE_ELASTIX_DIR (%s).', exename, envdir);
else
    if ispc
        [status, out] = system(['where ' exename]);
    else
        [status, out] = system(['command -v ' exename]);
    end
    found = splitlines(strtrim(out));
    if status ~= 0 || ~isfile(found{1})
        error('elastixBinary:notFound', ...
            'The %s program was not found. Run setupLightSuite to download elastix into %s.', tool, root);
    end
    exe    = found{1};
    source = 'path';
end

cmd = ['"' exe '"'];
libdir = fullfile(fileparts(fileparts(exe)), 'lib');
if ~ispc && isfolder(libdir)
    % MATLAB puts its own libraries first; those shipped with elastix must win
    if ismac
        cmd = sprintf('DYLD_LIBRARY_PATH="%s" %s', libdir, cmd);
    else
        cmd = sprintf('LD_LIBRARY_PATH="%s" %s', libdir, cmd);
    end
end

[status, out] = system([cmd ' --version']);
version = regexp(out, 'version:?\s*([\d\.]+)', 'tokens', 'once');
if status ~= 0 || isempty(version)
    error('elastixBinary:cannotRun', '%s was found but does not run:\n%s', exe, out);
end
if strcmp(source, 'path')
    warning('elastixBinary:systemPath', ...
        ['Using %s %s from the system PATH (%s). LightSuite is tested with elastix %s: ' ...
         'run setupLightSuite to install it.'], tool, version{1}, exe, release.version);
end
info = struct('exe', exe, 'version', version{1}, 'source', source);
cache.(tool) = struct('key', key, 'cmd', cmd, 'info', info);
end
