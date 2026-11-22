function [status, out, cmd] = elastixRun(tool, args, libdir)
%ELASTIXRUN Run elastix or transformix with the given command-line arguments.
%
%   [STATUS, OUT, CMD] = ELASTIXRUN('elastix', ARGS) runs the executable found
%   by ELASTIXBINARY with the argument string ARGS and returns the exit
%   status, the console output and the command that was run.
%
%   ELASTIXRUN(EXEPATH, ARGS, LIBDIR) runs a given executable; LIBDIR is the
%   folder of its shared libraries (Linux / macOS, may be empty).
%
%   The executable is always called by its full path, so the system PATH and
%   other elastix installations do not matter.
%
%   See also ELASTIXBINARY, ELASTIXREGISTER, ELASTIXTRANSFORM.

if any(strcmp(tool, {'elastix', 'transformix'}))
    [exe, info] = elastixBinary(tool);
    libdir      = info.libdir;
else
    exe = tool;
    if nargin < 3
        libdir = '';
    end
end

cmd = sprintf('"%s" %s', exe, args);
if ~ispc
    if ~isempty(libdir)
        % MATLAB puts its own libraries first; the ones of elastix must win
        if ismac
            envname = 'DYLD_LIBRARY_PATH';
        else
            envname = 'LD_LIBRARY_PATH';
        end
        cmd = sprintf('%s="%s" %s', envname, libdir, cmd);
    end
end
[status, out] = system(cmd);
end
