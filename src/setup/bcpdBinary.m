function exe = bcpdBinary()
%BCPDBINARY Full path of the BCPD (Bayesian coherent point drift) program.
%
%   EXE = BCPDBINARY() returns the program used for point-cloud registration.
%   On Windows it is bcpd.exe, downloaded by setupLightSuite (or found on the
%   MATLAB path). On Linux and macOS no binary is distributed: build it from
%   https://github.com/ohirose/bcpd and put the resulting file "bcpd" in the
%   folder <.lightsuite>/bcpd, on the MATLAB path or on the system PATH.
%
%   See also SETUPLIGHTSUITE, LIGHTSUITEHOME, PCREGISTERBCPD.

if ispc
    exe = lightsuiteAtlasFile('bcpd.exe');
    return
end
exe = lightsuiteHome('bcpd', 'bcpd');
if isfile(exe)
    return
end
exe = which('bcpd');
if ~isempty(exe)
    return
end
[status, out] = system('command -v bcpd');
if status == 0 && isfile(strtrim(out))
    exe = strtrim(out);
    return
end
error('bcpdBinary:notFound', ...
    ['The bcpd program was not found. Build it from https://github.com/ohirose/bcpd ' ...
     'and copy the file "bcpd" to %s.'], lightsuiteHome('bcpd'));
end
