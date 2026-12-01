function folder = lightsuiteHome(varargin)
%LIGHTSUITEHOME Folder that holds everything LightSuite downloads.
%
%   FOLDER = LIGHTSUITEHOME() returns <user home>/.lightsuite, where
%   setupLightSuite puts the elastix binaries and the atlases. Set the
%   environment variable LIGHTSUITE_HOME to use another folder (for example
%   a drive with more space); do that before running setupLightSuite, e.g.
%   with setenv('LIGHTSUITE_HOME', 'D:\lightsuite_data') in startup.m.
%
%   FOLDER = LIGHTSUITEHOME('atlases', 'allen') returns a subfolder path
%   (the folder is not created).
%
%   See also SETUPLIGHTSUITE, LIGHTSUITEATLASFILE, ELASTIXBINARY.

folder = getenv('LIGHTSUITE_HOME');
if isempty(folder)
    if ispc
        userhome = getenv('USERPROFILE');
    else
        userhome = getenv('HOME');
    end
    if isempty(userhome)
        userhome = char(java.lang.System.getProperty('user.home'));
    end
    folder = fullfile(userhome, '.lightsuite');
end
if nargin > 0
    folder = fullfile(folder, varargin{:});
end
end
