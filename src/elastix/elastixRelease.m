function release = elastixRelease()
%ELASTIXRELEASE The elastix release LightSuite is tested with and downloads.
%
%   RELEASE = ELASTIXRELEASE() returns a struct with the fields
%     version   version for this computer (see below)
%     tested    the version LightSuite is tested with
%     url       download address of the archive for this computer
%     bytes     size of the archive
%     sha256    checksum of the archive ('' if not published)
%
%   Windows, Linux (x86-64, glibc 2.35 or newer, e.g. Ubuntu 22.04) and Apple
%   silicon Macs get elastix 5.3.1. Intel Macs get 5.2.0, the last release
%   built for them.
%
%   This is the single place to edit to move LightSuite to another elastix
%   version; setupLightSuite then installs it next to the old one.
%
%   See also SETUPLIGHTSUITE, ELASTIXBINARY.

base    = 'https://github.com/SuperElastix/elastix/releases/download/';
release = struct('version', '5.3.1', 'tested', '5.3.1', 'url', '', 'bytes', 0, 'sha256', '');
arch    = computer('arch');
switch arch
    case 'win64'
        release.url    = [base '5.3.1/elastix-5.3.1-windows.zip'];
        release.bytes  = 19145595;
        release.sha256 = '746fb1b37d6b713a132b0149fcc3b24e06fd20e9d2ea0fe2d9aa9fa7f4e35dad';
    case 'glnxa64'
        release.url    = [base '5.3.1/elastix-5.3.1-ubuntu.zip'];
        release.bytes  = 51339372;
        release.sha256 = '3ca363cc4fb69a2c27c7639263f72a3cc383573fea1c04dc57b9ab72e8648876';
    case 'maca64'
        release.url    = [base '5.3.1/elastix-5.3.1-macos.zip'];
        release.bytes  = 37716966;
        release.sha256 = '40fea68d85136535744e55ce235e26da0739d3a0b1a73e0a0c312e9f5c54a137';
    case 'maci64'
        release.version = '5.2.0';
        release.url     = [base '5.2.0/elastix-5.2.0-mac.zip'];
        release.bytes   = 31712898;
        release.sha256  = '3b2923fd7a61e943648479c2db98c99a0d1ef1c06fa5800c65bb5bcac227810c';
end
end
