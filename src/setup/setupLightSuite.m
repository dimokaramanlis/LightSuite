function report = setupLightSuite(varargin)
%SETUPLIGHTSUITE Download what LightSuite needs into the .lightsuite folder.
%
%   SETUPLIGHTSUITE() creates <user home>/.lightsuite (see LIGHTSUITEHOME) and
%   fills it with
%     elastix/<version>/   the elastix and transformix programs
%     atlases/             the Allen mouse brain atlas (CCF 2020, 10 um) and
%                          the spinal cord atlas (Fiederling et al. 2021)
%     bcpd/                the BCPD point-cloud registration program (Windows)
%   and then checks the installation. Nothing has to be added to the system
%   PATH or to the MATLAB path. Files that are already there are kept, so the
%   function can be run again at any time, for example after an update of
%   LightSuite or an interrupted download.
%
%   Atlas files that are already on the MATLAB path (installations made
%   before this function existed) are copied instead of downloaded.
%
%   Name/value options
%     'components'  What to install: 'default' (elastix, allen, cord, bcpd),
%                   'all' (also the cortical flatmap files, 0.6 GB), or a
%                   cell array of names from {'elastix', 'allen', 'cord',
%                   'bcpd', 'flatmap'}.
%     'force'       true to download again what is already there.
%     'copylocal'   false to always download instead of copying files found
%                   on the MATLAB path (default true).
%     'check'       false to skip the final installation check.
%
%   To keep the data somewhere else (it takes about 0.8 GB), set the
%   environment variable LIGHTSUITE_HOME before calling, for example in
%   startup.m: setenv('LIGHTSUITE_HOME', 'D:\lightsuite_data').
%
%   REPORT = SETUPLIGHTSUITE(...) returns a table with one row per file.
%
%   See also CHECK_LIGHTSUITE_INSTALLATION, LIGHTSUITEHOME, ELASTIXBINARY,
%   LIGHTSUITEATLASFILE, UPDATELIGHTSUITE.

p = inputParser;
p.addParameter('components', 'default');
p.addParameter('force', false);
p.addParameter('copylocal', true);
p.addParameter('check', true);
p.parse(varargin{:});
opts = p.Results;

resources = lightsuiteResources();
allnames  = [{'elastix'}, {resources.name}];
wanted    = cellstr(opts.components);
if isequal(wanted, {'default'})
    wanted = [{'elastix'}, {resources([resources.default]).name}];
elseif isequal(wanted, {'all'})
    wanted = allnames;
end
unknown = setdiff(wanted, allnames);
if ~isempty(unknown)
    error('setupLightSuite:unknownComponent', 'Unknown component "%s". Choose from: %s.', ...
        unknown{1}, strjoin(allnames, ', '));
end

home = lightsuiteHome();
bar  = repmat('=', 1, 60);
fprintf('\n%s\nSetting up LightSuite in %s\n%s\n', bar, home, bar);
platforms = {'linux', 'mac', 'win'};
platform  = platforms{1 + ismac + 2 * ispc};

rows = cell(0, 3);   % component, file, status
if ismember('elastix', wanted)
    rows(end+1, :) = {'elastix', 'elastix / transformix', installElastix(home, opts.force)};
end
for res = resources(ismember({resources.name}, wanted))
    fprintf('\n%s\n', res.title);
    if ~ismember(platform, res.platforms)
        status = {'not available for this operating system'};
        files  = {''};
    else
        status = installFiles(res, fullfile(home, res.folder), opts);
        files  = {res.files.name};
    end
    for ii = 1:numel(files)
        fprintf('  %s: %s\n', files{ii}, status{ii});
        rows(end+1, :) = {res.name, files{ii}, status{ii}}; %#ok<AGROW>
    end
end

report = cell2table(rows, 'VariableNames', {'component', 'file', 'status'});
failed = startsWith(report.status, 'FAILED');
fprintf('\n%s\n', bar);
if any(failed)
    fprintf('%d item(s) could not be installed (marked FAILED above).\n', nnz(failed));
    fprintf('Run setupLightSuite again to retry; finished items are kept.\n%s\n', bar);
else
    fprintf('Everything is in place.\n%s\n', bar);
    if opts.check
        check_lightsuite_installation;
    end
end
if nargout == 0
    clear report
end
end

%==========================================================================
function status = installElastix(home, force)
release = elastixRelease();
target  = fullfile(home, 'elastix', release.version);
fprintf('\nelastix %s\n', release.version);
status  = 'already installed';
try
    if isempty(release.url)
        error('setupLightSuite:noElastix', 'no elastix download for this computer (%s)', computer('arch'));
    end
    if force || isempty(dir(fullfile(target, '**', 'elastix*')))
        archive = [tempname '.zip'];
        cleanup = onCleanup(@() delete(archive));
        fprintf('  downloading %s (%.0f MB)...\n', release.url, release.bytes / 1e6);
        download(release.url, archive, release.bytes);
        % a program is going to be run: make sure it is the published one
        md   = java.security.MessageDigest.getInstance('SHA-256');
        fid  = fopen(archive, 'r');
        md.update(fread(fid, Inf, '*uint8'));
        fclose(fid);
        hash = reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []);
        if ~strcmpi(hash, release.sha256)
            error('setupLightSuite:checksum', 'the downloaded archive is corrupted (checksum mismatch)');
        end
        if isfolder(target)
            rmdir(target, 's');
        end
        unzip(archive, target);
        if ~ispc
            system(sprintf('chmod -R u+x "%s"', target));   % unzip may drop the executable flag
        end
        if ismac
            system(sprintf('xattr -dr com.apple.quarantine "%s" 2>/dev/null', target));
        end
        status = 'installed';
    end
    % it has to run, not just exist
    elastixBinary('reset');
    [~, info] = elastixBinary('elastix');
    elastixBinary('transformix');
    fprintf('  %s: elastix %s in %s\n', status, info.version, fileparts(info.exe));
catch err
    status = ['FAILED: ' err.message];
    fprintf('  %s\n', status);
    if ispc
        fprintf(['  If elastix does not start, install the Microsoft Visual C++ ' ...
                 'redistributable (x64): https://aka.ms/vs/17/release/vc_redist.x64.exe\n']);
    end
end
end

%==========================================================================
function status = installFiles(res, folder, opts)
% Status of every file of a component after copying / downloading what is missing.
[~, ~]  = mkdir(folder);
targets = fullfile(folder, {res.files.name});
status  = repmat({'already installed'}, 1, numel(targets));
archive = '';
for ii = 1:numel(targets)
    file = res.files(ii);
    if ~opts.force && hasSize(targets{ii}, file.bytes)
        continue
    end
    try
        onpath = which(file.name);
        if opts.copylocal && ~strcmpi(onpath, targets{ii}) && hasSize(onpath, file.bytes)
            % file of an older installation on the MATLAB path
            copyfile(onpath, targets{ii});
            status{ii} = 'copied from the MATLAB path';
        elseif isempty(res.archive.url)
            fprintf('  downloading %s (%.1f MB)...\n', file.name, file.bytes / 1e6);
            download(file.url, targets{ii}, file.bytes);
            status{ii} = 'installed';
        else
            if isempty(archive)   % one archive for all files, fetched once
                archive = tempname;
                cleanup = onCleanup(@() rmdir(archive, 's'));
                fprintf('  downloading %s (%.0f MB)...\n', res.archive.url, res.archive.bytes / 1e6);
                download(res.archive.url, [archive '.zip'], res.archive.bytes);
                unzip([archive '.zip'], archive);
                delete([archive '.zip']);
            end
            copyfile(fullfile(archive, res.archive.strip, file.name), targets{ii});
            status{ii} = 'installed';
        end
        assert(hasSize(targets{ii}, file.bytes), 'setupLightSuite:size', 'unexpected file size');
    catch err
        status{ii} = ['FAILED: ' err.message];
    end
end
end

%==========================================================================
function download(url, target, expectedbytes)
% Download under a temporary name, so that an interrupted download never
% looks like a finished file.
partial = [target '.part'];
websave(partial, url, weboptions('Timeout', 120));
if ~hasSize(partial, expectedbytes)
    delete(partial);
    error('setupLightSuite:incompleteDownload', 'incomplete download of %s', url);
end
movefile(partial, target, 'f');
end

function tf = hasSize(fpath, expectedbytes)
info = dir(fpath);
tf   = ~isempty(fpath) && isscalar(info) && info.bytes == expectedbytes;
end
