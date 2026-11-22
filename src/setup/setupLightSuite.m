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
p.addParameter('components', 'default', @(x) ischar(x) || isstring(x) || iscellstr(x));
p.addParameter('force', false, @(x) islogical(x) || isnumeric(x));
p.addParameter('copylocal', true, @(x) islogical(x) || isnumeric(x));
p.addParameter('check', true, @(x) islogical(x) || isnumeric(x));
p.parse(varargin{:});
opts = p.Results;

resources = lightsuiteResources();
allnames  = [{'elastix'}, {resources.name}];
wanted    = cellstr(opts.components);
if isscalar(wanted) && strcmp(wanted{1}, 'default')
    wanted = [{'elastix'}, {resources([resources.default]).name}];
elseif isscalar(wanted) && strcmp(wanted{1}, 'all')
    wanted = allnames;
end
unknown = setdiff(wanted, allnames);
if ~isempty(unknown)
    error('setupLightSuite:unknownComponent', 'Unknown component "%s". Choose from: %s.', ...
        unknown{1}, strjoin(allnames, ', '));
end

home = lightsuiteHome();
ensureFolder(home);
bar = repmat('=', 1, 60);
fprintf('\n%s\nSetting up LightSuite in %s\n%s\n', bar, home, bar);

rows = cell(0, 3);   % component, file, status

%--------------------------------------------------------------------------
% elastix
if ismember('elastix', wanted)
    rows(end+1, :) = {'elastix', 'elastix / transformix', installElastix(home, opts.force)};
end

%--------------------------------------------------------------------------
% atlases and other files
if ispc
    platform = 'win';
elseif ismac
    platform = 'mac';
else
    platform = 'linux';
end
for ires = 1:numel(resources)
    res = resources(ires);
    if ~ismember(res.name, wanted)
        continue
    end
    fprintf('\n%s\n', res.title);
    if ~ismember(platform, res.platforms)
        fprintf('  not available for this operating system, skipped.\n');
        rows(end+1, :) = {res.name, '', 'not available for this operating system'}; %#ok<AGROW>
        continue
    end
    folder = fullfile(home, res.folder);
    ensureFolder(folder);
    status = installFiles(res, folder, opts);
    rows   = [rows; [repmat({res.name}, numel(status), 1), {res.files.name}', status(:)]]; %#ok<AGROW>
end

report = cell2table(rows, 'VariableNames', {'component', 'file', 'status'});
failed = startsWith(report.status, 'FAILED');
fprintf('\n%s\n', bar);
if any(failed)
    fprintf('%d item(s) could not be installed:\n', nnz(failed));
    for ii = find(failed)'
        fprintf('  %s %s: %s\n', report.component{ii}, report.file{ii}, report.status{ii});
    end
    fprintf('Run setupLightSuite again to retry; finished items are kept.\n');
else
    fprintf('Everything is in place.\n');
end
fprintf('%s\n', bar);

if opts.check && ~any(failed)
    check_lightsuite_installation;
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
if isempty(release.url)
    status = sprintf('FAILED: no elastix download for this computer (%s)', computer('arch'));
    fprintf('  %s\n', status);
    return
end
if ispc
    exename = 'elastix.exe';
else
    exename = 'elastix';
end
if ~force && ~isempty(dir(fullfile(target, '**', exename)))
    status = 'already installed';
else
    try
        archive = [tempname '.zip'];
        cleanup = onCleanup(@() deleteIfThere(archive));
        fprintf('  downloading %s (%.0f MB)...\n', release.url, release.bytes / 1e6);
        download(release.url, archive, release.bytes);
        if ~isempty(release.sha256) && ~strcmpi(sha256(archive), release.sha256)
            error('setupLightSuite:checksum', 'the downloaded archive is corrupted (checksum mismatch)');
        end
        if isfolder(target)
            rmdir(target, 's');
        end
        ensureFolder(target);
        unzip(archive, target);
        if ~ispc
            % unzip does not always keep the executable flag
            system(sprintf('chmod -R u+x "%s"', target));
        end
        if ismac
            % downloaded programs are quarantined by macOS
            system(sprintf('xattr -dr com.apple.quarantine "%s" 2>/dev/null', target));
        end
        status = 'installed';
    catch err
        status = ['FAILED: ' err.message];
        fprintf('  %s\n', status);
        return
    end
end
% it has to run, not just exist
elastixBinary('reset');
try
    [exe, info] = elastixBinary('elastix');
    elastixBinary('transformix');
    if ~startsWith(exe, target)
        fprintf(['  note: %s is used instead of the copy in %s (the environment ' ...
                 'variable LIGHTSUITE_ELASTIX_DIR is set).\n'], exe, target);
    end
    fprintf('  %s: elastix %s in %s\n', status, info.version, fileparts(exe));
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
nfiles  = numel(res.files);
status  = repmat({''}, 1, nfiles);
present = false(1, nfiles);
for ii = 1:nfiles
    present(ii) = hasFile(fullfile(folder, res.files(ii).name), res.files(ii).bytes);
end
if opts.force
    present(:) = false;
end
status(present) = {'already installed'};

% files of older installations on the MATLAB path are copied
if opts.copylocal
    for ii = find(~present)
        onpath = which(res.files(ii).name);
        target = fullfile(folder, res.files(ii).name);
        if ~isempty(onpath) && ~strcmpi(onpath, target) && hasFile(onpath, res.files(ii).bytes)
            fprintf('  %s: copying from %s\n', res.files(ii).name, fileparts(onpath));
            [ok, msg] = copyfile(onpath, target);
            if ok
                present(ii) = true;
                status{ii}  = 'copied from the MATLAB path';
            else
                fprintf('    could not copy (%s), downloading instead\n', msg);
            end
        end
    end
end

if ~isempty(res.archive.url) && any(~present)
    % one archive for all files
    try
        archive = [tempname '.zip'];
        staging = tempname;
        cleanup = onCleanup(@() deleteIfThere(archive, staging));
        fprintf('  downloading %s (%.0f MB)...\n', res.archive.url, res.archive.bytes / 1e6);
        download(res.archive.url, archive, res.archive.bytes);
        unzip(archive, staging);
        source = fullfile(staging, res.archive.strip);
        if ~isfolder(source)
            error('setupLightSuite:archiveLayout', 'the archive does not contain the folder %s', res.archive.strip);
        end
        % only the files LightSuite reads are kept
        for ii = find(~present)
            if isfile(fullfile(source, res.files(ii).name))
                copyfile(fullfile(source, res.files(ii).name), folder);
            end
            if hasFile(fullfile(folder, res.files(ii).name), res.files(ii).bytes)
                status{ii} = 'installed';
            else
                status{ii} = 'FAILED: missing or incomplete in the downloaded archive';
            end
        end
    catch err
        status(~present) = {['FAILED: ' err.message]};
    end
else
    for ii = find(~present)
        file = res.files(ii);
        try
            fprintf('  %s: downloading (%.1f MB)...\n', file.name, file.bytes / 1e6);
            download(file.url, fullfile(folder, file.name), file.bytes);
            status{ii} = 'installed';
        catch err
            status{ii} = ['FAILED: ' err.message];
        end
    end
end
for ii = 1:nfiles
    if ~startsWith(status{ii}, 'copied')
        fprintf('  %s: %s\n', res.files(ii).name, status{ii});
    end
end
end

%==========================================================================
function download(url, target, expectedbytes)
% Download to a temporary name first, so that an interrupted download never
% looks like a finished file.
partial = [target '.part'];
cleanup = onCleanup(@() deleteIfThere(partial));
websave(partial, url, weboptions('Timeout', 120));
info = dir(partial);
if isempty(info) || (expectedbytes > 0 && info.bytes ~= expectedbytes)
    error('setupLightSuite:incompleteDownload', ...
        'incomplete download of %s (%d of %d bytes)', url, sum([info.bytes]), expectedbytes);
end
[ok, msg] = movefile(partial, target, 'f');
if ~ok
    error('setupLightSuite:cannotWrite', 'cannot write %s: %s', target, msg);
end
end

function tf = hasFile(fpath, expectedbytes)
info = dir(fpath);
tf   = isscalar(info) && ~info.isdir && (expectedbytes == 0 || info.bytes == expectedbytes);
end

function ensureFolder(folder)
if ~isfolder(folder)
    [ok, msg] = mkdir(folder);
    if ~ok
        error('setupLightSuite:cannotCreateFolder', 'Cannot create %s: %s', folder, msg);
    end
end
end

function deleteIfThere(varargin)
for ii = 1:nargin
    if isfile(varargin{ii})
        delete(varargin{ii});
    elseif isfolder(varargin{ii})
        rmdir(varargin{ii}, 's');
    end
end
end

function hash = sha256(fpath)
md  = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(fpath, 'r');
closefile = onCleanup(@() fclose(fid));
while true
    chunk = fread(fid, 2^22, '*uint8');
    if isempty(chunk)
        break
    end
    md.update(chunk);
end
hash = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end
