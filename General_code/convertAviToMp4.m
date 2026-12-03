function summary = convertAviToMp4(rootPath, varargin)
%CONVERTAVITOMP4 Convert every .avi video under a folder (and its sub folders) to .mp4.
%
%   convertAviToMp4(rootPath) searches rootPath and all of its sub folders
%   for .avi files and converts each one to an H.264 .mp4. Each .mp4 is
%   saved next to its .avi (same folder, same name). The .avi files are
%   never changed or deleted.
%
%   While it runs it prints:
%     - at the start: how many videos were found and in which folders
%     - during each video: percent done and estimated time left
%     - after each video: overall progress and estimated time left
%     - at the end: how many videos were converted, skipped and failed
%
%   summary = convertAviToMp4(...) also returns a table with one row per
%   .avi file: Input, Output, Status ('converted', 'skipped' or 'failed'),
%   Message and Seconds.
%
%   Options (name-value pairs):
%     'Overwrite'  false (default) skips videos that already have an .mp4
%                  next to them. true converts them again and replaces it.
%     'Method'     'auto' (default) uses FFmpeg when it can find it, and
%                  MATLAB's VideoReader/VideoWriter otherwise.
%                  'ffmpeg' uses FFmpeg only (error if it is not found).
%                  'matlab' uses VideoReader/VideoWriter only. It needs no
%                  extra software but is much slower, drops any audio
%                  track, and cannot write .mp4 on Linux.
%     'FFmpegPath' Full path to the ffmpeg executable, if it is not on the
%                  system path or in a usual install folder.
%     'CRF'        FFmpeg quality, 0-51. Lower means better quality and a
%                  bigger file. Default 18 (visually lossless); 0 is lossless.
%
%   Examples:
%     convertAviToMp4('/Volumes/Data/Recordings')
%     convertAviToMp4('D:\Recordings', 'Overwrite', true)
%     s = convertAviToMp4(pwd, 'Method', 'matlab');
%
%   FFmpeg is recommended: it is much faster than VideoWriter and keeps the
%   exact frame rate. Install it with "brew install ffmpeg" (macOS),
%   "sudo apt install ffmpeg" (Linux), or from https://ffmpeg.org (Windows).
%
%   Requires MATLAB R2016b or newer.

%% Parse inputs
p = inputParser;
p.FunctionName = 'convertAviToMp4';
addRequired(p, 'rootPath', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'Overwrite', false, @(x) isscalar(x) && (islogical(x) || isnumeric(x)));
addParameter(p, 'Method', 'auto', @(x) any(strcmpi(char(x), {'auto', 'ffmpeg', 'matlab'})));
addParameter(p, 'FFmpegPath', '', @(x) ischar(x) || (isstring(x) && isscalar(x)));
addParameter(p, 'CRF', 18, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 51);
parse(p, rootPath, varargin{:});

rootPath   = char(p.Results.rootPath);
overwrite  = logical(p.Results.Overwrite);
method     = lower(char(p.Results.Method));
crf        = p.Results.CRF;

if exist(rootPath, 'dir') ~= 7
    error('convertAviToMp4:folderNotFound', 'Folder not found: %s', rootPath);
end

%% Choose conversion method
ffmpegExe = '';
if ~strcmp(method, 'matlab')
    ffmpegExe = findFFmpeg(char(p.Results.FFmpegPath));
    if ~isempty(ffmpegExe)
        method = 'ffmpeg';
    elseif strcmp(method, 'ffmpeg')
        error('convertAviToMp4:ffmpegNotFound', ...
            ['FFmpeg was not found. Install it, pass its location with ' ...
             '''FFmpegPath'', or use ''Method'', ''matlab''.']);
    else
        method = 'matlab';
    end
end
if strcmp(method, 'matlab') && ~canWriteMpeg4()
    error('convertAviToMp4:noMpeg4Writer', ...
        ['MATLAB''s VideoWriter cannot write .mp4 on this computer (it never ' ...
         'can on Linux). Install FFmpeg, or pass its location with ''FFmpegPath''.']);
end

%% Find the AVI files
files = findAviFiles(rootPath);
nFiles = numel(files);

fprintf('\n=== AVI -> MP4 conversion ===\n');
fprintf('Root folder : %s\n', rootPath);
if strcmp(method, 'ffmpeg')
    fprintf('Method      : FFmpeg, H.264 (CRF %g)  [%s]\n', crf, ffmpegExe);
else
    fprintf('Method      : MATLAB VideoReader/VideoWriter (MPEG-4). Install FFmpeg for much faster conversion.\n');
end
fprintf('The original .avi files are not changed or deleted.\n\n');

if nFiles == 0
    fprintf('No .avi files found under %s\n', rootPath);
    if nargout > 0
        summary = cell2table(cell(0, 5), 'VariableNames', ...
            {'Input', 'Output', 'Status', 'Message', 'Seconds'});
    end
    return
end

willConvert = overwrite | ~[files.mp4Exists];
folders = unique({files.folder});   % files are already sorted by folder

fprintf('Found %d AVI video(s), %s total, in %d folder(s):\n', ...
    nFiles, formatBytes(sum([files.bytes])), numel(folders));
for i = 1:numel(folders)
    inFolder = find(strcmp({files.folder}, folders{i}));
    fprintf('  %s  (%d video(s))\n', folders{i}, numel(inFolder));
    for k = inFolder
        note = '';
        if files(k).mp4Exists
            if overwrite
                note = '   [mp4 exists - will overwrite]';
            else
                note = '   [mp4 exists - will skip]';
            end
        end
        fprintf('      %-40s %10s%s\n', files(k).name, formatBytes(files(k).bytes), note);
    end
end
fprintf('\n%d video(s) to convert, %d to skip.\n\n', nnz(willConvert), nnz(~willConvert));

%% Convert
results = repmat(struct('Input', '', 'Output', '', 'Status', '', ...
    'Message', '', 'Seconds', 0), nFiles, 1);
bytesToDo = sum([files(willConvert).bytes]);
bytesDone = 0;
nConverted = 0;
nSkipped = 0;
nFailed = 0;
tAll = tic;

for k = 1:nFiles
    f = files(k);
    results(k).Input = f.aviPath;
    results(k).Output = f.mp4Path;

    fprintf('[%d/%d] %s\n', k, nFiles, f.aviPath);

    if ~willConvert(k)
        fprintf('       Skipped: %s already exists.\n\n', f.mp4Path);
        results(k).Status = 'skipped';
        results(k).Message = 'mp4 already exists';
        nSkipped = nSkipped + 1;
        continue
    end

    fprintf('       -> %s  (avi is %s)\n', f.mp4Path, formatBytes(f.bytes));
    refreshCommandWindow();
    tFile = tic;
    try
        if strcmp(method, 'ffmpeg')
            convertWithFFmpeg(ffmpegExe, f.aviPath, f.mp4Path, crf);
        else
            convertWithMatlab(f.aviPath, f.mp4Path);
        end
        secs = toc(tFile);
        out = dir(f.mp4Path);
        fprintf('       Done in %s. mp4 is %s (%.0f%% of the avi size).\n', ...
            formatDuration(secs), formatBytes(out.bytes), 100 * out.bytes / max(f.bytes, 1));
        results(k).Status = 'converted';
        nConverted = nConverted + 1;
    catch err
        secs = toc(tFile);
        fprintf(2, '       FAILED after %s: %s\n', formatDuration(secs), err.message);
        results(k).Status = 'failed';
        results(k).Message = err.message;
        nFailed = nFailed + 1;
    end
    results(k).Seconds = secs;

    bytesDone = bytesDone + f.bytes;
    elapsed = toc(tAll);
    if bytesDone > 0
        remaining = elapsed / bytesDone * (bytesToDo - bytesDone);
    else
        remaining = NaN;
    end
    fprintf('       Overall: %d/%d videos, %s of %s, %s elapsed, ~%s left\n\n', ...
        k, nFiles, formatBytes(bytesDone), formatBytes(bytesToDo), ...
        formatDuration(elapsed), formatDuration(remaining));
    refreshCommandWindow();
end

%% Summary
fprintf('=== Finished in %s: %d converted, %d skipped, %d failed ===\n', ...
    formatDuration(toc(tAll)), nConverted, nSkipped, nFailed);
if nFailed > 0
    fprintf(2, 'Failed videos:\n');
    for k = find(strcmp({results.Status}, 'failed'))
        fprintf(2, '  %s\n      %s\n', results(k).Input, results(k).Message);
    end
end
fprintf('\n');

if nargout > 0
    summary = table({results.Input}', {results.Output}', {results.Status}', ...
        {results.Message}', [results.Seconds]', ...
        'VariableNames', {'Input', 'Output', 'Status', 'Message', 'Seconds'});
end
end


%% ------------------------------------------------------------------------
%  Finding files
%  ------------------------------------------------------------------------

function files = findAviFiles(rootPath)
% Recursively list .avi files (any letter case). Skips macOS "._" metadata files.
listing = dir(fullfile(rootPath, '**', '*'));
listing = listing(~[listing.isdir]);

files = struct('aviPath', {}, 'folder', {}, 'name', {}, 'bytes', {}, ...
    'mp4Path', {}, 'mp4Exists', {});
for k = 1:numel(listing)
    name = listing(k).name;
    if isempty(regexpi(name, '\.avi$', 'once')) || strncmp(name, '._', 2)
        continue
    end
    [~, base] = fileparts(name);
    folder = listing(k).folder;
    mp4Path = fullfile(folder, [base '.mp4']);
    files(end + 1) = struct('aviPath', fullfile(folder, name), 'folder', folder, ...
        'name', name, 'bytes', listing(k).bytes, 'mp4Path', mp4Path, ...
        'mp4Exists', exist(mp4Path, 'file') == 2); %#ok<AGROW>
end

if isempty(files)
    return
end

% Sort by folder, then by file name.
keys = cellfun(@(fo, n) [fo char(0) n], {files.folder}, {files.name}, 'UniformOutput', false);
[~, order] = sort(keys);
files = files(order);

% Two files such as "a.avi" and "a.AVI" in one folder (possible on Linux)
% would both be written to "a.mp4". Keep the first and skip the others.
[~, firstIdx] = unique({files.mp4Path}, 'first');
isDuplicate = true(size(files));
isDuplicate(firstIdx) = false;
for k = find(isDuplicate)
    warning('convertAviToMp4:duplicateName', ...
        'Skipping %s: another .avi in the same folder would also be saved as %s', ...
        files(k).aviPath, files(k).mp4Path);
end
files = files(~isDuplicate);
end


function ok = canWriteMpeg4()
% VideoWriter's MPEG-4 profile exists on Windows and macOS, but not Linux.
try
    profiles = VideoWriter.getProfiles();
    ok = any(strcmp({profiles.Name}, 'MPEG-4'));
catch
    ok = ~isunix || ismac;
end
end


function exe = findFFmpeg(userPath)
% Return the path of the ffmpeg executable, or '' if it cannot be found.
exe = '';
if ~isempty(userPath)
    if exist(userPath, 'file') == 2
        exe = userPath;
        return
    end
    error('convertAviToMp4:ffmpegNotFound', 'FFmpegPath is not a file: %s', userPath);
end

% MATLAB started from the Dock/Start menu often has a shorter PATH than a
% terminal, so also try the usual install folders.
if ispc
    [status, out] = system('where ffmpeg');
else
    [status, out] = system('which ffmpeg');
end
if status == 0
    lines = regexp(strtrim(out), '\r?\n', 'split');
    candidate = strtrim(lines{1});
    if exist(candidate, 'file') == 2
        exe = candidate;
        return
    end
end

candidates = {'/opt/homebrew/bin/ffmpeg', '/usr/local/bin/ffmpeg', ...
    '/usr/bin/ffmpeg', '/snap/bin/ffmpeg', 'C:\ffmpeg\bin\ffmpeg.exe'};
for i = 1:numel(candidates)
    if exist(candidates{i}, 'file') == 2
        exe = candidates{i};
        return
    end
end
end


%% ------------------------------------------------------------------------
%  FFmpeg conversion
%  ------------------------------------------------------------------------

function convertWithFFmpeg(ffmpegExe, inPath, outPath, crf)
% Convert with FFmpeg into a temporary file, then rename it to outPath.
% The temporary file is removed if the conversion fails or is interrupted.
tmpPath = temporaryOutputPath(outPath);
logPath = [tmpPath '.log'];
progressPath = [tmpPath '.progress'];
cleanup = onCleanup(@() deleteIfExists({tmpPath, logPath, progressPath})); %#ok<NASGU>

% The "file:" prefix makes FFmpeg treat every path as a plain file, even
% if the name contains a colon.
args = {ffmpegExe, '-hide_banner', '-nostdin', '-nostats', '-y', ...
    '-i', ['file:' inPath], ...
    '-map', '0:v:0', '-map', '0:a?', ...
    '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', ...   % H.264 needs even width/height
    '-c:v', 'libx264', '-preset', 'medium', '-crf', num2str(crf), ...
    '-pix_fmt', 'yuv420p', ...                     % plays everywhere
    '-c:a', 'aac', ...
    '-progress', ['file:' progressPath], ...
    '-f', 'mp4', ['file:' tmpPath]};

if usejava('jvm')
    runFFmpegWithProgress(args, logPath, progressPath);
else
    % Without Java we cannot watch FFmpeg while it runs, so just wait for it.
    fprintf('       (Java is off, so progress inside each video is not shown)\n');
    quoted = cellfun(@quoteShellArg, args, 'UniformOutput', false);
    cmd = [strjoin(quoted, ' ') ' > ' quoteShellArg(logPath) ' 2>&1'];
    if ispc
        cmd = ['"' cmd '"'];   % cmd.exe strips one pair of outer quotes
    else
        % Don't let FFmpeg load MATLAB's own copies of system libraries.
        cmd = ['env -u LD_LIBRARY_PATH -u DYLD_LIBRARY_PATH ' cmd];
    end
    status = system(cmd);
    if status ~= 0
        error('convertAviToMp4:ffmpegFailed', 'FFmpeg exited with code %d: %s', ...
            status, logTail(logPath));
    end
end

if exist(tmpPath, 'file') ~= 2
    error('convertAviToMp4:noOutput', 'FFmpeg finished but wrote no file. %s', logTail(logPath));
end
movefile(tmpPath, outPath, 'f');
end


function runFFmpegWithProgress(args, logPath, progressPath)
% Start FFmpeg as a separate process and print its progress until it ends.
jargs = javaArray('java.lang.String', numel(args));
for i = 1:numel(args)
    jargs(i) = java.lang.String(args{i});
end
pb = java.lang.ProcessBuilder(jargs);
pb.redirectErrorStream(true);
pb.redirectOutput(java.io.File(logPath));
% Don't let FFmpeg load MATLAB's own copies of system libraries (a common
% cause of "GLIBCXX not found" errors on Linux).
env = pb.environment();
env.remove('LD_LIBRARY_PATH');
env.remove('DYLD_LIBRARY_PATH');
proc = pb.start();
stopFFmpeg = onCleanup(@() stopProcess(proc)); %#ok<NASGU> also stops FFmpeg on Ctrl+C

tStart = tic;
videoSecs = NaN;
durationTries = 0;
lastPct = 0;
lastPrint = 0;
while isProcessRunning(proc)
    pause(1);

    if isnan(videoSecs) && durationTries < 30
        videoSecs = parseDuration(logPath);
        durationTries = durationTries + 1;
    end
    doneSecs = parseProgressTime(progressPath);
    if isnan(doneSecs)
        continue
    end

    elapsed = toc(tStart);
    if ~isnan(videoSecs) && videoSecs > 0
        pct = min(99.9, 100 * doneSecs / videoSecs);
        if floor(pct / 10) > floor(lastPct / 10) || elapsed - lastPrint >= 60
            left = elapsed / max(pct, eps) * (100 - pct);
            fprintf('       %3.0f%%  (%s of %s of video, %s elapsed, ~%s left)\n', ...
                pct, formatDuration(doneSecs), formatDuration(videoSecs), ...
                formatDuration(elapsed), formatDuration(left));
            refreshCommandWindow();
            lastPct = pct;
            lastPrint = elapsed;
        end
    elseif elapsed - lastPrint >= 30
        fprintf('       %s of video converted (%s elapsed)\n', ...
            formatDuration(doneSecs), formatDuration(elapsed));
        refreshCommandWindow();
        lastPrint = elapsed;
    end
end

exitCode = proc.exitValue();
if exitCode ~= 0
    error('convertAviToMp4:ffmpegFailed', 'FFmpeg exited with code %d: %s', ...
        exitCode, logTail(logPath));
end
end


function stopProcess(proc)
% Stop FFmpeg if it is still running and wait until it has exited, so its
% temporary files can be deleted (Windows refuses while they are open).
try
    if isProcessRunning(proc)
        proc.destroy();
        proc.waitFor();
    end
catch
end
end


function running = isProcessRunning(proc)
% exitValue() throws while the process is still running.
try
    proc.exitValue();
    running = false;
catch
    running = true;
end
end


function secs = parseDuration(logPath)
% Read the input duration from FFmpeg's log ("Duration: 00:12:34.56").
secs = NaN;
try
    txt = fileread(logPath);
catch
    return
end
tok = regexp(txt, 'Duration:\s*(\d+):(\d+):(\d+(?:\.\d+)?)', 'tokens', 'once');
if ~isempty(tok)
    secs = str2double(tok{1}) * 3600 + str2double(tok{2}) * 60 + str2double(tok{3});
end
end


function secs = parseProgressTime(progressPath)
% Read how much of the video FFmpeg has written so far, from the end of its
% -progress file. Prefer out_time_us; older FFmpeg only writes out_time_ms,
% which (despite its name) is also in microseconds.
secs = NaN;
fid = fopen(progressPath, 'r');
if fid < 0
    return
end
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
fseek(fid, 0, 'eof');
fseek(fid, max(0, ftell(fid) - 4096), 'bof');
txt = fread(fid, [1 Inf], '*char');
tok = regexp(txt, 'out_time_us=(\d+)', 'tokens');
if isempty(tok)
    tok = regexp(txt, 'out_time_ms=(\d+)', 'tokens');
end
if ~isempty(tok)
    secs = str2double(tok{end}{1}) / 1e6;
end
end


function s = logTail(logPath)
% Last few non-empty lines of the FFmpeg log, for error messages.
s = '(no FFmpeg log)';
try
    txt = fileread(logPath);
catch
    return
end
lines = regexp(txt, '\r?\n', 'split');
lines = strtrim(lines);
lines = lines(~cellfun(@isempty, lines));
if ~isempty(lines)
    s = strjoin(lines(max(1, end - 2):end), ' | ');
end
end


function q = quoteShellArg(s)
if ispc
    q = ['"' s '"'];
else
    q = ['''' strrep(s, '''', '''\''''') ''''];
end
end


%% ------------------------------------------------------------------------
%  MATLAB-only conversion (no FFmpeg)
%  ------------------------------------------------------------------------

function convertWithMatlab(inPath, outPath)
% Re-encode frame by frame with VideoReader/VideoWriter into a temporary
% file, then rename it to outPath.
tmpPath = temporaryOutputPath(outPath);

vr = VideoReader(inPath);
vw = VideoWriter(tmpPath, 'MPEG-4');   % not available on Linux
vw.FrameRate = vr.FrameRate;
vw.Quality = 95;
cleanup = onCleanup(@() closeAndDelete(vw, tmpPath)); %#ok<NASGU>
open(vw);

expectedFrames = max(1, round(vr.Duration * vr.FrameRate));
nFrames = 0;
tStart = tic;
lastPct = 0;
lastPrint = 0;
while hasFrame(vr)
    frame = toEvenSizedRgbUint8(readFrame(vr));
    writeVideo(vw, frame);
    nFrames = nFrames + 1;

    pct = min(99.9, 100 * nFrames / expectedFrames);
    elapsed = toc(tStart);
    if floor(pct / 10) > floor(lastPct / 10) || elapsed - lastPrint >= 60
        left = elapsed / max(pct, eps) * (100 - pct);
        fprintf('       %3.0f%%  (frame %d of ~%d, %s elapsed, ~%s left)\n', ...
            pct, nFrames, expectedFrames, formatDuration(elapsed), formatDuration(left));
        refreshCommandWindow();
        lastPct = pct;
        lastPrint = elapsed;
    end
end
close(vw);

if nFrames == 0
    error('convertAviToMp4:noFrames', 'No frames could be read from the video.');
end
fprintf('       Wrote %d frames at %.4g fps.\n', nFrames, vr.FrameRate);
movefile(tmpPath, outPath, 'f');
end


function frame = toEvenSizedRgbUint8(frame)
% VideoWriter MPEG-4 wants RGB uint8 frames, and H.264 needs even sizes.
switch class(frame)
    case 'uint8'
    case 'uint16'
        frame = uint8(double(frame) / 257);
    case {'single', 'double'}
        frame = uint8(255 * min(max(frame, 0), 1));
    otherwise
        frame = uint8(frame);
end
if size(frame, 3) == 1
    frame = repmat(frame, [1 1 3]);
end
if mod(size(frame, 1), 2) == 1
    frame(end + 1, :, :) = frame(end, :, :);
end
if mod(size(frame, 2), 2) == 1
    frame(:, end + 1, :) = frame(:, end, :);
end
end


function closeAndDelete(vw, tmpPath)
try
    close(vw);
catch
end
deleteIfExists({tmpPath});
end


%% ------------------------------------------------------------------------
%  Small helpers
%  ------------------------------------------------------------------------

function tmpPath = temporaryOutputPath(outPath)
[folder, base] = fileparts(outPath);
tmpPath = fullfile(folder, [base '.converting.mp4']);
end


function deleteIfExists(paths)
for i = 1:numel(paths)
    if exist(paths{i}, 'file') == 2
        try
            delete(paths{i});
        catch
        end
    end
end
end


function refreshCommandWindow()
% Make sure progress lines show up in the Command Window right away.
drawnow('limitrate');
end


function s = formatDuration(secs)
if ~isfinite(secs) || secs < 0
    s = '--:--:--';
    return
end
secs = round(secs);
s = sprintf('%02d:%02d:%02d', floor(secs / 3600), floor(mod(secs, 3600) / 60), mod(secs, 60));
end


function s = formatBytes(b)
units = {'B', 'KB', 'MB', 'GB', 'TB'};
i = 1;
while b >= 1024 && i < numel(units)
    b = b / 1024;
    i = i + 1;
end
if i == 1
    s = sprintf('%d %s', round(b), units{i});
else
    s = sprintf('%.1f %s', b, units{i});
end
end
