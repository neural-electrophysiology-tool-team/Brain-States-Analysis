function fd = getSavedFreqBand(freqBandT, animal, recName)
% GETSAVEDFREQBAND Saved frequency-band detection result of one recording.
%   fd = getSavedFreqBand(freqBandT, animal, recName) returns the struct that
%   generateWakeData.m saved for the recording (fields freqHz, sPxx,
%   normsPxx, clusters, times, crossFreq, clustersDB, meanDBPerCluster).
%   Use clustersDB (1 = HighDB, 2 = LowDB, see alignClustersByDB) when
%   averaging clusters across recordings. freqBandT is the table in
%   freqBandData.mat:
%       load([analysisFolderWake filesep 'freqBandData.mat'], 'freqBandT')
%   animal and recName must match freqBandT.Animal and freqBandT.recNames
%   exactly, e.g. getSavedFreqBand(freqBandT, 'PV157', 'Wake3').

idx = find(string(freqBandT.Animal) == string(animal) & ...
           string(freqBandT.recNames) == string(recName));

if isempty(idx)
    error('getSavedFreqBand:notFound', ...
        ['No saved frequency-band data for Animal=%s, recNames=%s in freqBandData.mat. ' ...
         'Run generateWakeData.m first (it covers the ForPaper Wake and Night recordings).'], ...
        char(string(animal)), char(string(recName)));
elseif numel(idx) > 1
    error('getSavedFreqBand:duplicate', ...
        '%d rows of freqBandData.mat match Animal=%s, recNames=%s.', ...
        numel(idx), char(string(animal)), char(string(recName)));
end

fd = freqBandT.freqData{idx};

if ~isfield(fd, 'clustersDB')
    error('getSavedFreqBand:outdated', ...
        ['freqBandData.mat is from an older version of generateWakeData.m ' ...
         '(no clustersDB field for Animal=%s, recNames=%s). ' ...
         'Re-run generateWakeData.m to regenerate it.'], ...
        char(string(animal)), char(string(recName)));
end
end
