function fd = getSavedFreqBand(freqBandT, animal, recName)
% GETSAVEDFREQBAND Saved frequency-band detection result of one recording.
%   fd = getSavedFreqBand(freqBandT, animal, recName) returns the struct that
%   generateWakeData.m saved for the recording (fields freqHz, sPxx,
%   normsPxx, clusters, times, crossFreq). freqBandT is the table in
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
end
