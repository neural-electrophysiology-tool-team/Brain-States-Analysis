%% generateWakeData - data generation for the Wake States paper
% Computes the data that the figure scripts read, and saves it in
% analysisFolderWake. Run this script BEFORE Figure1.m and Figure2.m.
% This is the general data-generation script of the paper: for now it has
% only the frequency-band detection; add other data-generation steps here
% as new sections.
%
% Output:
%   freqBandData.mat - freqBandT (one row per recording) and freqParams.
%   Read one recording from it with getSavedFreqBand(freqBandT, animal, recName).
%   Each recording's struct also has clustersDB and meanDBPerCluster: the
%   clusters renumbered by mean delta/beta (1 = HighDB, 2 = LowDB), from
%   alignClustersByDB.

WA = wakeAnalysis('/media/sil1/Data/Nitzan/Experiments/brainStatesWakeN.xlsx');
analysisFolderWake = '/media/sil1/Data/Nitzan/WakeStatesPaper/plots';

%% Frequency-band detection (Figure 2 settings) for all recordings
% Runs getFreqBandDetection with the Figure 2 parameters on the ForPaper
% Wake and Night (Sleep) recordings, with the window the Figure 2 PCA section
% used, and saves the results. Figure 1 and Figure 2 read them from
% freqBandData.mat instead of the toolbox cache.

freqParams = struct( ...
    'fMax',          80, ...
    'segmentLength', 1000, ...
    'binDuration',   5000, ...
    'WelchOL',       0.75, ...
    'dftPoints',     2^10, ...
    'winDuration',   1*60*60*1000, ...  % target window length: 1 hour, in ms
    'tStartDef',     1000*60*60*5);     % tStart for night recordings: 5 hours, in ms
% bands for the delta/beta ranking of the clusters (alignClustersByDB) -
% same as dbBands in Figure2.m
freqParams.dbBands.delta = [0.5 4];    % Hz
freqParams.dbBands.beta  = [10 30];    % Hz
overwrite = 1;  % 1 = recompute every recording (also overwrites the toolbox cache)

% recordings - same selections as the Figure 2 PCA section
wakeTrials  = WA.recTable.ForPaper==1 & cellfun(@(x) contains(x, 'Wake'), WA.recTable.recNames);
sleepTrials = WA.recTable.ForPaper==1 & contains(WA.recTable.recNames,'Night');
recIdx  = [find(wakeTrials); find(sleepTrials)];
recType = categorical([repmat({'Wake'},  nnz(wakeTrials),  1); ...
                       repmat({'Sleep'}, nnz(sleepTrials), 1)]);
nRecs   = numel(recIdx);

% fields of the getFreqBandDetection output that are kept
keepFields = {'freqHz','sPxx','normsPxx','clusters','times','crossFreq'};

Animal    = WA.recTable.Animal(recIdx);
recNames  = WA.recTable.recNames(recIdx);
tStartAll = nan(nRecs,1);
winAll    = nan(nRecs,1);
crossFreq = nan(nRecs,1);
freqData  = cell(nRecs,1);
freqHzAll = [];

for i = 1:nRecs
    recName = ['Animal=' Animal{i} ',recNames=' recNames{i}];
    WA.setCurrentRecording(recName);
    curIsAwake = WA.recTable.isAwake{recIdx(i)};

    % window - same logic as the Figure 2 PCA section
    if recType(i)=='Wake'
        if isscalar(str2num(curIsAwake))
            tStart = 0;
            win = WA.currentDataObj.recordingDuration_ms;
        else
            waketimes = str2num(curIsAwake);
            tStart = waketimes(1)*60*60*1000;
            win = waketimes(2)*60*60*1000;
            if win < freqParams.winDuration
                win = freqParams.winDuration;
            end
        end
    else % Sleep
        % curAC = WA.getDelta2BetaAC;
        % tStartSleep = curAC.tStartSleep + 0.5*60*60*1000;
        if isscalar(str2num(curIsAwake))
            tStart = freqParams.tStartDef;
        else
            waketimes = str2num(curIsAwake);
            tStart = waketimes(1)*60*60*1000;
        end
        win = freqParams.winDuration;
    end

    curfreqData = WA.getFreqBandDetection(...
        'fMax',          freqParams.fMax, ...
        'segmentLength', freqParams.segmentLength, ...
        'binDuration',   freqParams.binDuration, ...
        'WelchOL',       freqParams.WelchOL, ...
        'dftPoints',     freqParams.dftPoints, ...
        'tStart',        tStart, ...
        'win',           win, ...
        'overwrite',     overwrite ...
    );

    % all recordings must share the same frequency axis
    if isempty(freqHzAll)
        freqHzAll = curfreqData.freqHz;
    else
        assert(numel(curfreqData.freqHz) == numel(freqHzAll), ...
            'Frequency axis mismatch in rec %s!', recName);
    end

    % keep only the fields the figures use
    fd = struct();
    for k = 1:numel(keepFields)
        if isfield(curfreqData, keepFields{k})
            fd.(keepFields{k}) = curfreqData.(keepFields{k});
        end
    end

    % clusters renumbered by mean delta/beta (1 = HighDB, 2 = LowDB): the raw
    % dendrogram numbers are arbitrary per recording, so code that averages
    % clusters across recordings uses clustersDB. The raw clusters are kept.
    [fd.clustersDB, fd.meanDBPerCluster] = alignClustersByDB(fd, freqParams.dbBands);

    freqData{i}  = fd;
    tStartAll(i) = tStart;
    winAll(i)    = win;
    if isfield(fd, 'crossFreq') && ~isempty(fd.crossFreq)
        crossFreq(i) = fd.crossFreq;
    end
end

freqBandT = table(Animal, recNames, recType, tStartAll, winAll, crossFreq, freqData, ...
    'VariableNames', {'Animal','recNames','type','tStart','win','crossFreq','freqData'});

save([analysisFolderWake filesep 'freqBandData.mat'], 'freqBandT', 'freqParams', '-v7.3');
fprintf('Saved the frequency-band data of %d recordings to %s\n', ...
    nRecs, [analysisFolderWake filesep 'freqBandData.mat']);
