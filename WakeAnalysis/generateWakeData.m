%% generateWakeData - data generation for the Wake States paper
% Computes the data that the figure scripts read, and saves it in
% analysisFolderWake. Run this script BEFORE Figure1.m and Figure2.m.
% Every run over the recordings is here (frequency bands, states, bouts, AC,
% PCA spectra, Figure 1 summary numbers); Figure1.m and Figure2.m only load
% the files below and draw the panels (their single-recording example
% panels still call wakeAnalysis directly).
%
% Sections, in run order (later sections read files saved by earlier ones):
%   1. Frequency-band detection (Figure 2 settings) for all recordings
%   2. pData - states, AC and bouts of all ForPaper recordings
%   3. Pooled bouts table (allBouts)
%   4. Fano factor & coefficient of variation of bout duration
%   5. PCA data - per-bin spectra of the Wake and Sleep recordings, and the
%      PCA tables (frequencies > 0.5 Hz, normalized-segment Pxx)
%   6. Figure 1 summary data - cross frequency, mean frequency of each
%      cluster, silhouette. Needs wakeData in the workspace (see the TODO
%      there); it is last so that an error there does not stop sections 1-5.
%   Local function assignStateLabels is at the end of the file.
%
% Files written (all in analysisFolderWake):
%   freqBandData.mat    - freqBandT (one row per recording) and freqParams (1).
%       Read one recording from it with getSavedFreqBand(freqBandT, animal, recName).
%       Each recording's struct also has clustersDB and meanDBPerCluster: the
%       clusters renumbered by mean delta/beta (1 = HighDB, 2 = LowDB), from
%       alignClustersByDB. Read by sections 2, 5 and 6.
%   wakeSleepData.mat   - pData (2). Read by Figure2.m and by section 3.
%   boutsData.mat       - allBouts (3). Read by Figure2.m.
%   fanoCV_perAnimal.csv, fanoCV_allAnimals.csv - Fano factor / CV tables (4).
%   WakePCAdata.mat     - WpcaT, freqHzAllWake (5). Read by section 5.
%   SleepPCAdata.mat    - SpcaT, freqHzAllSleep (5). Read by section 5.
%   PCAtables.mat       - SpcaT, WpcaT, freqHzAll (5, after the trimming and
%                         normalization). Read by Figure2.m.
%   fig1SummaryData.mat - crossFreqsAll, S1avg, S2avg, evaSilAll, fig1Recs (6).
%                         Read by Figure1.m.
% Section 2 starts by loading the previous wakeSleepData.mat (pDataOld, used
% only when newparameters = 0), so that file has to exist already.
% The wakeAnalysis calls use 'overwrite',1, so the toolbox cache of every
% recording is recomputed too.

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

%% pData - states, AC and bouts of all ForPaper recordings (Figure 2 panels C, D, E, F)
% Moved from Figure2.m. Saves wakeSleepData.mat (pData); Figure2.m loads it.
%% prepare pData parameters
% clearvars
WA = wakeAnalysis('/media/sil1/Data/Nitzan/Experiments/brainStatesWakeN.xlsx');
analysisFolderWake = '/media/sil1/Data/Nitzan/WakeStatesPaper/plots';

%
trialsIdx=WA.recTable.ForPaper==1;
recs = WA.recTable(trialsIdx,:);

% parameters states:: 
medianFiltWin= 1000*5; %default = 1000*5
longOrdFiltWin = 1000*200; %defualt = 1000*200
longOrdFiltOrd = 0.5; %default = 0.4
minStateDur= 1000*7; % defualt = 7*1000
tStartDef=1000*60*60*5; % tstart and win for night recording.
winDef = 1000*60*60*3; 


%parameters D/b
movWin = 5000;
movOLWin = 4500;

load([analysisFolderWake filesep 'wakeSleepData.mat'])
pDataOld = pData;

pData = recs(:,["Animal","recNames","Remarks","isAwake","Date","Headstage","spikes"]);
pData.type = categorical(repmat({''}, height(pData), 1));
pData.type(contains(pData.recNames, 'Wake'))  = 'Wake';
pData.type(contains(pData.recNames, 'Night')) = 'Sleep';
reportUntypedRecordings(pData);
pData.P2V = zeros(height(pData),1);
pData.bouts = cell(height(pData),1);
pData.HighDBdur = zeros(height(pData),1);
pData.LowDBdur = zeros(height(pData),1);
pData.totalDur = zeros(height(pData),1);
pData.HighDBAvg = zeros(height(pData),1);
pData.LowDBavg = zeros(height(pData),1);
pData.transPoint = zeros(height(pData),1);
pData.DBTh = zeros(height(pData),1);


% check for recordings allready calculated, assuming the parameters havent
% changed:
newparameters=1;
if ~newparameters
    [isOld, idx] = ismember(pData(:, {'Animal','recNames'}), ...
                          pDataOld(:, {'Animal','recNames'}), 'rows');
    % Copy over already-computed rows
    pData(isOld, :) = pDataOld(idx(isOld), :);

    rowsToProcess = find(~isOld);
else
    rowsToProcess = [1:height(pData)]';
end

%% run on all recs and calculate pData:
% saved freq-band data (from generateWakeData.m), for the transition point
load([analysisFolderWake filesep 'freqBandData.mat'], 'freqBandT');

for i = rowsToProcess'
    recName=['Animal=' pData.Animal{i} ',recNames=' pData.recNames{i}];
    WA.setCurrentRecording(recName);
    DB=WA.getDelta2BetaRatio;
    if DB.parDBRatio.movOLWin ~=movOLWin | DB.parDBRatio.movWin ~=movWin
        WA.getDelta2BetaRatio('overwrite',1, ...
            'movWin',movWin, ...
            'movOLWin',movOLWin);
    end
    
    if pData.type(i)=='Sleep'
        %add: if the isAwake is more than 1 number, take it as tstart and
        %win in hrs.
        if isscalar(str2num(pData.isAwake{i}))
            tStart = tStartDef;
            win = winDef;
        else 
            waketimes = str2num(pData.isAwake{i});
            tStart = waketimes(1)*60*60*1000;
            win = waketimes(2)*60*60*1000;
        end 
        SS = WA.getStatesAC( ... % get the states timings
            'overwrite',    1,...
            'medianFiltWin',medianFiltWin, ...
            'longOrdFiltWin', longOrdFiltWin, ...
            'longOrdFiltOrd', longOrdFiltOrd,...
            'minStateDur',minStateDur, ...
            'tStart', tStart, ... % three hrs into the rec
            'win',win ... % Three hrs of sleep
            );
        
        % WA.plotStatesAC
        AC = WA.getDelta2BetaAC('overwrite',1); % get the AC
        pData.P2V(i) = AC.peak2VallyDiff;
        
       

    elseif pData.type(i)=='Wake'
        if isscalar(str2num(pData.isAwake{i}))
            tStart = 0;
            win = WA.currentDataObj.recordingDuration_ms;
        else 
            waketimes = str2num(pData.isAwake{i});
            tStart = waketimes(1)*60*60*1000;
            win = waketimes(2)*60*60*1000;
        end

        SS = WA.getStatesAC( ... % get the states timings
            'overwrite',    1,...
            'medianFiltWin',medianFiltWin, ...
            'longOrdFiltWin', longOrdFiltWin, ...
            'longOrdFiltOrd', longOrdFiltOrd,...
            'minStateDur',minStateDur, ...
            'tStart', tStart, ... % three hrs into the rec
            'win',win ... % Three hrs of sleep
            );
        
        % WA.plotStatesAC
        try
            AC = WA.getDelta2BetaAC('overwrite',1); % get the AC
            pData.P2V(i) = AC.peak2VallyDiff;
        catch
            disp('getDelta2BetaAC was not be completed for this recording. moving forward. ')
            pData.P2V(i) = 0;
        end

      
    end
    % calculate the duration of each states
    % get the th:
    pData.DBTh(i) = SS.Th;

    % -------------------------------------------------------------------
       % get the transition point - from freqBandData.mat (made by generateWakeData.m)
       curFreqBand = getSavedFreqBand(freqBandT, pData.Animal{i}, pData.recNames{i});
       if ~isempty(curFreqBand.crossFreq)
           pData.transPoint(i) = curFreqBand.crossFreq;
       end
    % -------------------------------------------------------------------

    %get bouts
    BS = WA.getStateBouts('overwrite',1);

    pData.bouts{i}= BS.bouts(:,["state","label","duration_s","AvgDB"]);

    % get sum of state and rec duration
    pData.HighDBdur(i) = sum(BS.bouts.duration_s(BS.bouts.state==1));
    pData.LowDBdur(i) = sum(BS.bouts.duration_s(BS.bouts.state==2));
    pData.totalDur(i) = sum(BS.bouts.duration_s);
    
    % get the mean DB for each state:
    pData.HighDBAvg(i) = mean(BS.bouts.AvgDB(BS.bouts.state==1),'omitnan');
    pData.LowDBavg(i) = mean(BS.bouts.AvgDB(BS.bouts.state==2),'omitnan');
      

end

save([analysisFolderWake filesep 'wakeSleepData.mat'], "pData");

%% Pooled bouts table (allBouts) - Figure 2 bout-duration panels
% Moved from Figure2.m ("plot duration"). All bouts of all recordings in one
% table, with group = type-label. Saves boutsData.mat (allBouts); Figure2.m
% loads it. Saved before the Fano/CV section, which changes column types.
load([analysisFolderWake filesep 'wakeSleepData.mat'], 'pData');

% pool all inner tables into one long table, tagging each row with its Animal
allBouts = table();
for i = 1:height(pData)
    curBouts = pData.bouts{i};              % nx4 table for this row
    curBouts.Animal = repmat(pData.Animal(i), height(curBouts), 1);
    curBouts.recNames = repmat(pData.recNames(i), height(curBouts), 1);
    curBouts.type = repmat(pData.type(i), height(curBouts), 1);
    allBouts = [allBouts; curBouts];
end

allBouts.label = categorical(allBouts.label); % fix category order if desired
allBouts.group = categorical(strcat(string(allBouts.type), "-", string(allBouts.label)));
save([analysisFolderWake filesep 'boutsData.mat'], 'allBouts');


%% Fano factor & coefficient of variation of bout duration, by group
% Fano factor = variance / mean
% CV          = std / mean
%
% Produces two tables:
%   statsPerAnimal - one row per Animal x group
%   statsAllAnimals - one row per group, pooling bouts across all animals

allBouts.group  = categorical(allBouts.group);
allBouts.Animal = categorical(allBouts.Animal);

% ---------- per animal, per group ----------
statsPerAnimal = groupsummary(allBouts, {'Animal', 'group'}, ...
    {"mean","var","std"}, 'duration_s');

statsPerAnimal.Properties.VariableNames{'mean_duration_s'} = 'meanDur';
statsPerAnimal.Properties.VariableNames{'var_duration_s'}  = 'varDur';
statsPerAnimal.Properties.VariableNames{'std_duration_s'} = 'stdDur';
statsPerAnimal.fanoFactor = statsPerAnimal.varDur ./ statsPerAnimal.meanDur;
statsPerAnimal.CV         = statsPerAnimal.stdDur ./ statsPerAnimal.meanDur;

disp('--- Fano factor & CV, per animal per group ---');
disp(statsPerAnimal);

% ---------- pooled across all animals, per group ----------
statsAllAnimals = groupsummary(allBouts, {'group'}, ...
    {"mean", "var", "std"}, 'duration_s');

statsAllAnimals.Properties.VariableNames{'mean_duration_s'} = 'meanDur';
statsAllAnimals.Properties.VariableNames{'var_duration_s'}  = 'varDur';
statsAllAnimals.Properties.VariableNames{'std_duration_s'} = 'stdDur';
statsAllAnimals.fanoFactor = statsAllAnimals.varDur ./ statsAllAnimals.meanDur;
statsAllAnimals.CV         = statsAllAnimals.stdDur ./ statsAllAnimals.meanDur;

disp('--- Fano factor & CV, pooled across all animals, per group ---');
disp(statsAllAnimals);

% ---------- optional: save both tables ----------
writetable(statsPerAnimal,  fullfile(analysisFolderWake, 'fanoCV_perAnimal.csv'));
writetable(statsAllAnimals, fullfile(analysisFolderWake, 'fanoCV_allAnimals.csv'));

%% PCA data - per-bin spectra of the Wake and Sleep recordings (Figure 2 PCA panels)
% Moved from Figure2.m ("Panels ??? - PCA"). Saves WakePCAdata.mat,
% SleepPCAdata.mat and, after the processing below, PCAtables.mat.
clearvars -except wakeData   % keep wakeData (if in the workspace) for the Figure 1 summary section below
WA = wakeAnalysis('/media/sil1/Data/Nitzan/Experiments/brainStatesWakeN.xlsx');
analysisFolderWake = '/media/sil1/Data/Nitzan/WakeStatesPaper/plots';

% freq-band data: computed and saved by generateWakeData.m (parameters and
% windows are there, in freqParams / freqBandT.tStart / freqBandT.win)
load([analysisFolderWake filesep 'freqBandData.mat'], 'freqBandT');

%% get wake subset - all trials
wakeTrials = WA.recTable.ForPaper==1 & cellfun(@(x) contains(x, 'Wake'), WA.recTable.recNames);
wakeTable = WA.recTable(wakeTrials,:);

% running on a single trial, power spec - WAKE
wakeRows = cell(height(wakeTable), 1);
freqHzAllWake = [];

for i = 1:height(wakeTable)
    recName = ['Animal=' wakeTable.Animal{i} ',recNames=' wakeTable.recNames{i}];
    WA.setCurrentRecording(recName);

    animal = wakeTable.Animal(i);

    % saved freq-band data (generateWakeData.m)
    curfreqData = getSavedFreqBand(freqBandT, wakeTable.Animal{i}, wakeTable.recNames{i});

    pxxData  = curfreqData.sPxx';      % [nBins x nFreqs]
    npxxData = curfreqData.normsPxx';
    nBins    = size(pxxData, 1);

    if isempty(freqHzAllWake)
        freqHzAllWake = curfreqData.freqHz;
    else
        assert(numel(curfreqData.freqHz) == numel(freqHzAllWake), ...
            'Frequency axis mismatch in rec %s!', recName);
    end

    % --- state labels from bouts (external source), matched by segment START time ---
    statesStruct = WA.getStateBouts;
    segLabels = assignStateLabels(curfreqData.times, statesStruct.bouts);

    % clustersDB: 1 = HighDB, 2 = LowDB (Figure 2 numbering), aligned per recording by mean delta/beta
    wakeRows{i} = table(repmat(animal, nBins,1), repmat(wakeTable.recNames(i), nBins,1), ...
        pxxData, npxxData, curfreqData.clustersDB, curfreqData.times', segLabels, ...
        'VariableNames', {'animal','recs','Pxx','nPxx','clusters','times','label'});
end

WpcaT = vertcat(wakeRows{:});
save([analysisFolderWake filesep 'WakePCAdata.mat'], 'WpcaT', 'freqHzAllWake');

%% get sleep subset
sleepTrials = WA.recTable.ForPaper==1 & contains(WA.recTable.recNames,'Night');
sleepTable = WA.recTable(sleepTrials,:);

% get the data for the PCA - SLEEP
sleepRows = cell(height(sleepTable), 1);
freqHzAllSleep = [];

for i = 1:height(sleepTable)
    recName = ['Animal=' sleepTable.Animal{i} ',recNames=' sleepTable.recNames{i}];
    WA.setCurrentRecording(recName);
    animal = sleepTable.Animal(i);

    % saved freq-band data (generateWakeData.m)
    curfreqData = getSavedFreqBand(freqBandT, sleepTable.Animal{i}, sleepTable.recNames{i});

    pxxData  = curfreqData.sPxx';
    npxxData = curfreqData.normsPxx';
    nBins    = size(pxxData, 1);

    if isempty(freqHzAllSleep)
        freqHzAllSleep = curfreqData.freqHz;
    else
        assert(numel(curfreqData.freqHz) == numel(freqHzAllSleep), ...
            'Frequency axis mismatch in rec %s!', recName);
    end

    % --- state labels from bouts (external source), matched by segment START time ---
    statesStruct = WA.getStateBouts;
    segLabels = assignStateLabels(curfreqData.times, statesStruct.bouts);

    % clustersDB: 1 = HighDB, 2 = LowDB (Figure 2 numbering), aligned per recording by mean delta/beta
    sleepRows{i} = table(repmat(animal, nBins,1), repmat(sleepTable.recNames(i), nBins,1), ...
        pxxData, npxxData, curfreqData.clustersDB, curfreqData.times', segLabels, ...
        'VariableNames', {'animal','recs','Pxx','nPxx','clusters','times','label'});
end

SpcaT = vertcat(sleepRows{:});
save([analysisFolderWake filesep 'SleepPCAdata.mat'], 'SpcaT', 'freqHzAllSleep');

%% load data, remove freq 0, add normalized-segment Pxx

WA = wakeAnalysis('/media/sil1/Data/Nitzan/Experiments/brainStatesWakeN.xlsx');
analysisFolderWake = '/media/sil1/Data/Nitzan/WakeStatesPaper/plots';

load([analysisFolderWake filesep 'SleepPCAdata.mat'])
load([analysisFolderWake filesep 'WakePCAdata.mat'])

freqHzAll = freqHzAllSleep;
f_ind = freqHzAll > 0.5;
freqHzAll     = freqHzAll(f_ind);
freqHzAllWake = freqHzAllWake(f_ind);

SpcaT.Pxx  = SpcaT.Pxx(:, f_ind);
SpcaT.nPxx = SpcaT.nPxx(:, f_ind);
WpcaT.Pxx  = WpcaT.Pxx(:, f_ind);
WpcaT.nPxx = WpcaT.nPxx(:, f_ind);

SpcaT.pxxNormSegm = normalize(SpcaT.Pxx, 2);
WpcaT.pxxNormSegm = normalize(WpcaT.Pxx, 2);

SpcaT = SpcaT(:, {'animal','recs','Pxx','pxxNormSegm','nPxx','clusters','times','label'});
WpcaT = WpcaT(:, {'animal','recs','Pxx','pxxNormSegm','nPxx','clusters','times','label'});

% processed PCA tables, read by the PCA panels of Figure2.m
save([analysisFolderWake filesep 'PCAtables.mat'], 'SpcaT', 'WpcaT', 'freqHzAll', '-v7.3');

%% Figure 1 summary data
% Moved from Figure1.m: cross frequency and mean frequency of each cluster
% (from freqBandData.mat) and the silhouette of the 2-cluster split, for
% every recording in wakeData. Saves fig1SummaryData.mat; Figure1.m loads it.
% TODO: wakeData is not created in this script (or in Figure1.m) - see the
% open GitHub issue "Figure1: wakeData is undefined". Figure1.m kept it from
% the workspace (clearvars -except ... wakeData ...); spontaneousWake.m
% builds a table named wakeData with Animal, recNames and pxxDataAll, which
% may be the one meant. Until that is settled, load/define wakeData before
% running this section.
if ~exist('wakeData','var'), error('generateWakeData:noWakeData', 'wakeData is not defined - see the open GitHub issue about wakeData in Figure1/generateWakeData.'); end

%% Plot transient point for the states.2 states.  (high/low)
% (computes crossFreqsAll, S1avg, S2avg; the plot itself is in Figure1.m)
% saved freq-band data (from generateWakeData.m, Figure 2 settings)
load([analysisFolderWake filesep 'freqBandData.mat'], 'freqBandT');
crossFreqsAll=zeros(height(wakeData),1);
S1avg = zeros(height(wakeData),1);
S2avg = zeros(height(wakeData),1);
% freqdete = WA.getFreqBandDetection;
% freqHz = freqdete.freqHz;
for i= 1:height(wakeData)
    % the 2 states, from the saved freq-band data:
    curFreq = getSavedFreqBand(freqBandT, wakeData.Animal{i}, wakeData.recNames{i});
    crossFreqsAll(i) = curFreq.crossFreq;
    % clustersDB: 1 = HighDB, 2 = LowDB (Figure 2 numbering), aligned per recording by mean delta/beta
    S1= mean(curFreq.normsPxx(:,curFreq.clustersDB==1),2);
    S2= mean(curFreq.normsPxx(:,curFreq.clustersDB==2),2);
    % get the avg of values above 1
    S1avg(i) = mean(curFreq.freqHz(S1>1));
    S2avg(i) = mean(curFreq.freqHz(S2>1));
end

%% evalute the clustering
k=2;
expNum = height(wakeData);
evaSilAll=zeros(expNum,1);

for i = 1:expNum
    curNormPxx=wakeData.pxxDataAll{i,2}; % all segments normPxx (nSegXnFreq)
    curCorrMat=corrcoef(curNormPxx);
    [DC,order,clusters]=DendrogramMatrix(curCorrMat,'linkMetric','euclidean','linkMethod','ward','maxClusters',k);
    s = silhouette(curCorrMat, clusters);  % or just silhouette(Xeval,idx)
    evaSilAll(i) = mean(s);
end

%% save the Figure 1 summary data
fig1Recs = wakeData(:, {'Animal','recNames'});   % the recordings the numbers above belong to
save([analysisFolderWake filesep 'fig1SummaryData.mat'], ...
    'crossFreqsAll', 'S1avg', 'S2avg', 'evaSilAll', 'fig1Recs');

%% ========== Local functions (must stay at the end of the script) ==========
function labels = assignStateLabels(segStartTimes, bouts)
% Assigns a behavioral-state label to each analysis segment based on
% which bout (from WA.getStatesBouts) contains the segment's START time.
%
%   segStartTimes : 1xN (or Nx1) segment start times [ms]
%   bouts         : table with startTime_ms, endTime_ms, label
%
% Segments whose start time falls outside every bout get 'unlabeled'.

    N = numel(segStartTimes);
    labels = repmat({'unlabeled'}, N, 1);
    segStart = segStartTimes(:);

    boutLabels = string(bouts.label); % normalizes char/cellstr/categorical/string

    for b = 1:height(bouts)
        inBout = segStart >= bouts.startTime_ms(b) & segStart < bouts.endTime_ms(b);
        labels(inBout) = {char(boutLabels(b))};
    end
end
