function [clustersDB, meanDB] = alignClustersByDB(freqData, bands)
% ALIGNCLUSTERSBYDB Renumber one recording's frequency-band clusters by delta/beta.
%   [clustersDB, meanDB] = alignClustersByDB(freqData) returns the cluster
%   of every bin of one getFreqBandDetection result, renumbered by the mean
%   delta/beta of each cluster, highest first:
%       1 = HighDB (highest mean delta/beta), 2 = LowDB (the next), ...
%   This is the Figure 2 numbering (HighDB = 1, LowDB = 2, as for the
%   bout states in Figure 2). With more than 2 clusters, cluster r is the
%   one with the r-th highest mean delta/beta.
%
%   Why: getFreqBandDetection splits the bins into clusters with a
%   dendrogram, and the dendrogram cluster numbers are arbitrary per
%   recording: cluster 1 can be the high delta/beta state in one recording
%   and the low one in the next. Code that averages "cluster 1" and
%   "cluster 2" across recordings must use clustersDB, not clusters.
%
%   [clustersDB, meanDB] = alignClustersByDB(freqData, bands) uses the given
%   bands, a struct with fields delta and beta, each [lo hi] in Hz.
%   Default: bands.delta = [0.5 4], bands.beta = [10 30] - the same as
%   dbBands in Figure2.m (Panel B, drawStateTree).
%
%   Input:
%     freqData - struct with fields freqHz, sPxx ([nFreq x nBins], or the
%                transpose) and clusters (one value per bin), e.g. the
%                output of getFreqBandDetection.
%     bands    - optional, see above.
%   Output:
%     clustersDB - same size as freqData.clusters. Bins whose cluster is
%                  NaN or 0 are NaN.
%     meanDB     - 1 x nClusters, mean delta/beta of each cluster in the NEW
%                  order: meanDB(1) is the HighDB cluster's value.
%
%   The per-bin delta/beta is computed from freqData.sPxx exactly as in
%   drawStateTree (Figure2.m).

if nargin < 2 || isempty(bands)
    bands.delta = [0.5 4];    % Hz
    bands.beta  = [10 30];    % Hz
end

clusters = freqData.clusters;

% per-bin delta/beta from the raw spectra (same as drawStateTree in Figure2.m)
fHz = freqData.freqHz(:);
pxx = freqData.sPxx;                                   % expected [nFreq x nBins]
if size(pxx,1) ~= numel(fHz) && size(pxx,2) == numel(fHz)
    pxx = pxx';
end
pDelta = fHz >= bands.delta(1) & fHz < bands.delta(2);
pBeta  = fHz >= bands.beta(1)  & fHz < bands.beta(2);
db     = mean(pxx(pDelta,:), 1) ./ mean(pxx(pBeta,:), 1);   % 1 x nBins

assert(numel(db) == numel(clusters), ...
    'alignClustersByDB: sPxx has %d bins but clusters has %d.', numel(db), numel(clusters));

% mean delta/beta of each cluster (original numbering)
valid  = ~isnan(clusters(:)) & clusters(:) ~= 0;
cluIds = unique(clusters(valid));
nClu   = numel(cluIds);
meanDBorig = nan(1, nClu);
for c = 1:nClu
    meanDBorig(c) = mean(db(clusters(:) == cluIds(c)), 'omitnan');
end

% renumber by descending mean delta/beta: highest -> 1 (HighDB), next -> 2 (LowDB), ...
[meanDB, rankIdx] = sort(meanDBorig, 'descend', 'MissingPlacement', 'last');
clustersDB = nan(size(clusters));
for r = 1:nClu
    clustersDB(clusters == cluIds(rankIdx(r))) = r;
end
end
