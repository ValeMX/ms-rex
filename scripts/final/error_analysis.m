%% error_analysis.m
clear; close all; clc;
c = config();

%% Load the test results and define the tile descriptors

% This script analyses where the cues evaluated by final_test.m succeed or fail on the test set:
%   1) Spearman correlation between the per-tile descriptors and the relaxed F1 score of each cue;
%   2) relaxed F1 score of each cue in terciles of the descriptors and for tiles with unpaved roads,
%      with the paired difference between k-means and -NDVI in each group;
%   3) best, median and worst test tiles of k-means (used by make_figures.m);
%   4) pixel-level error profile of k-means on a subset of the test tiles: found road, missed road
%      and false alarms are compared in terms of NDVI, darkness and mean spectrum.
load(fullfile(c.resultsDirectory, 'final_test_results.mat'), 'results', 'tileInfo', 'cueNames', 'variantNames', 'testIds', 'nTest', ...
    'P', 'Ck', 'ordK', 'jBest', 'minAreaKmeans');

descriptorNames = {'nSegments', 'unpavedFraction', 'residentialFraction', 'meanLanes', 'prevalence', 'vegetationFraction'}; % Columns of tileInfo
nCues = numel(cueNames);
iBase = find(strcmp(variantNames, 'base')); % Index of the 'base' variant
iNdvi = find(strcmp(cueNames, '-NDVI')); % Index of -NDVI (reference cue)
iKmeans = nCues; % The last cue is k-means
iRF1 = 1; % Index of the relaxed F1 score in the last dimension of results
subsetStep = 4; % Analyse one test tile every subsetStep for the pixel-level error profile (use 20 for a quick run)
nList = 5; % Number of best and worst tiles listed
classNames = {'found road', 'missed road', 'false alarm'};
nClasses = numel(classNames);
ids = testIds(:); % Test tile IDs as a column

%% Spearman correlation between the tile descriptors and the relaxed F1 score of each cue

correlation = zeros(numel(descriptorNames), nCues);

for q = 1:nCues
    rF1 = squeeze(results(q, iBase, :, iRF1)); % Relaxed F1 score of the cue on each test tile

    for d = 1:numel(descriptorNames)
        correlation(d, q) = corr(tileInfo(:, d), rF1, 'Type', 'Spearman', 'Rows', 'complete');
    end

end

fprintf('\nSpearman correlation between tile descriptors and rF1 (base variant)\n');
disp(array2table(correlation, 'RowNames', descriptorNames, 'VariableNames', matlab.lang.makeValidName(cueNames)));

%% Relaxed F1 score in terciles of the descriptors and by presence of unpaved roads

strataNames = {'vegetationFraction', 'prevalence', 'meanLanes'};
strataTables = struct();
tercileLabels = {'low', 'medium', 'high'};

for s = 1:numel(strataNames)
    d = find(strcmp(descriptorNames, strataNames{s})); % Column of tileInfo with the descriptor
    groupIndex = tercile_groups(tileInfo(:, d)); % Tercile of each tile (1 = low, 3 = high)
    strataTables.(strataNames{s}) = stratified_summary(results, iBase, iRF1, groupIndex, tercileLabels, cueNames, iKmeans, iNdvi);
    fprintf('\nMean rF1 by tercile of %s (base variant); kmeansMinusNdvi is the paired difference\n', strataNames{s});
    disp(strataTables.(strataNames{s}));
end

hasUnpaved = 1 + (tileInfo(:, strcmp(descriptorNames, 'unpavedFraction')) > 0); % 1 = all segments paved, 2 = at least one unpaved segment
strataTables.unpaved = stratified_summary(results, iBase, iRF1, hasUnpaved, {'allPaved', 'someUnpaved'}, cueNames, iKmeans, iNdvi);
fprintf('\nMean rF1 by presence of unpaved segments (base variant)\n');
disp(strataTables.unpaved);

%% Best, median and worst test tiles of k-means

kmeansRF1 = squeeze(results(iKmeans, iBase, :, iRF1)); % Relaxed F1 score of k-means on each test tile
[~, order] = sort(kmeansRF1, 'descend'); % Tiles sorted from the best to the worst
bestId = ids(order(1));
medianId = ids(order(round(nTest / 2)));
worstId = ids(order(end));
listTile = @(idx) table(ids(idx), kmeansRF1(idx), tileInfo(idx, 5), tileInfo(idx, 6), tileInfo(idx, 4), ...
    'VariableNames', {'tile', 'rF1', 'prevalence', 'vegetationFraction', 'meanLanes'}); % Table of the tiles with the given indices
fprintf('\nBest %d test tiles of k-means\n', nList);
disp(listTile(order(1:nList)));
fprintf('Worst %d test tiles of k-means\n', nList);
disp(listTile(order(end - nList + 1:end)));

%% Pixel-level error profile of k-means on a subset of the test tiles

subsetIndex = 1:subsetStep:nTest; % Test tiles included in the profile
pixelCount = zeros(nClasses, 1); % Number of pixels of each class
ndviSum = zeros(nClasses, 1); % Sum of NDVI over the pixels of each class
vegetatedCount = zeros(nClasses, 1); % Number of pixels with NDVI > 0.5
darkCount = zeros(nClasses, 1); % Number of pixels darker than the 10th percentile of the brightness of their tile
bandSum = zeros(nClasses, 8); % Sum of the globally normalized log-bands over the pixels of each class

for k = subsetIndex
    tile = load_tile(testIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    tolerancePixels = c.tolerance / pixel_size(tile.R); % Tolerance in pixels for the tile, calculated based on the pixel size in meters
    [pred, Zg] = kmeans_mask(tile, P, Ck, ordK, jBest, minAreaKmeans); % Base k-means mask and globally normalized log-bands
    indices = compute_indices(tile.A); % Spectral indices (NDVI, NDWI, REI, BAI, Brightness)
    ndvi = indices(:, :, 1);
    brightness = indices(:, :, 5);
    darkThreshold = prctile(brightness(tile.valid), 10); % Brightness below which a pixel is considered dark (shadow or dark surface)

    found = tile.gt & (bwdist(pred) <= tolerancePixels); % Road pixels within the tolerance of a predicted pixel
    missed = tile.gt & ~found; % Road pixels farther than the tolerance from any predicted pixel
    falseAlarm = pred & (bwdist(tile.gt) > tolerancePixels); % Predicted pixels farther than the tolerance from any road pixel
    classMasks = {found, missed, falseAlarm};

    for q = 1:nClasses
        m = classMasks{q}(:); % Pixels of the class as a column
        pixelCount(q) = pixelCount(q) + nnz(m);
        ndviSum(q) = ndviSum(q) + sum(ndvi(m));
        vegetatedCount(q) = vegetatedCount(q) + nnz(ndvi(m) > 0.5);
        darkCount(q) = darkCount(q) + nnz(brightness(m) < darkThreshold);
        bandSum(q, :) = bandSum(q, :) + sum(Zg(m, :), 1);
    end

    fprintf('Profile %d/%d\n', find(subsetIndex == k), numel(subsetIndex));
end

meanNdvi = ndviSum ./ max(pixelCount, 1); % Mean NDVI of each class
vegetatedFraction = vegetatedCount ./ max(pixelCount, 1); % Fraction of pixels with NDVI > 0.5 in each class
darkFraction = darkCount ./ max(pixelCount, 1); % Fraction of dark pixels in each class
bandProfile = bandSum ./ max(pixelCount, 1); % Mean globally normalized log-bands of each class (nClasses x 8)

fprintf('\nPixel-level error profile of k-means on %d test tiles\n', numel(subsetIndex));
disp(table(pixelCount / 1e6, meanNdvi, vegetatedFraction, darkFraction, 'RowNames', classNames, ...
    'VariableNames', {'megaPixels', 'meanNdvi', 'fracNdviAbove05', 'fracDark'}));
fprintf('Mean globally normalized log-bands (C, B, G, Y, R, RE, N1, N2)\n');
disp(array2table(bandProfile, 'RowNames', classNames, 'VariableNames', {'C', 'B', 'G', 'Y', 'R', 'RE', 'N1', 'N2'}));

save(fullfile(c.resultsDirectory, 'error_analysis_results.mat'), 'descriptorNames', 'correlation', 'strataTables', 'bestId', 'medianId', 'worstId', ...
    'classNames', 'subsetIndex', 'pixelCount', 'meanNdvi', 'vegetatedFraction', 'darkFraction', 'bandProfile');

function groupIndex = tercile_groups(x)
    %TERCILE_GROUPS Assign each value to a tercile (1 = lowest, 3 = highest) of its distribution.
    %   groupIndex = TERCILE_GROUPS(x) ranks the non-NaN values of x (ties get the average rank)
    %   and splits them in three groups of almost equal size. NaN values get NaN.
    %
    %   Input:
    %       x - N x 1 vector of values.
    %
    %   Output:
    %       groupIndex - N x 1 vector with the tercile of each value (NaN for NaN values).

    groupIndex = nan(size(x));
    isValue = ~isnan(x); % Values that can be ranked
    groupIndex(isValue) = ceil(3 * tiedrank(x(isValue)) / nnz(isValue));
end

function T = stratified_summary(results, iVariant, metricIndex, groupIndex, groupLabels, cueNames, iKmeans, iNdvi)
    %STRATIFIED_SUMMARY Mean metric of each cue in groups of tiles and paired k-means vs -NDVI difference.
    %   T = STRATIFIED_SUMMARY(results, iVariant, metricIndex, groupIndex, groupLabels, cueNames, iKmeans, iNdvi)
    %   computes, for each group of test tiles, the number of tiles, the mean of the selected metric
    %   for each cue and the mean and standard error of the per-tile difference between k-means
    %   and -NDVI.
    %
    %   Input:
    %       results     - nCues x nVariants x nTest x nMetrics array of per-tile metrics.
    %       iVariant    - Index of the variant analysed.
    %       metricIndex - Index of the metric analysed.
    %       groupIndex  - nTest x 1 vector with the group (1..numel(groupLabels)) of each tile.
    %       groupLabels - Cell array with the name of each group.
    %       cueNames    - Cell array with the name of each cue.
    %       iKmeans     - Index of k-means in cueNames.
    %       iNdvi       - Index of -NDVI in cueNames.
    %
    %   Output:
    %       T - Table with one row per group and columns nTiles, one mean metric per cue,
    %           kmeansMinusNdvi (mean paired difference) and se (its standard error).

    nGroups = numel(groupLabels);
    nCues = numel(cueNames);
    meanMetric = nan(nGroups, nCues); % Mean metric of each cue in each group
    nTiles = zeros(nGroups, 1); % Number of tiles in each group
    differenceMean = nan(nGroups, 1); % Mean paired difference between k-means and -NDVI
    differenceError = nan(nGroups, 1); % Standard error of the paired difference
    difference = squeeze(results(iKmeans, iVariant, :, metricIndex) - results(iNdvi, iVariant, :, metricIndex)); % Per-tile difference

    for g = 1:nGroups
        inGroup = groupIndex == g; % Tiles of the group
        nTiles(g) = nnz(inGroup);

        for q = 1:nCues
            x = squeeze(results(q, iVariant, :, metricIndex)); % Metric of the cue on each tile
            meanMetric(g, q) = mean(x(inGroup), 'omitnan');
        end

        differenceMean(g) = mean(difference(inGroup), 'omitnan');
        differenceError(g) = std(difference(inGroup), 'omitnan') / sqrt(max(nnz(inGroup), 1));
    end

    T = array2table([nTiles, meanMetric, differenceMean, differenceError], 'RowNames', groupLabels, ...
        'VariableNames', [{'nTiles'}, matlab.lang.makeValidName(cueNames), {'kmeansMinusNdvi', 'se'}]);
end
