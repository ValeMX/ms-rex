%% stage6_fisher.m
clear; close all; clc;
c = config();

%% Load the development tile IDs and the Fisher weights, and initialize parameters for the comparison

% This stage compares the Fisher discriminant score (8 per-tile standardized log-bands,
% weights estimated by rank_lda.m) against -NDVI as the spectral cue of stage B, at equal
% fractions of predicted pixels, with and without morphological filtering.
load(fullfile(c.resultsDirectory, 'split.mat'), 'devIds');
load(fullfile(c.resultsDirectory, 'fisher_w.mat'), 'w8', 'nTrain'); % Fisher weights and number of training tiles, saved by rank_lda.m

evalIds = devIds(nTrain + 1:end); % Development tiles never used to estimate the Fisher weights
nUse = numel(evalIds); % Number of development tiles to use for the evaluation
fractions = [0.18 0.28]; % Fractions of valid pixels predicted as road, used to set equal-coverage thresholds for each feature
minArea = 100; % Minimum area of connected components to keep when cleaning the predicted masks
minBranch = 20; % Minimum length of branches in the skeleton for centerline metrics
radius = 55; % Radius of the disk used by the white top-hat in clean_mask (same as stage4_shape.m and stage5_hough.m)
lOpen = 60; % Length of the linear structuring element for the directional opening in clean_mask
featureNames = {'-NDVI', 'Fisher'}; % Names of the features to compare
nFeatures = numel(featureNames);
nFractions = numel(fractions);

% Cleaning parameters: v = 1 area filtering only, v = 2 area filtering + white top-hat + directional opening
pv = {struct('minArea', minArea, 'radius', 0, 'lClose', 0, 'lOpen', 0), ...
          struct('minArea', minArea, 'radius', radius, 'lClose', 0, 'lOpen', lOpen)};

D = struct('F', cell(nUse, 1), 'gt', [], 'cl', [], 'valid', [], 'tolerancePixels', []);

%% Load the evaluation tiles, compute the features, and store the ground truth and valid masks for each tile

for k = 1:nUse
    tile = load_tile(evalIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    S = compute_indices(tile.A); % Compute spectral indices for the tile's multispectral image
    D(k).F = single(cat(3, -S(:, :, 1), fisher_score(tile.A, tile.valid, w8))); % Store the features for the tile: -NDVI and Fisher score
    D(k).gt = tile.gt; % Store the ground truth mask for the tile
    D(k).cl = tile.cl; % Store the centerline mask for the tile
    D(k).valid = tile.valid; % Store the valid mask for the tile (indicating valid pixels)
    D(k).tolerancePixels = c.tolerance / pixel_size(tile.R); % Store the tolerance in pixels for the tile, calculated based on the pixel size in meters
    fprintf('Loaded %d/%d\n', k, nUse);
end

%% Compute, for each feature, the thresholds that predict the same fraction of valid pixels

pool = cell(1, nFeatures); % Sampled feature values of the valid pixels across all evaluation tiles

for k = 1:nUse

    for j = 1:nFeatures
        x = D(k).F(:, :, j); % Feature values for feature j in the current tile
        x = x(D(k).valid); % Keep only the valid pixels
        pool{j} = [pool{j}; x(1:20:end)]; % Keep 1 out of every 20 valid pixels to reduce the size of the pool
    end

end

thresholds = zeros(nFeatures, nFractions); % Threshold of each feature for each fraction of predicted pixels

for j = 1:nFeatures
    for i = 1:nFractions, thresholds(j, i) = quantile(pool{j}, 1 - fractions(i)); end
end

%% Evaluate each feature at each threshold, without (v = 1) and with (v = 2) morphological filtering

% Dimensions: nFeatures x nFractions x 2 (filtering option) x nUse x 4 metrics (rF1, rPrecision, rRecall, quality)
results = zeros(nFeatures, nFractions, 2, nUse, 4);

for k = 1:nUse
    d = D(k);

    for j = 1:nFeatures

        for i = 1:nFractions
            pred0 = d.F(:, :, j) >= thresholds(j, i); % Binary mask of the pixels above the threshold of feature j

            for v = 1:2
                pred = clean_mask(pred0, d.valid, pv{v}); % Clean the predicted mask with the parameters of filtering option v
                rm = relaxed_metrics(pred, d.gt, d.valid, d.tolerancePixels); % Relaxed precision, recall and F1 score
                cm = centerline_metrics(pred, d.cl, d.valid, d.tolerancePixels, minBranch); % Centerline completeness, correctness and quality
                results(j, i, v, k, :) = [rm.rF1, rm.rPrecision, rm.rRecall, cm.quality];
            end

        end

    end

    fprintf('Evaluation %d/%d\n', k, nUse);
end

%% Aggregate the results: mean metrics for each feature (T1) and paired differences Fisher - (-NDVI) (T2)

rows = {};

for i = 1:nFractions

    for v = 1:2

        for j = 1:nFeatures
            x = squeeze(results(j, i, v, :, :)); % nUse x 4 matrix of metrics (rF1, rPrecision, rRecall, quality)
            rows(end + 1, :) = {featureNames{j}, fractions(i), v == 2, mean(x(:, 1), 'omitnan'), ...
                                                 std(x(:, 1), 'omitnan') / sqrt(nUse), mean(x(:, 2), 'omitnan'), mean(x(:, 3), 'omitnan'), ...
                                                 mean(x(:, 4), 'omitnan'), std(x(:, 4), 'omitnan') / sqrt(nUse)}; %#ok<SAGROW>
        end

    end

end

T1 = cell2table(rows, 'VariableNames', {'feature', 'predFrac', 'filtered', ...
                             'rF1', 'rF1_se', 'rPrec', 'rRec', 'Quality', 'Q_se'});
disp(T1);

rowsPaired = {};

for i = 1:nFractions

    for v = 1:2
        dR = squeeze(results(2, i, v, :, 1) - results(1, i, v, :, 1)); % Per-tile difference in relaxed F1 score (Fisher - (-NDVI))
        dQ = squeeze(results(2, i, v, :, 4) - results(1, i, v, :, 4)); % Per-tile difference in centerline quality (Fisher - (-NDVI))
        rowsPaired(end + 1, :) = {fractions(i), v == 2, mean(dR, 'omitnan'), std(dR, 'omitnan') / sqrt(nUse), sum(dR > 0), ...
                                      mean(dQ, 'omitnan'), std(dQ, 'omitnan') / sqrt(nUse), sum(dQ > 0)}; %#ok<SAGROW>
    end

end

T2 = cell2table(rowsPaired, 'VariableNames', {'predFrac', 'filtered', 'dRF1', 'dRF1_se', ...
                                   'winsRF1', 'dQ', 'dQ_se', 'winsQ'});
disp(T2);
save(fullfile(c.resultsDirectory, 'stage6_results.mat'), 'T1', 'T2', 'results', 'thresholds', 'fractions', 'evalIds');

%% Visualize the two features on the first evaluation tile (largest fraction of predicted pixels, no filtering)

iShow = nFractions; % Index of the fraction of predicted pixels to visualize
d = D(1);
figure;
tiledlayout(1, 2, 'TileSpacing', 'compact');

nexttile;
imshowpair(d.F(:, :, 1) >= thresholds(1, iShow), d.gt);
title('-NDVI');

nexttile;
imshowpair(d.F(:, :, 2) >= thresholds(2, iShow), d.gt);
title('Fisher');

sgtitle(sprintf('%.0f%% of pixels predicted. Green = prediction, Magenta = GT, White = agreement', 100 * fractions(iShow)));
