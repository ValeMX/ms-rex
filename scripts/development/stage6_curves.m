%% stage6_curves.m
clear; close all; clc;
c = config();

%% Load the development tile IDs and the Fisher weights, and initialize parameters for the relaxed precision-recall curves

load(fullfile(c.resultsDirectory, 'split.mat'), 'devIds');
load(fullfile(c.resultsDirectory, 'fisher_w.mat'), 'w8', 'nTrain'); % Fisher weights and number of training tiles, saved by rank_lda.m

evalIds = devIds(nTrain + 1:end); % Development tiles never used to estimate the Fisher weights
nUse = numel(evalIds); % Number of development tiles to use for the evaluation
fractions = [0.04 0.06 0.08 0.10 0.12 0.15 0.18 0.22 0.28 0.35]; % Fractions of valid pixels predicted as road (one point of the curve each)
featureNames = {'-NDVI', 'Fisher', '-NDVI z'}; % '-NDVI z' is -NDVI standardized with the statistics of the valid pixels of each tile
nFeatures = numel(featureNames);
nFractions = numel(fractions);

D = struct('F', cell(nUse, 1), 'gt', [], 'valid', [], 'tolerancePixels', []);

%% Load the evaluation tiles, compute the features, and store the ground truth and valid masks for each tile

for k = 1:nUse
    tile = load_tile(evalIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    S = compute_indices(tile.A); % Compute spectral indices for the tile's multispectral image
    negNdvi = -S(:, :, 1); % -NDVI
    negNdviZ = (negNdvi - mean(negNdvi(tile.valid))) / std(negNdvi(tile.valid)); % -NDVI standardized on the valid pixels of the tile
    D(k).F = single(cat(3, negNdvi, fisher_score(tile.A, tile.valid, w8), negNdviZ)); % Store the features for the tile: -NDVI, Fisher score, standardized -NDVI
    D(k).gt = tile.gt; % Store the ground truth mask for the tile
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

%% Evaluate each feature at each threshold with the relaxed metrics (no morphological filtering)

results = zeros(nFeatures, nFractions, nUse, 3); % Dimensions: nFeatures x nFractions x nUse x 3 metrics (rPrecision, rRecall, rF1)

for k = 1:nUse
    d = D(k);

    for j = 1:nFeatures

        for i = 1:nFractions
            pred = (d.F(:, :, j) >= thresholds(j, i)) & d.valid; % Binary mask of the valid pixels above the threshold of feature j
            rm = relaxed_metrics(pred, d.gt, d.valid, d.tolerancePixels); % Relaxed precision, recall and F1 score
            results(j, i, k, :) = [rm.rPrecision, rm.rRecall, rm.rF1];
        end

    end

    fprintf('Evaluation %d/%d\n', k, nUse);
end

%% Plot the mean relaxed precision-recall curves and print the paired differences in relaxed F1 score

M = squeeze(mean(results, 3, 'omitnan')); % nFeatures x nFractions x 3 matrix of mean metrics (rPrecision, rRecall, rF1)
figure;
hold on;
grid on;

for j = 1:nFeatures
    plot(squeeze(M(j, :, 2)), squeeze(M(j, :, 1)), '-o', 'LineWidth', 1.5, 'DisplayName', featureNames{j});
end

xlabel('Relaxed recall');
ylabel('Relaxed precision');
legend('Location', 'northeast');
title('Relaxed precision-recall curves (tiles not used to estimate the weights)');

% Paired differences Fisher - (-NDVI) in relaxed F1 score for each fraction of predicted pixels
for i = 1:nFractions
    dR = squeeze(results(2, i, :, 3) - results(1, i, :, 3)); % Per-tile difference in relaxed F1 score
    fprintf('predicted %.2f | rF1 -NDVI %.3f, Fisher %.3f | diff %+.3f (se %.3f) | Fisher better in %d/%d\n', ...
        fractions(i), mean(results(1, i, :, 3), 'omitnan'), mean(results(2, i, :, 3), 'omitnan'), ...
        mean(dR, 'omitnan'), std(dR, 'omitnan') / sqrt(nUse), sum(dR > 0), nUse);
end

fprintf('\n');

% Paired differences Fisher - (standardized -NDVI) in relaxed F1 score for each fraction of predicted pixels
for i = 1:nFractions
    dR = squeeze(results(2, i, :, 3) - results(3, i, :, 3)); % Per-tile difference in relaxed F1 score
    fprintf('predicted %.2f | rF1 -NDVI z %.3f, Fisher %.3f | diff %+.3f (se %.3f)\n', ...
        fractions(i), mean(results(3, i, :, 3), 'omitnan'), mean(results(2, i, :, 3), 'omitnan'), ...
        mean(dR, 'omitnan'), std(dR, 'omitnan') / sqrt(nUse));
end

save(fullfile(c.resultsDirectory, 'stage6_curves.mat'), 'results', 'fractions', 'thresholds', 'evalIds', 'featureNames');
