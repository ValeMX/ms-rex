%% kmeans_cue.m
clear; close all; clc;
c = config();

%% Load the development tile IDs and initialize parameters for the spectral cue comparison

load(fullfile(c.resultsDirectory, 'split.mat'), 'devIds');

rng(1); % Set the random number generator seed for reproducibility of the pixel sampling and of k-means
nTrain = 25; % Number of development tiles used for training (same split as rank_lda.m)
trainIds = devIds(1:nTrain); % Development tiles used to estimate the Fisher weights and the k-means clusters
teIds = devIds(nTrain + 1:end); % Development tiles used for the evaluation (name kept for compatibility with final_dev.m)
nTest = numel(teIds); % Number of evaluation tiles
Ks = [6 10 16]; % Numbers of k-means clusters to evaluate
nSamples = 8000; % Number of valid pixels sampled uniformly from each training tile
fractions = [0.04 0.06 0.08 0.10 0.12 0.15 0.18 0.22 0.28 0.35]; % Fractions of valid pixels predicted as road for the thresholded cues
cueNames = {'-NDVI', 'Fisher (per tile)', 'Fisher (global)'}; % Names of the thresholded cues
nCues = numel(cueNames);
nFractions = numel(fractions);
nBands = 8; % Number of spectral bands of the PS-MS tiles

%% Build the training sample: valid pixels sampled uniformly from each training tile

Xlog = zeros(0, nBands); % Log-bands of the sampled pixels
y = false(0, 1); % Labels of the sampled pixels (true for road, false for background)
tileIndex = zeros(0, 1); % Index k of the training tile each sampled pixel comes from
tileMean = zeros(nTrain, nBands); % Mean of the log-bands over the valid pixels of each training tile
tileStd = zeros(nTrain, nBands); % Standard deviation of the log-bands over the valid pixels of each training tile

for k = 1:nTrain
    tile = load_tile(trainIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    Xr = reshape(log(tile.A + 1), [], nBands); % Log-bands as a 2D array [N x 8]
    v = tile.valid(:); % Valid pixels as a column vector
    tileMean(k, :) = mean(Xr(v, :), 1);
    tileStd(k, :) = std(Xr(v, :), 0, 1);
    idx = find(v); % Indices of the valid pixels
    idx = idx(randperm(numel(idx), min(nSamples, numel(idx)))); % Randomly sample up to nSamples valid pixels
    Xlog = [Xlog; Xr(idx, :)]; %#ok<AGROW>
    y = [y; tile.gt(idx)]; %#ok<AGROW>
    tileIndex = [tileIndex; k * ones(numel(idx), 1)]; %#ok<AGROW>
    fprintf('Sample %d/%d\n', k, nTrain);
end

globalMean = mean(Xlog, 1); % Global mean of the log-bands over the training sample
globalStd = std(Xlog, 0, 1); % Global standard deviation of the log-bands over the training sample
Zg = (Xlog - globalMean) ./ globalStd; % Globally normalized log-bands
Zt = (Xlog - tileMean(tileIndex, :)) ./ tileStd(tileIndex, :); % Per-tile normalized log-bands
wTile = fisher_weights(Zt, y); % Fisher weights for the per-tile normalization
wGlobal = fisher_weights(Zg, y); % Fisher weights for the global normalization

%% Cluster the globally normalized log-bands with k-means and rank the clusters by their fraction of road pixels

C = cell(1, numel(Ks)); % Cluster centroids for each K
ord = cell(1, numel(Ks)); % Cluster indices sorted by decreasing fraction of road pixels, for each K

for ik = 1:numel(Ks)
    K = Ks(ik);
    [idx, centroids] = kmeans(Zg, K, 'Replicates', 5, 'MaxIter', 300, 'Display', 'off');
    roadFraction = accumarray(idx, double(y), [K 1], @mean, 0); % Fraction of road pixels in each cluster
    [~, o] = sort(roadFraction, 'descend');
    C{ik} = centroids;
    ord{ik} = o;
    fprintf('K=%d: fraction of road pixels per cluster, in decreasing order: %s\n', K, mat2str(roadFraction(o)', 2));
end

% Model parameters needed to compute the cues on new tiles (field names kept for compatibility with final_dev.m):
%   gmu, gsd : global mean and standard deviation of the log-bands (1 x 8)
%   w_t, w_g : Fisher weights for the per-tile and the global normalization (8 x 1)
%   C        : k-means centroids for each K (cell array of K x 8 matrices)
P.gmu = globalMean;
P.gsd = globalStd;
P.w_t = wTile;
P.w_g = wGlobal;
P.C = C;

%% Compute, for each thresholded cue, the thresholds that predict the same fraction of valid pixels (no labels used)

pool = cell(1, nCues); % Sampled cue values of the valid pixels across all evaluation tiles

for k = 1:nTest
    tile = load_tile(teIds(k), false); % Load the tile without the ground truth (not needed for the thresholds)
    S = cue_maps(tile, P, false); % Compute the thresholded cue maps

    for j = 1:nCues
        x = S(:, :, j); % Cue values for cue j in the current tile
        x = x(tile.valid); % Keep only the valid pixels
        pool{j} = [pool{j}; x(1:20:end)]; % Keep 1 out of every 20 valid pixels to reduce the size of the pool
    end

    fprintf('Thresholds %d/%d\n', k, nTest);
end

thresholds = zeros(nCues, nFractions); % Threshold of each cue for each fraction of predicted pixels

for j = 1:nCues
    for i = 1:nFractions, thresholds(j, i) = quantile(pool{j}, 1 - fractions(i)); end
end

%% Evaluate the cues on the tiles not used for training

resultsCue = zeros(nCues, nFractions, nTest, 3); % Dimensions: nCues x nFractions x nTest x 3 metrics (rPrecision, rRecall, rF1)
resultsKmeans = cell(1, numel(Ks)); % For each K: K x nTest x 4 metrics (rPrecision, rRecall, rF1, fraction of predicted pixels)
for ik = 1:numel(Ks), resultsKmeans{ik} = zeros(Ks(ik), nTest, 4); end

for k = 1:nTest
    tile = load_tile(teIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    tolerancePixels = c.tolerance / pixel_size(tile.R); % Tolerance in pixels for the tile, calculated based on the pixel size in meters
    [S, L] = cue_maps(tile, P, true); % Compute the thresholded cue maps and the k-means label maps

    % Thresholded cues
    for j = 1:nCues

        for i = 1:nFractions
            pred = (S(:, :, j) >= thresholds(j, i)) & tile.valid; % Binary mask of the valid pixels above the threshold of cue j
            rm = relaxed_metrics(pred, tile.gt, tile.valid, tolerancePixels); % Relaxed precision, recall and F1 score
            resultsCue(j, i, k, :) = [rm.rPrecision, rm.rRecall, rm.rF1];
        end

    end

    % k-means: predict as road the first jj clusters in decreasing order of fraction of road pixels
    for ik = 1:numel(Ks)
        labels = L(:, :, ik);

        for jj = 1:Ks(ik)
            pred = ismember(labels, ord{ik}(1:jj)) & tile.valid; % Binary mask of the valid pixels in the top-jj clusters
            rm = relaxed_metrics(pred, tile.gt, tile.valid, tolerancePixels); % Relaxed precision, recall and F1 score
            resultsKmeans{ik}(jj, k, :) = [rm.rPrecision, rm.rRecall, rm.rF1, nnz(pred) / nnz(tile.valid)];
        end

    end

    fprintf('Evaluation %d/%d\n', k, nTest);
end

%% Plot the mean relaxed precision-recall curves and display the best operating points

Mc = squeeze(mean(resultsCue, 3, 'omitnan')); % nCues x nFractions x 3 matrix of mean metrics (rPrecision, rRecall, rF1)
figure;
hold on;
grid on;

for j = 1:nCues
    plot(squeeze(Mc(j, :, 2)), squeeze(Mc(j, :, 1)), '-o', 'LineWidth', 1.5, 'DisplayName', cueNames{j});
    [bestRF1, iBest] = max(Mc(j, :, 3)); % Best mean relaxed F1 score over the fractions of predicted pixels
    fprintf('%-18s best rF1 %.3f at %.0f%% of predicted pixels\n', cueNames{j}, bestRF1, 100 * fractions(iBest));
end

for ik = 1:numel(Ks)
    Mk = squeeze(mean(resultsKmeans{ik}, 2, 'omitnan')); % K x 4 matrix of mean metrics (rPrecision, rRecall, rF1, fraction of predicted pixels)
    plot(Mk(:, 2), Mk(:, 1), '--s', 'LineWidth', 1.2, 'DisplayName', sprintf('k-means K=%d', Ks(ik)));
    fprintf('\nk-means K=%d\n', Ks(ik));
    disp(array2table([(1:Ks(ik))', Mk(:, 4), Mk(:, 1), Mk(:, 2), Mk(:, 3)], ...
        'VariableNames', {'nClusters', 'predFrac', 'rPrec', 'rRec', 'rF1'}));
end

xlabel('Relaxed recall');
ylabel('Relaxed precision');
legend('Location', 'northeast');
title('Spectral cues compared (tiles not used for training)');
save(fullfile(c.resultsDirectory, 'kmeans_cue_results.mat'), 'resultsCue', 'resultsKmeans', 'fractions', 'thresholds', 'Ks', 'P', 'ord', 'teIds');

function [S, L] = cue_maps(tile, P, withLabels)
    %CUE_MAPS Compute the spectral cue maps and the k-means label maps for a tile.
    %   [S, L] = CUE_MAPS(tile, P, withLabels) computes the three thresholded
    %   spectral cues (-NDVI, per-tile Fisher score, global Fisher score) and,
    %   if requested, the k-means label map for each number of clusters.
    %
    %   Input:
    %       tile       - Tile struct returned by LOAD_TILE (fields A and valid are used).
    %       P          - Model parameters struct with fields:
    %                      gmu, gsd : global mean and standard deviation of the log-bands (1 x 8).
    %                      w_t      : Fisher weights for the per-tile normalization (8 x 1).
    %                      w_g      : Fisher weights for the global normalization (8 x 1).
    %                      C        : cell array of k-means centroids (K x 8 each).
    %       withLabels - Logical flag: if true, the k-means label maps are computed.
    %
    %   Output:
    %       S - H x W x 3 single array of cue maps: -NDVI, per-tile Fisher score, global Fisher score.
    %       L - H x W x numel(P.C) uint8 array of k-means labels (empty if withLabels is false).

    [H, W, nBands] = size(tile.A);
    Zg = (reshape(log(tile.A + 1), [], nBands) - P.gmu) ./ P.gsd; % Globally normalized log-bands as a 2D array [N x 8]
    indices = compute_indices(tile.A); % Spectral indices (the first one is NDVI)

    S = zeros(H, W, 3, 'single');
    S(:, :, 1) = -indices(:, :, 1); % -NDVI
    S(:, :, 2) = fisher_score(tile.A, tile.valid, P.w_t); % Fisher score with per-tile normalization
    S(:, :, 3) = reshape(Zg * P.w_g, H, W); % Fisher score with global normalization
    L = [];

    if withLabels
        nK = numel(P.C);
        L = zeros(H, W, nK, 'uint8');

        % Assign each pixel to the nearest centroid for each number of clusters
        for ik = 1:nK
            L(:, :, ik) = reshape(assign_clusters(Zg, P.C{ik}), H, W);
        end

    end

end
