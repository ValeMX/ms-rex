%% final_test.m
clear; close all; clc;
c = config();

%% Load the development and test tile IDs and initialize parameters for the final evaluation

% This script trains the spectral cues on the development tiles, calibrates their operating points
% on the development tiles only, and evaluates them once on the test set. Four cues are compared:
%   -REI, -NDVI and the Fisher score with global normalization of the log-bands, thresholded at
%   the calibrated fraction of predicted pixels and cleaned with the calibrated minimum area;
%   k-means (K = 16) on the globally normalized log-bands, with the top-j clusters by fraction of
%   road pixels predicted as road.
% Each cue is evaluated alone ('base') and followed by the post-processing steps of the
% development stages ('+morphology', '+Hough lines', '+Hough hybrid').
load(fullfile(c.resultsDirectory, 'split.mat'), 'devIds', 'testIds');

rng(1); % Set the random number generator seed for reproducibility of the pixel sampling and of k-means
K = 16; % Number of k-means clusters
nSamples = 8000; % Number of valid pixels sampled uniformly from each development tile for training
minBranch = 20; % Minimum length of branches in the skeleton for centerline metrics
jMax = 6; % Maximum number of top k-means clusters tested during calibration
fractions = [0.04 0.06 0.08 0.10 0.12 0.15 0.18 0.22 0.28 0.35]; % Fractions of predicted pixels tested during calibration for the thresholded cues
areaList = [0 25 100]; % Minimum areas of connected components tested during calibration for every cue (thresholded cues and k-means)
radius = 35; % Radius of the disk used by the white top-hat in the '+morphology' variant (as in final_dev.m)
lOpen = 60; % Length of the linear structuring element for the directional opening in the '+morphology' variant
minLen = 40; % Minimum length of the Hough segments
fillGap = 50; % Maximum gap between collinear Hough segments to merge them
rLine = 12; % Radius of the disk used to dilate the detected Hough lines
rHybrid = 20; % Maximum distance from the detected Hough lines of the pixels kept in the hybrid variant
calibrationStep = 2; % Calibrate on one development tile every calibrationStep (use 10 for a quick run)
nTest = numel(testIds); % Number of test tiles to evaluate (use 5 for a quick run)
nExamples = 6; % Number of test tiles stored as visual examples
cueNames = {'-REI', '-NDVI', 'Fisher (global)', 'k-means K=16'};
variantNames = {'base', '+morphology', '+Hough lines', '+Hough hybrid'};
nCues = numel(cueNames);
nThresholdedCues = 3; % The first three cues are thresholded, the fourth is k-means
nVariants = numel(variantNames);
nFractions = numel(fractions);

%% Train the cues on the development tiles: global normalization, Fisher weights, k-means clusters and thresholds

Xlog = zeros(0, 8); % Log-bands of the sampled pixels
y = false(0, 1); % Labels of the sampled pixels (true for road, false for background)

for k = 1:numel(devIds)
    tile = load_tile(devIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    Xr = reshape(log(tile.A + 1), [], 8); % Log-bands as a 2D array [N x 8]
    idx = find(tile.valid(:)); % Indices of the valid pixels
    idx = idx(randperm(numel(idx), min(nSamples, numel(idx)))); % Randomly sample up to nSamples valid pixels
    Xlog = [Xlog; Xr(idx, :)]; %#ok<AGROW>
    y = [y; tile.gt(idx)]; %#ok<AGROW>
    fprintf('Sample %d/%d\n', k, numel(devIds));
end

% Model parameters (same field names as kmeans_cue.m):
%   gmu, gsd : global mean and standard deviation of the log-bands (1 x 8)
%   w_g      : Fisher weights for the global normalization (8 x 1)
P.gmu = mean(Xlog, 1);
P.gsd = std(Xlog, 0, 1);
Zg = (Xlog - P.gmu) ./ P.gsd; % Globally normalized log-bands
P.w_g = fisher_weights(Zg, y);

[idxSample, Ck] = kmeans(Zg, K, 'Replicates', 5, 'MaxIter', 300, 'Display', 'off'); % k-means clusters of the globally normalized log-bands
roadFraction = accumarray(idxSample, double(y), [K 1], @mean, 0); % Fraction of road pixels in each cluster
[~, ordK] = sort(roadFraction, 'descend'); % Cluster indices sorted by decreasing fraction of road pixels
fprintf('Fraction of road pixels per cluster, in decreasing order: %s\n', mat2str(roadFraction(ordK)', 2));

% Thresholds of the thresholded cues for each fraction of predicted pixels, computed on the training sample
[Ssample, ~] = cue_scores(exp(Xlog) - 1, P); % Cue values of the sampled pixels (radiance recovered from the log-bands)
thresholds = zeros(nThresholdedCues, nFractions);

for j = 1:nThresholdedCues
    for i = 1:nFractions, thresholds(j, i) = quantile(Ssample(:, j), 1 - fractions(i)); end
end

%% Calibrate the operating point of each cue on the development tiles only

calibrationIds = devIds(1:calibrationStep:end); % Development tiles used for calibration
nCalibration = numel(calibrationIds);
calibrationCue = zeros(nThresholdedCues, nFractions, numel(areaList), nCalibration); % rF1 of each thresholded cue for each fraction, minimum area and tile
calibrationKmeans = zeros(jMax, numel(areaList), nCalibration); % rF1 of k-means for each number of top clusters, minimum area and tile

for k = 1:nCalibration
    tile = load_tile(calibrationIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    tolerancePixels = c.tolerance / pixel_size(tile.R); % Tolerance in pixels for the tile, calculated based on the pixel size in meters
    [S, labels] = tile_maps(tile, P, Ck); % Cue maps and k-means label map of the tile

    % Thresholded cues
    for j = 1:nThresholdedCues

        for i = 1:nFractions
            predCue = (S(:, :, j) >= thresholds(j, i)) & tile.valid; % Binary mask of the valid pixels above the threshold

            for ia = 1:numel(areaList)
                pred = clean_mask(predCue, tile.valid, struct('minArea', areaList(ia)));
                rm = relaxed_metrics(pred, tile.gt, tile.valid, tolerancePixels);
                calibrationCue(j, i, ia, k) = rm.rF1;
            end

        end

    end

    % k-means: top-jj clusters with each minimum area
    for jj = 1:jMax
        predClusters = ismember(labels, ordK(1:jj)) & tile.valid;

        for ia = 1:numel(areaList)
            pred = clean_mask(predClusters, tile.valid, struct('minArea', areaList(ia)));
            rm = relaxed_metrics(pred, tile.gt, tile.valid, tolerancePixels);
            calibrationKmeans(jj, ia, k) = rm.rF1;
        end

    end

    fprintf('Calibration %d/%d\n', k, nCalibration);
end

meanCue = mean(calibrationCue, 4, 'omitnan'); % Mean rF1 of each thresholded cue for each fraction and minimum area
iBest = zeros(nThresholdedCues, 1); % Index of the best fraction of predicted pixels for each thresholded cue
minAreaCue = zeros(nThresholdedCues, 1); % Best minimum area for each thresholded cue
bestRF1 = zeros(nThresholdedCues, 1); % Mean rF1 at the best operating point of each thresholded cue
thresholdBest = zeros(nThresholdedCues, 1); % Calibrated threshold of each thresholded cue

for j = 1:nThresholdedCues
    meanFractionArea = squeeze(meanCue(j, :, :)); % nFractions x nAreas matrix of mean rF1
    [bestRF1(j), iLinearCue] = max(meanFractionArea(:));
    [iBest(j), iArea] = ind2sub(size(meanFractionArea), iLinearCue); % Best fraction and best minimum area
    minAreaCue(j) = areaList(iArea);
    thresholdBest(j) = thresholds(j, iBest(j));
end

meanKmeans = mean(calibrationKmeans, 3, 'omitnan'); % Mean rF1 of k-means for each number of top clusters and minimum area
[~, iLinear] = max(meanKmeans(:));
[jBest, aBest] = ind2sub(size(meanKmeans), iLinear); % Best number of top clusters and best minimum area
minAreaKmeans = areaList(aBest);

for j = 1:nThresholdedCues
    fprintf('%-18s: best fraction %2.0f%%, minArea %d (rF1 %.3f)\n', cueNames{j}, 100 * fractions(iBest(j)), minAreaCue(j), bestRF1(j));
end

fprintf('k-means: %d clusters, minArea %d (rF1 %.3f)\n', jBest, minAreaKmeans, meanKmeans(jBest, aBest));
disp(array2table(meanKmeans, 'VariableNames', cellstr(compose('minArea%d', areaList)), ...
    'RowNames', cellstr(compose('j%d', 1:jMax))));

%% Evaluate the calibrated cues and their post-processing variants on the test set (once)

% Dimensions: nCues x nVariants x nTest x 6 metrics (rF1, rPrecision, rRecall, completeness, correctness, quality)
results = zeros(nCues, nVariants, nTest, 6);

% Per-tile descriptors: number of road segments, fraction of unpaved segments, fraction of residential
% segments, mean number of lanes, road prevalence (road pixels / valid pixels), vegetation fraction (NDVI > 0.5)
tileInfo = zeros(nTest, 6);
examples = struct('id', {}, 'rgb', {}, 'gt', {}, 'cl', {}, 'km', {}, 'hough', {}); % Visual examples of the first nExamples test tiles

for k = 1:nTest
    tile = load_tile(testIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    tolerancePixels = c.tolerance / pixel_size(tile.R); % Tolerance in pixels for the tile, calculated based on the pixel size in meters
    [S, labels] = tile_maps(tile, P, Ck); % Cue maps and k-means label map of the tile
    baseMasks = cell(1, nCues); % Mask of each cue at its calibrated operating point

    for j = 1:nThresholdedCues
        baseMasks{j} = clean_mask((S(:, :, j) >= thresholdBest(j)) & tile.valid, tile.valid, struct('minArea', minAreaCue(j)));
    end

    baseMasks{nCues} = clean_mask(ismember(labels, ordK(1:jBest)) & tile.valid, tile.valid, struct('minArea', minAreaKmeans));
    linesKmeans = []; % Hough lines detected on the k-means mask (stored for the visual examples)

    for q = 1:nCues
        mask0 = baseMasks{q};
        maskMorphology = clean_mask(mask0, tile.valid, struct('minArea', 0, 'radius', radius, 'lOpen', lOpen)); % White top-hat + directional opening
        lines = hough_lines_mask(mask0, minLen, fillGap, minBranch); % Hough segments detected on the skeleton of the base mask
        maskLines = imdilate(lines, strel('disk', rLine)) & tile.valid; % Dilated Hough segments
        maskHybrid = mask0 & imdilate(lines, strel('disk', rHybrid)); % Base mask restricted to the neighborhood of the Hough segments
        masks = {mask0, maskMorphology, maskLines, maskHybrid};

        for v = 1:nVariants
            results(q, v, k, :) = evaluate(masks{v}, tile, tolerancePixels, minBranch);
        end

        if q == nCues, linesKmeans = lines; end
    end

    L = tile.lines; % Road segments of the tile (paved: 2 = unpaved; rtype: 5 = residential)
    negNdvi = S(:, :, 2);
    tileInfo(k, :) = [numel(L), mean([L.paved] == 2), mean([L.rtype] == 5), mean([L.lanes], 'omitnan'), ...
                                                                                      nnz(tile.gt) / nnz(tile.valid), mean(negNdvi(tile.valid) < -0.5)];

    if k <= nExamples
        rgb = double(tile.A(:, :, [5 3 2])); % RGB view (WV-3 bands R = 5, G = 3, B = 2)
        lo = prctile(rgb(:), 2); % 2nd percentile for contrast stretching
        hi = prctile(rgb(:), 98); % 98th percentile for contrast stretching
        examples(end + 1) = struct('id', char(testIds(k)), ...
            'rgb', uint8(255 * min(max((rgb - lo) / (hi - lo), 0), 1)), ...
            'gt', tile.gt, 'cl', tile.cl, 'km', baseMasks{nCues}, 'hough', linesKmeans); %#ok<SAGROW>
    end

    fprintf('Test %d/%d\n', k, nTest);
end

%% Aggregate the results: mean metrics for each cue and variant (Tmain) and paired comparison of the cues with -NDVI (Tcue)

rows = cell(nCues * nVariants, 13);
r = 0;

for q = 1:nCues
    x0 = squeeze(results(q, 1, :, :)); % nTest x 6 matrix of metrics of the 'base' variant of cue q

    for v = 1:nVariants
        x = squeeze(results(q, v, :, :)); % nTest x 6 matrix of metrics of the current variant
        dR = x(:, 1) - x0(:, 1); % Per-tile difference in relaxed F1 score with respect to the 'base' variant
        r = r + 1;
        rows(r, :) = {cueNames{q}, variantNames{v}, mean(x(:, 1), 'omitnan'), std(x(:, 1), 'omitnan') / sqrt(nTest), mean(x(:, 2), 'omitnan'), ...
                                                    mean(x(:, 3), 'omitnan'), mean(x(:, 4), 'omitnan'), mean(x(:, 5), 'omitnan'), mean(x(:, 6), 'omitnan'), std(x(:, 6), 'omitnan') / sqrt(nTest), ...
                                                    mean(dR, 'omitnan'), std(dR, 'omitnan') / sqrt(nTest), sum(dR > 0)};
    end

end

Tmain = cell2table(rows, 'VariableNames', {'cue', 'variant', 'rF1', 'rF1_se', 'rPrec', 'rRec', ...
                                'Compl', 'Corr', 'Quality', 'Q_se', 'dRF1_vs_base', 'dRF1_se', 'wins'});
disp(Tmain);

iNdvi = 2; % Index of -NDVI in cueNames (reference cue)
others = setdiff(1:nCues, iNdvi);
rowsCue = cell(numel(others), 7);
r = 0;

for q = others
    dR = squeeze(results(q, 1, :, 1) - results(iNdvi, 1, :, 1)); % Per-tile difference in relaxed F1 score with respect to -NDVI ('base' variant)
    dQ = squeeze(results(q, 1, :, 6) - results(iNdvi, 1, :, 6)); % Per-tile difference in centerline quality with respect to -NDVI ('base' variant)
    r = r + 1;
    rowsCue(r, :) = {cueNames{q}, mean(dR, 'omitnan'), std(dR, 'omitnan') / sqrt(nTest), sum(dR > 0), ...
                                  mean(dQ, 'omitnan'), std(dQ, 'omitnan') / sqrt(nTest), sum(dQ > 0)};
end

Tcue = cell2table(rowsCue, 'VariableNames', {'cue', 'dRF1_vs_NDVI', 'dRF1_se', 'winsRF1', 'dQ', 'dQ_se', 'winsQ'});
disp(Tcue);
save(fullfile(c.resultsDirectory, 'final_test_results.mat'), 'results', 'tileInfo', 'cueNames', 'variantNames', 'thresholdBest', ...
    'fractions', 'iBest', 'minAreaCue', 'jBest', 'minAreaKmeans', 'P', 'Ck', 'ordK', 'examples', 'testIds', 'nTest', 'Tmain', 'Tcue');

function [S, Zg] = cue_scores(A, P)
    %CUE_SCORES Compute the thresholded cues and the normalized log-bands of a set of pixels.
    %   [S, Zg] = CUE_SCORES(A, P) computes -REI, -NDVI and the Fisher score with
    %   global normalization for each pixel (row) of A.
    %
    %   Input:
    %       A - N x 8 matrix of radiance values (WV-3 band order: C, B, G, Y, R, RE, N1, N2).
    %       P - Model parameters struct with fields:
    %             gmu, gsd : global mean and standard deviation of the log-bands (1 x 8).
    %             w_g      : Fisher weights for the global normalization (8 x 1).
    %
    %   Output:
    %       S  - N x 3 matrix of cue values: -REI, -NDVI, global Fisher score.
    %       Zg - N x 8 matrix of globally normalized log-bands.

    indices = compute_indices(A); % N x 5 matrix of spectral indices (NDVI, NDWI, REI, BAI, Brightness)
    Zg = (log(A + 1) - P.gmu) ./ P.gsd; % Globally normalized log-bands
    S = [-indices(:, 3), -indices(:, 1), Zg * P.w_g];
end

function [S, labels] = tile_maps(tile, P, Ck)
    %TILE_MAPS Compute the cue maps and the k-means label map of a tile.
    %   [S, labels] = TILE_MAPS(tile, P, Ck) applies CUE_SCORES to all the pixels
    %   of the tile and assigns each pixel to the nearest k-means centroid.
    %
    %   Input:
    %       tile - Tile struct returned by LOAD_TILE (field A is used).
    %       P    - Model parameters struct (see CUE_SCORES).
    %       Ck   - K x 8 matrix of k-means centroids in the globally normalized space.
    %
    %   Output:
    %       S      - H x W x 3 single array of cue maps: -REI, -NDVI, global Fisher score.
    %       labels - H x W uint8 array with the index of the nearest centroid.

    [H, W, ~] = size(tile.A);
    [values, Zg] = cue_scores(reshape(tile.A, [], 8), P);
    S = reshape(single(values), H, W, 3);
    labels = reshape(assign_clusters(Zg, Ck), H, W);
end

function m = evaluate(pred, tile, tolerancePixels, minBranch)
    %EVALUATE Evaluate a predicted mask with relaxed and centerline metrics.
    %   m = EVALUATE(pred, tile, tolerancePixels, minBranch) compares the predicted
    %   binary mask 'pred' with the ground truth and centerline masks of the tile.
    %
    %   Input:
    %       pred            - Predicted binary mask (2D logical array).
    %       tile            - Tile struct returned by LOAD_TILE (fields gt, cl and valid are used).
    %       tolerancePixels - Tolerance in pixels for the relaxed and centerline metrics.
    %       minBranch       - Minimum length of the skeleton branches for the centerline metrics.
    %
    %   Output:
    %       m - 1 x 6 vector of metrics:
    %             m(1) : Relaxed F1 score
    %             m(2) : Relaxed precision
    %             m(3) : Relaxed recall
    %             m(4) : Centerline completeness
    %             m(5) : Centerline correctness
    %             m(6) : Centerline quality

    rm = relaxed_metrics(pred, tile.gt, tile.valid, tolerancePixels);
    cm = centerline_metrics(pred, tile.cl, tile.valid, tolerancePixels, minBranch);
    m = [rm.rF1, rm.rPrecision, rm.rRecall, cm.completeness, cm.correctness, cm.quality];
end
