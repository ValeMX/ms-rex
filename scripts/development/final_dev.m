%% final_dev.m
clear; close all; clc;
c = config();

%% Load the k-means model and initialize parameters for the refinement of the k-means cue

load(fullfile(c.resultsDirectory, 'kmeans_cue_results.mat'), 'P', 'ord', 'Ks', 'teIds'); % Model parameters, cluster ranking and evaluation tiles saved by kmeans_cue.m

K = 16; % Number of k-means clusters to use
ik = find(Ks == K); % Index of the selected K in the saved model
nTest = numel(teIds); % Number of evaluation tiles (development tiles not used for training)
minArea = 100; % Minimum area of connected components to keep when cleaning the predicted masks
minBranch = 20; % Minimum length of branches in the skeleton (centerline metrics and Hough transform)
lClose = 25; % Length of the linear structuring element for the directional closing (as in stage2_search.m)
lOpen = 60; % Length of the linear structuring element for the directional opening
radius = 35; % Radius of the disk used by the white top-hat (best value of stage3_search.m; stage4-6 use 55)
minLen = 40; % Minimum length of the Hough segments (smallest value tested in stage5_hough.m)
fillGap = 50; % Maximum gap between collinear Hough segments to merge them (largest value tested in stage5_hough.m)
rLine = 12; % Radius of the disk used to dilate the detected Hough lines
rHybrid = 20; % Maximum distance from the detected Hough lines of the pixels kept in the hybrid variant
variantNames = {'k-means j=2', 'k-means j=3', 'j=2 + closing', 'j=2 + line opening', ...
                    'j=2 + top-hat', 'j=2 + Hough lines', 'j=2 + Hough hybrid'};
nVariants = numel(variantNames);

%% Evaluate each variant on the evaluation tiles

results = zeros(nVariants, nTest, 4); % Dimensions: nVariants x nTest x 4 metrics (rF1, rPrecision, rRecall, quality)

for k = 1:nTest
    tile = load_tile(teIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    tolerancePixels = c.tolerance / pixel_size(tile.R); % Tolerance in pixels for the tile, calculated based on the pixel size in meters
    Zg = (reshape(log(tile.A + 1), [], 8) - P.gmu) ./ P.gsd; % Globally normalized log-bands as a 2D array [N x 8]
    labels = reshape(assign_clusters(Zg, P.C{ik}), size(tile.valid)); % k-means label of each pixel

    pred2 = ismember(labels, ord{ik}(1:2)) & tile.valid; % Top-2 clusters by fraction of road pixels
    pred3 = ismember(labels, ord{ik}(1:3)) & tile.valid; % Top-3 clusters by fraction of road pixels
    mask2 = clean_mask(pred2, tile.valid, struct('minArea', minArea)); % Top-2 clusters, area filtering only
    mask3 = clean_mask(pred3, tile.valid, struct('minArea', minArea)); % Top-3 clusters, area filtering only
    maskClose = clean_mask(mask2, tile.valid, struct('minArea', minArea, 'lClose', lClose)); % Directional closing
    maskOpen = clean_mask(mask2, tile.valid, struct('minArea', minArea, 'lOpen', lOpen)); % Directional opening
    maskTopHat = clean_mask(mask2, tile.valid, struct('minArea', minArea, 'radius', radius)); % White top-hat
    lines = hough_lines_mask(mask2, minLen, fillGap, minBranch); % Hough segments detected on the skeleton of the top-2 mask
    maskLines = imdilate(lines, strel('disk', rLine)) & tile.valid; % Dilated Hough segments
    maskHybrid = mask2 & imdilate(lines, strel('disk', rHybrid)); % Top-2 mask restricted to the neighborhood of the Hough segments
    masks = {mask2, mask3, maskClose, maskOpen, maskTopHat, maskLines, maskHybrid};

    for v = 1:nVariants
        results(v, k, :) = evaluate(masks{v}, tile, tolerancePixels, minBranch);
    end

    fprintf('Evaluation %d/%d\n', k, nTest);
end

%% Aggregate the results and compare each variant with the k-means j=2 baseline

base = squeeze(results(1, :, :)); % nTest x 4 matrix of metrics of the baseline (k-means j=2)
rows = cell(nVariants, 10);

for v = 1:nVariants
    x = squeeze(results(v, :, :)); % nTest x 4 matrix of metrics of the current variant
    dR = x(:, 1) - base(:, 1); % Per-tile difference in relaxed F1 score with respect to the baseline
    dQ = x(:, 4) - base(:, 4); % Per-tile difference in centerline quality with respect to the baseline
    rows(v, :) = {variantNames{v}, mean(x(:, 1), 'omitnan'), mean(x(:, 2), 'omitnan'), mean(x(:, 3), 'omitnan'), mean(x(:, 4), 'omitnan'), ...
                                   mean(dR, 'omitnan'), std(dR, 'omitnan') / sqrt(nTest), sum(dR > 0), mean(dQ, 'omitnan'), std(dQ, 'omitnan') / sqrt(nTest)};
end

T = cell2table(rows, 'VariableNames', {'variant', 'rF1', 'rPrec', 'rRec', 'Quality', ...
                            'dRF1', 'dRF1_se', 'winsRF1', 'dQ', 'dQ_se'});
disp(T);
save(fullfile(c.resultsDirectory, 'final_dev_results.mat'), 'T', 'results', 'variantNames');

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
    %       m - 1 x 4 vector of metrics:
    %             m(1) : Relaxed F1 score
    %             m(2) : Relaxed precision
    %             m(3) : Relaxed recall
    %             m(4) : Centerline quality

    rm = relaxed_metrics(pred, tile.gt, tile.valid, tolerancePixels);
    cm = centerline_metrics(pred, tile.cl, tile.valid, tolerancePixels, minBranch);
    m = [rm.rF1, rm.rPrecision, rm.rRecall, cm.quality];
end
