%% rank_lda.m
clear; close all; clc;
c = config();

%% Load the development tile IDs and initialize parameters for the Fisher discriminant estimation

load(fullfile(c.resultsDirectory, 'split.mat'), 'devIds');

nUse = 40; % Number of development tiles to sample pixels from
nTrain = 25; % Number of development tiles used to estimate the Fisher weights (devIds(1:nTrain)); the others are used to evaluate the AUC
nPixels = 4000; % Number of road and background pixels to sample per tile
rng(1); % Set the random number generator seed for reproducibility of the pixel sampling
bandNames = {'C', 'B', 'G', 'Y', 'R', 'RE', 'N1', 'N2'};
nBands = numel(bandNames);
X = zeros(0, nBands + 1); % Sampled features: 8 per-tile standardized log-bands and -NDVI
Y = false(0, 1); % Labels of the sampled pixels (true for road, false for background)
tileIndex = zeros(0, 1); % Index k of the development tile each sampled pixel comes from

%% Loop through each development tile, standardize the log-bands, sample road and background pixels and store their features

for k = 1:nUse
    tile = load_tile(devIds(k)); % Load the tile with the specified ID and its corresponding ground truth
    S = compute_indices(tile.A); % Compute spectral indices for the tile's multispectral image
    Lg = log(tile.A + 1); % Logarithmic transform of the radiance values (same feature space as fisher_score)
    Z = zeros(size(Lg)); % Per-tile standardized log-bands

    % Standardize each log-band with the mean and standard deviation of the valid pixels of the tile
    for b = 1:nBands
        x = Lg(:, :, b);
        xv = x(tile.valid);
        Z(:, :, b) = (x - mean(xv)) / std(xv);
    end

    road = imerode(tile.gt, strel('disk', 3)) & tile.valid; % Erode the ground truth mask to avoid edge pixels and ensure valid pixels
    background = tile.valid & ~imdilate(tile.gt, strel('disk', 8)); % Background pixels are valid pixels that are not near the road (dilated by 8 pixels)
    ir = find(road); % Indices of road pixels
    ib = find(background); % Indices of background pixels
    if numel(ir) < 50 || numel(ib) < 50, continue; end % Skip tiles with too few road or background pixels
    ir = ir(randperm(numel(ir), min(nPixels, numel(ir)))); % Randomly sample up to nPixels road pixels
    ib = ib(randperm(numel(ib), min(nPixels, numel(ib)))); % Randomly sample up to nPixels background pixels
    idx = [ir; ib]; % Indices of sampled pixels (road and background)

    Zr = reshape(Z, [], nBands); % Reshape the standardized log-bands to a 2D array [N x 8]
    negNdvi = -S(:, :, 1); % -NDVI, used as reference feature
    X = [X; Zr(idx, :), negNdvi(idx)]; %#ok<AGROW>
    Y = [Y; true(numel(ir), 1); false(numel(ib), 1)]; %#ok<AGROW>
    tileIndex = [tileIndex; k * ones(numel(idx), 1)]; %#ok<AGROW>
    fprintf('%d/%d\n', k, nUse);
end

%% Estimate the Fisher weights on the training tiles and evaluate the AUC on the remaining tiles

isTrain = tileIndex <= nTrain; % Pixels from the tiles used to estimate the weights
isTest = ~isTrain; % Pixels from the tiles never used to estimate the weights
w8 = fisher_weights(X(isTrain, 1:nBands), Y(isTrain)); % Fisher weights on the 8 standardized log-bands only
w9 = fisher_weights(X(isTrain, 1:nBands + 1), Y(isTrain)); % Fisher weights on the 8 standardized log-bands and -NDVI

fprintf('\nAUC on the tiles not used to estimate the weights:\n');
fprintf('  -NDVI                 : %.3f\n', auc_score(X(isTest, nBands + 1), Y(isTest)));
fprintf('  Fisher, 8 bands       : %.3f\n', auc_score(X(isTest, 1:nBands) * w8, Y(isTest)));
fprintf('  Fisher, 8 bands + NDVI: %.3f\n', auc_score(X(isTest, 1:nBands + 1) * w9, Y(isTest)));
fprintf('\nFisher weights (8 bands, unit norm):\n');
disp(array2table((w8 / norm(w8))', 'VariableNames', bandNames));

% Save the weights for stage6_fisher.m and stage6_curves.m. 'nTrain' identifies the
% training tiles (devIds(1:nTrain)), so that the following stages evaluate only on unseen tiles.
save(fullfile(c.resultsDirectory, 'fisher_w.mat'), 'w8', 'w9', 'nTrain', 'bandNames');
