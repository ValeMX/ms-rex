%% rank_ridge.m
clear; close all; clc;
c = config();

%% Load the development tile IDs and initialize parameters for the ridge feature evaluation stage

load(fullfile(c.resultsDirectory, 'split.mat'), 'devIds');

nUse = 20; % Number of development tiles to use for the evaluation
nPer = 4000; % Number of pixels to sample from the road and background classes for each tile
rng(1); % Set the random number generator seed for reproducibility of the pixel sampling process
thick = [12 20 32]; % Expected thickness (in pixels) of the tubular structures enhanced by the ridge filter (fibermetric), one scale per value
featureNames = [{'-NDVI', 'Brightness'}, cellstr(strcat("bright", string(thick))), cellstr(strcat("dark", string(thick)))];
nFeatures = numel(featureNames); % Total number of features to evaluate, including -NDVI, Brightness, and ridge features for both bright and dark polarities at the specified thickness values
X = []; % Array to hold the feature values for the sampled pixels from the road and background classes across all development tiles
Y = false(0, 1); % Array to hold the corresponding class labels (true for road, false for background) for the sampled pixels across all development tiles

%% Load the development tiles, compute the ridge features for both bright and dark polarities at the specified thickness values, sample pixels from the road and background classes, and store the feature values and class labels in the 'X' and 'Y' arrays for evaluation

for k = 1:nUse
    tile = load_tile(devIds(k)); % Load the tile with the specified ID and its corresponding ground truth (if available)
    S = compute_indices(tile.A); % Compute spectral indices for the tile's multispectral image
    L = S(:, :, 5); % Extract the Brightness index from the computed spectral indices for the tile
    lo = prctile(L(tile.valid), 1); % Compute the 1st percentile of the Brightness index values for the valid pixels in the tile to use as a lower bound for normalization
    hi = prctile(L(tile.valid), 99); % Compute the 99th percentile of the Brightness index values for the valid pixels in the tile to use as an upper bound for normalization
    I = min(max((L - lo) / (hi - lo), 0), 1); % Rescale the Brightness index of all the pixels to the range [0, 1] using the computed lower and upper bounds, clipping the values outside this range
    I(~tile.valid) = median(I(tile.valid)); % Set the Brightness index values for the invalid pixels in the tile to the median value of the valid pixels to avoid introducing artifacts in the feature extraction process

    F = zeros([size(I), nFeatures], 'single'); % Initialize the feature maps of the current tile (one channel per feature)
    F(:, :, 1) = -S(:, :, 1); % Store the negative NDVI in the first channel of the feature maps
    F(:, :, 2) = L; % Store the Brightness index in the second channel of the feature maps
    j = 3; % Index of the next channel of the feature maps, the ridge features start from the third channel

    % Compute the ridge features for both bright (crest) and dark (valley) polarities at the specified
    % thickness values, and store them in the corresponding channels of the feature maps
    for polarity = {'bright', 'dark'}

        for t = thick
            J = fibermetric(I, t, 'ObjectPolarity', polarity{1}); % Compute the ridge (tubularity) response of the rescaled Brightness at thickness t
            F(:, :, j) = J / max(prctile(J(tile.valid), 99), eps); % Normalize the ridge response by its 99th percentile over the valid pixels
            j = j + 1;
        end

    end

    road = imdilate(tile.cl, strel('disk', 3)) & tile.valid; % Road class mask: ground truth centerline dilated by 3 pixels (the ridge response peaks on the road axis; rank_band_pairs.m and rank_lda.m use the eroded road surface instead)
    background = tile.valid & ~imdilate(tile.gt, strel('disk', 8)); % Background class mask: valid pixels farther than 8 pixels from the ground truth road surface
    ir = find(road); % Indices of the pixels belonging to the road class in the tile
    ib = find(background); % Indices of the pixels belonging to the background class in the tile

    if numel(ir) < 50 || numel(ib) < 50, continue; end % Skip the current tile if there are not enough pixels in either the road or background class

    ir = ir(randperm(numel(ir), min(nPer, numel(ir)))); % Randomly sample up to 'nPer' pixels from the road class in the tile
    ib = ib(randperm(numel(ib), min(nPer, numel(ib)))); % Randomly sample up to 'nPer' pixels from the background class in the tile
    idx = [ir; ib]; % Combine the sampled pixel indices from both the road and background classes for the current tile
    Fr = reshape(F, [], nFeatures); % Reshape the feature array to a 2D array where each row corresponds to a pixel and each column corresponds to a feature
    X = [X; Fr(idx, :)]; %#ok<AGROW>
    Y = [Y; true(numel(ir), 1); false(numel(ib), 1)]; %#ok<AGROW>
    fprintf('%d/%d\n', k, nUse);
end

X = double(X);

%% Compute the Area Under the Curve (AUC) for each feature to evaluate their separability between road and background pixels, and display the results in a table sorted by separability

auc = zeros(1, nFeatures);
for j = 1:nFeatures, auc(j) = auc_score(X(:, j), Y); end % Compute the AUC for each feature
sep = abs(auc - 0.5) * 2; % Compute the separability metric for each feature
Cc = corrcoef(X); % Compute the correlation coefficient matrix for the features to analyze their relationships and potential redundancy
Tab = table(featureNames(:), auc(:), sign(auc(:) - 0.5), sep(:), Cc(1, :)', ...
    'VariableNames', {'feature', 'AUC', 'sign', 'separability', 'corrNegNDVI'}); % corrNegNDVI is the correlation with -NDVI (first feature)
Tab = sortrows(Tab, 'separability', 'descend');
disp(Tab);

% Perform feature fusion by combining the z-scores of the -NDVI and the best ridge feature (bright or dark) based on the separability metric, and compute the AUC for the fused feature to evaluate its performance in separating road and background pixels.
Z = (X - mean(X)) ./ std(X); % Compute the z-scores for each feature
[~, jr] = max(sep(3:end)); % Find the index of the best ridge feature (bright or dark) based on the separability metric
jr = jr + 2; % Adjust the index to account for the first two features (-NDVI and Brightness) in the feature array
fus = Z(:, 1) + sign(auc(jr) - 0.5) * Z(:, jr); % Combine the z-scores of the -NDVI and the best ridge feature
a = auc_score(fus, Y); % Compute the AUC for the fused feature to evaluate its performance in separating road and background pixels
fprintf('Fused -NDVI + %s: AUC %.3f  (single features: %.3f and %.3f)\n', ...
    featureNames{jr}, max(a, 1 - a), max(auc(1), 1 - auc(1)), max(auc(jr), 1 - auc(jr)));

save(fullfile(c.resultsDirectory, 'ridge_ranking.mat'), 'Tab', 'featureNames', 'thick', 'auc', 'Cc');
