function [mask, Zg] = kmeans_mask(tile, P, Ck, orderedClusters, nClusters, minArea)
    %KMEANS_MASK Compute the road mask of a tile from the top-ranked k-means clusters.
    %   [mask, Zg] = KMEANS_MASK(tile, P, Ck, orderedClusters, nClusters, minArea) normalizes the
    %   log-bands of the tile with the global statistics of the training sample, assigns each pixel
    %   to the nearest k-means centroid and keeps the valid pixels that belong to the first
    %   nClusters clusters of orderedClusters. Connected components smaller than minArea pixels
    %   are then removed. The mask is the same 'base' mask evaluated by final_test.m.
    %
    %   Input:
    %       tile            - Tile struct returned by LOAD_TILE (fields A and valid are used).
    %       P               - Model parameters struct with fields gmu and gsd (global mean and
    %                         standard deviation of the log-bands, 1 x 8).
    %       Ck              - K x 8 matrix of k-means centroids in the globally normalized space.
    %       orderedClusters - K x 1 vector of cluster indices sorted by decreasing fraction of
    %                         road pixels in the training sample.
    %       nClusters       - Number of top clusters predicted as road.
    %       minArea         - Minimum area of the connected components to keep (pixels).
    %
    %   Output:
    %       mask - H x W logical mask of the predicted road pixels.
    %       Zg   - N x 8 matrix of globally normalized log-bands (N = H * W), returned to avoid
    %              recomputing it when it is needed by the caller.

    [H, W, nBands] = size(tile.A);
    Zg = (reshape(log(tile.A + 1), [], nBands) - P.gmu) ./ P.gsd; % Globally normalized log-bands as a 2D array [N x 8]
    labels = reshape(assign_clusters(Zg, Ck), H, W); % Index of the nearest centroid for each pixel
    predClusters = ismember(labels, orderedClusters(1:nClusters)) & tile.valid; % Valid pixels in the top clusters
    mask = clean_mask(predClusters, tile.valid, struct('minArea', minArea)); % Remove small connected components
end
