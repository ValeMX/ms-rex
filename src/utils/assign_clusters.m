function labels = assign_clusters(Z, C, blockSize)
    %ASSIGN_CLUSTERS Assign each sample to the nearest cluster centroid.
    %   labels = ASSIGN_CLUSTERS(Z, C) assigns each row of Z to the closest row
    %   of C in squared Euclidean distance. The samples are processed in blocks
    %   to limit the memory used by the distance matrix.
    %
    %   labels = ASSIGN_CLUSTERS(Z, C, blockSize) uses the specified block size.
    %
    %   Input:
    %       Z         - N x D matrix of samples (e.g. normalized pixel values).
    %       C         - K x D matrix of cluster centroids (e.g. from KMEANS), K <= 255.
    %       blockSize - (Optional) Number of samples processed at once (default: 200000).
    %
    %   Output:
    %       labels - N x 1 uint8 vector with the index (1..K) of the nearest centroid.

    if nargin < 3, blockSize = 200000; end

    n = size(Z, 1);
    labels = zeros(n, 1, 'uint8');

    % Process the samples in blocks of 'blockSize' rows
    for i = 1:blockSize:n
        j = min(i + blockSize - 1, n); % Last row of the current block
        [~, idx] = min(pdist2(Z(i:j, :), C, 'squaredeuclidean'), [], 2); % Index of the nearest centroid for each sample in the block
        labels(i:j) = idx;
    end

end
