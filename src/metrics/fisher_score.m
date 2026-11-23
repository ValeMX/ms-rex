function s = fisher_score(A, valid, w)
    %FISHER_SCORE Compute a Fisher linear discriminant score map for a multispectral tile.
    %   s = FISHER_SCORE(A, valid, w) projects the per-tile standardized
    %   log-radiance of each pixel onto the Fisher discriminant direction w.
    %   Each band b is transformed as log(A(:, :, b) + 1), standardized to zero
    %   mean and unit variance using only the valid pixels of the tile, and the
    %   standardized bands are combined as a weighted sum with weights w.
    %   The weights must have been estimated in the same feature space
    %   (log(A + 1) with per-tile z-score), as done in RANK_LDA with FISHER_WEIGHTS.
    %
    %   Input:
    %       A     - H x W x B multispectral tile (numeric, B = 8 for the WV-3 PS-MS tiles).
    %       valid - H x W logical mask of valid pixels, used to compute the per-band
    %               mean and standard deviation.
    %       w     - B x 1 vector of Fisher discriminant weights, one per band.
    %
    %   Output:
    %       s - H x W double array with the Fisher score of each pixel (higher values
    %           indicate pixels more similar to the road class). The score is also
    %           computed for invalid pixels: callers should mask it with 'valid'.

    nBands = size(A, 3);
    if numel(w) ~= nBands, error('The number of weights (%d) must match the number of bands (%d).', numel(w), nBands); end

    Lg = log(A + 1); % Logarithmic transform to compress the dynamic range of the radiance values
    s = zeros(size(A, 1), size(A, 2)); % Initialize the output score map

    % For each spectral band
    for b = 1:nBands
        x = Lg(:, :, b); % Log-radiance of the current band
        xv = x(valid); % Log-radiance of the valid pixels, used for the standardization
        s = s + w(b) * (x - mean(xv)) / std(xv); % Standardize the band with the statistics of the valid pixels and accumulate its weighted contribution
    end

end
