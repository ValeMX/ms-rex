function w = fisher_weights(X, y, lambda)
    %FISHER_WEIGHTS Estimate the Fisher linear discriminant direction for two classes.
    %   w = FISHER_WEIGHTS(X, y) computes the direction w that maximizes the
    %   ratio between the between-class and the within-class scatter of the
    %   samples in X, w = (S1 + S0 + lambda * I) \ (mu1 - mu0)', where S1, S0
    %   are the class covariance matrices and mu1, mu0 the class means.
    %
    %   w = FISHER_WEIGHTS(X, y, lambda) uses the specified ridge regularization.
    %
    %   Input:
    %       X      - N x D matrix of samples (one row per pixel, one column per feature).
    %       y      - N x 1 logical vector of labels (true for road, false for background).
    %       lambda - (Optional) Ridge term added to the diagonal of the within-class
    %                scatter matrix for numerical stability (default: 1e-6).
    %
    %   Output:
    %       w - D x 1 vector of Fisher discriminant weights (not normalized). The
    %           projection X * w is larger, on average, for the positive class.

    if nargin < 3, lambda = 1e-6; end

    y = logical(y);
    mu1 = mean(X(y, :), 1); % Mean of the positive class (road)
    mu0 = mean(X(~y, :), 1); % Mean of the negative class (background)
    Sw = cov(X(y, :)) + cov(X(~y, :)); % Within-class scatter matrix
    w = (Sw + lambda * eye(size(Sw))) \ (mu1 - mu0)'; % Fisher direction with ridge regularization
end
