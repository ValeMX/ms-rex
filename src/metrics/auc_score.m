function a = auc_score(x, y)
    %AUC_SCORE Compute the Area Under the ROC Curve (AUC) of a scalar feature.
    %   a = AUC_SCORE(x, y) computes the AUC of the feature values x for the
    %   binary labels y using the Mann-Whitney U statistic on the ranks of x.
    %   An AUC of 0.5 means no separability, 1 means that the positive class
    %   always has higher values, 0 that it always has lower values.
    %
    %   Input:
    %       x - N x 1 vector of feature values (numeric).
    %       y - N x 1 vector of binary labels (logical or numeric, where true/1
    %           indicates road pixels and false/0 indicates background pixels).
    %
    %   Output:
    %       a - AUC value in [0, 1] (double). It is NaN if one of the two classes
    %           is empty. Ties in x are ranked by their order in the input
    %           (no mid-rank correction).

    y = logical(y); % Convert the labels to logical values (true for road pixels, false for background pixels)
    [~, o] = sort(x); % Sort the feature values and obtain the sorting indices
    r = zeros(size(x)); % Initialize a vector to store the ranks of the feature values
    r(o) = 1:numel(x); % Assign ranks to the feature values based on the sorting indices (smallest value gets rank 1)
    n1 = sum(y); % Number of positive samples (road pixels)
    n0 = sum(~y); % Number of negative samples (background pixels)
    a = (sum(r(y)) - n1 * (n1 + 1) / 2) / (n1 * n0); % Compute the AUC from the rank sum of the positive samples
end
