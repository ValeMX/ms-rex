function lb = hough_lines_mask(m, minLen, fillGap, minBranch, nPeaks, thresholdFraction)
    %HOUGH_LINES_MASK Detect straight segments in a binary mask with the Hough transform.
    %   lb = HOUGH_LINES_MASK(m, minLen, fillGap) skeletonizes the binary mask m,
    %   computes the Hough transform of the skeleton, detects the strongest peaks
    %   and draws the corresponding line segments on a binary image.
    %
    %   lb = HOUGH_LINES_MASK(m, minLen, fillGap, minBranch, nPeaks, thresholdFraction)
    %   allows customizing the skeletonization and peak detection parameters.
    %
    %   Input:
    %       m                 - Binary mask (2D logical array).
    %       minLen            - Minimum length of the line segments to keep (pixels, 'MinLength' of HOUGHLINES).
    %       fillGap           - Maximum gap between collinear segments to merge them (pixels, 'FillGap' of HOUGHLINES).
    %       minBranch         - (Optional) Minimum branch length of the skeleton (default: 20).
    %       nPeaks            - (Optional) Maximum number of Hough peaks to detect (default: 60).
    %       thresholdFraction - (Optional) Fraction of the maximum of the accumulator used as
    %                           peak detection threshold (default: 0.25).
    %
    %   Output:
    %       lb - Binary image of the same size as m with the detected segments
    %            drawn as 1-pixel wide lines (2D logical array).

    if nargin < 4, minBranch = 20; end
    if nargin < 5, nPeaks = 60; end
    if nargin < 6, thresholdFraction = 0.25; end

    lb = false(size(m)); % Initialize the output image with no lines
    skeleton = bwskel(m, 'MinBranchLength', minBranch); % Skeletonize the mask, removing branches shorter than 'minBranch' pixels
    if nnz(skeleton) == 0, return; end % Return an empty image if the skeleton is empty

    [H, theta, rho] = hough(skeleton); % Hough transform of the skeleton
    P = houghpeaks(H, nPeaks, 'Threshold', thresholdFraction * max(H(:))); % Detect the strongest peaks in the accumulator
    if isempty(P), return; end % Return an empty image if no peaks are found

    L = houghlines(skeleton, theta, rho, P, 'FillGap', fillGap, 'MinLength', minLen); % Extract the line segments associated with the peaks
    lb = draw_lines(L, size(m)); % Draw the segments on a binary image
end
