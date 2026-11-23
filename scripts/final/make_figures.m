%% make_figures.m
clear; close all; clc;
c = config();

%% Load the results and create the output folder

% This script produces the figures of the report from the results saved by kmeans_cue.m,
% final_test.m and error_analysis.m (run them first):
%   fig_metrics_by_cue        - relaxed F1 score and centerline quality of each cue and variant (test set);
%   fig_pr_curves_development - relaxed precision-recall curves of the spectral cues (development tiles);
%   fig_examples              - first test tiles: RGB, k-means mask against the ground truth, Hough lines;
%   fig_best_median_worst     - best, median and worst test tiles of k-means;
%   fig_spectral_profiles     - mean spectrum of found road, missed road and false alarms of k-means.
figureDirectory = fullfile(c.resultsDirectory, 'figures'); % Folder where the figures are saved
if ~isfolder(figureDirectory), mkdir(figureDirectory); end

finalTest = load(fullfile(c.resultsDirectory, 'final_test_results.mat'), 'Tmain', 'cueNames', 'variantNames', 'examples', ...
    'P', 'Ck', 'ordK', 'jBest', 'minAreaKmeans');
errorAnalysis = load(fullfile(c.resultsDirectory, 'error_analysis_results.mat'), 'bestId', 'medianId', 'worstId', 'classNames', 'bandProfile');
development = load(fullfile(c.resultsDirectory, 'kmeans_cue_results.mat'), 'resultsCue', 'resultsKmeans', 'fractions', 'Ks');

cueNames = finalTest.cueNames;
variantNames = finalTest.variantNames;
nCues = numel(cueNames);
nVariants = numel(variantNames);
Tmain = finalTest.Tmain;
developmentCueNames = {'-NDVI', 'Fisher (per tile)', 'Fisher (global)'}; % Cues of kmeans_cue.m, in the order of resultsCue
bandNames = {'C', 'B', 'G', 'Y', 'R', 'RE', 'N1', 'N2'};

%% Relaxed F1 score and centerline quality of each cue and variant on the test set

% Tmain has one row per (cue, variant), with the variants varying fastest
rF1 = reshape(Tmain.rF1, nVariants, nCues)'; % nCues x nVariants
rF1Error = reshape(Tmain.rF1_se, nVariants, nCues)';
quality = reshape(Tmain.Quality, nVariants, nCues)';
qualityError = reshape(Tmain.Q_se, nVariants, nCues)';
panelValues = {rF1, quality};
panelErrors = {rF1Error, qualityError};
panelLabels = {'Relaxed F1 score', 'Centerline quality'};

figureMetrics = figure('Position', [100 100 950 360]);
tiledlayout(1, 2, 'TileSpacing', 'compact');

for p = 1:2
    nexttile;
    bars = bar(panelValues{p}); % One group of bars per cue, one bar per variant
    hold on;

    for v = 1:nVariants
        errorbar(bars(v).XEndPoints, bars(v).YEndPoints, panelErrors{p}(:, v), 'k', 'LineStyle', 'none');
    end

    set(gca, 'XTickLabel', cueNames);
    xtickangle(20);
    ylabel(panelLabels{p});
    grid on;
    if p == 1, legend(variantNames, 'Location', 'northwest'); end
end

save_figure(figureMetrics, figureDirectory, 'fig_metrics_by_cue');

%% Relaxed precision-recall curves of the spectral cues on the development tiles

meanCue = squeeze(mean(development.resultsCue, 3, 'omitnan')); % nCues x nFractions x 3 (rPrecision, rRecall, rF1)
meanKmeans = squeeze(mean(development.resultsKmeans{end}, 2, 'omitnan')); % K x 4 (rPrecision, rRecall, rF1, fraction of predicted pixels)
nShowClusters = min(8, size(meanKmeans, 1)); % Number of top clusters shown for k-means

figureCurves = figure('Position', [100 100 560 420]);
hold on;
grid on;

for j = 1:size(meanCue, 1)
    plot(squeeze(meanCue(j, :, 2)), squeeze(meanCue(j, :, 1)), '-o', 'LineWidth', 1.5, 'DisplayName', developmentCueNames{j});
end

plot(meanKmeans(1:nShowClusters, 2), meanKmeans(1:nShowClusters, 1), '--s', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('k-means K=%d (top-j clusters)', development.Ks(end)));
xlabel('Relaxed recall');
ylabel('Relaxed precision');
legend('Location', 'northeast');
save_figure(figureCurves, figureDirectory, 'fig_pr_curves_development');

%% Qualitative examples: first test tiles

examples = finalTest.examples;
nShow = min(4, numel(examples)); % Number of example tiles shown
figureExamples = figure('Position', [100 100 900 300 * nShow]);
tiledlayout(nShow, 3, 'TileSpacing', 'none', 'Padding', 'none');

for k = 1:nShow
    e = examples(k);
    if isempty(e.hough), e.hough = false(size(e.gt)); end % Guard against tiles without detected lines

    nexttile;
    imshow(e.rgb);
    text(10, 40, e.id, 'Color', 'w', 'FontSize', 9, 'BackgroundColor', 'k');
    if k == 1, title('RGB'); end

    nexttile;
    imshowpair(e.km, e.gt);
    if k == 1, title('k-means (green), ground truth (magenta)'); end

    labelMap = uint8(imdilate(e.cl, strel('disk', 1))); % Ground truth centerline (label 1)
    labelMap(imdilate(e.hough, strel('disk', 1))) = 2; % Hough segments (label 2)
    nexttile;
    imshow(labeloverlay(e.rgb, labelMap, 'Colormap', [0 1 1; 1 1 0], 'Transparency', 0));
    if k == 1, title('GT centerline (cyan), Hough lines (yellow)'); end
end

save_figure(figureExamples, figureDirectory, 'fig_examples');

%% Best, median and worst test tiles of k-means

caseIds = {errorAnalysis.bestId, errorAnalysis.medianId, errorAnalysis.worstId};
caseNames = {'best', 'median', 'worst'};
figureCases = figure('Position', [100 100 900 900]);
tiledlayout(3, 2, 'TileSpacing', 'none', 'Padding', 'none');

for k = 1:3
    tile = load_tile(caseIds{k}); % Load the tile with the specified ID and its corresponding ground truth
    pred = kmeans_mask(tile, finalTest.P, finalTest.Ck, finalTest.ordK, finalTest.jBest, finalTest.minAreaKmeans);

    nexttile;
    imshow(rgb_view(tile.A, tile.valid));
    text(10, 40, sprintf('%s (%s)', caseNames{k}, char(caseIds{k})), 'Color', 'w', 'FontSize', 9, 'BackgroundColor', 'k');

    nexttile;
    imshowpair(pred, tile.gt);
    if k == 1, title('k-means (green), ground truth (magenta)'); end
end

save_figure(figureCases, figureDirectory, 'fig_best_median_worst');

%% Mean spectrum of found road, missed road and false alarms of k-means

figureProfiles = figure('Position', [100 100 560 380]);
plot(1:8, errorAnalysis.bandProfile', '-o', 'LineWidth', 1.5);
set(gca, 'XTick', 1:8, 'XTickLabel', bandNames);
xlabel('Band');
ylabel('Mean globally normalized log-band');
legend(errorAnalysis.classNames, 'Location', 'best');
grid on;
save_figure(figureProfiles, figureDirectory, 'fig_spectral_profiles');

function rgb = rgb_view(A, valid)
    %RGB_VIEW Natural-color view of a WV-3 tile with a 2-98 percentile contrast stretch.
    %   rgb = RGB_VIEW(A, valid) builds an RGB image from the red, green and blue bands
    %   (5, 3, 2) of the tile and stretches the contrast using only the valid pixels.
    %
    %   Input:
    %       A     - H x W x 8 multispectral tile.
    %       valid - H x W logical mask of valid pixels.
    %
    %   Output:
    %       rgb - H x W x 3 double image in [0, 1].

    rgb = double(A(:, :, [5 3 2])); % WV-3 bands R = 5, G = 3, B = 2
    validRgb = repmat(valid, [1 1 3]);
    low = prctile(rgb(validRgb), 2); % 2nd percentile for contrast stretching
    high = prctile(rgb(validRgb), 98); % 98th percentile for contrast stretching
    rgb = min(max((rgb - low) / (high - low), 0), 1);
end

function save_figure(fig, directory, name)
    %SAVE_FIGURE Save a figure as a PDF and as a 300 dpi PNG in the given folder.
    %   SAVE_FIGURE(fig, directory, name) exports the figure fig to directory/name.pdf and
    %   directory/name.png using EXPORTGRAPHICS.
    %
    %   Input:
    %       fig       - Figure handle.
    %       directory - Output folder (char vector).
    %       name      - File name without extension (char vector).

    exportgraphics(fig, fullfile(directory, [name '.pdf']), 'ContentType', 'auto');
    exportgraphics(fig, fullfile(directory, [name '.png']), 'Resolution', 300);
end
