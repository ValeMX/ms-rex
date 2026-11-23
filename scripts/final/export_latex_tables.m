%% export_latex_tables.m
clear; close all; clc;
c = config();

%% Load the final test results and create the output folder

% This script writes the result tables of the report as LaTeX files (booktabs) directly from the
% Tmain and Tcue tables saved by final_test.m, so that no number has to be copied by hand:
%   tab_main.tex - metrics of each cue at its calibrated operating point ('base' variant);
%   tab_post.tex - paired change of the relaxed F1 score produced by each post-processing variant;
%   tab_cues.tex - paired comparison of each cue with -NDVI.
load(fullfile(c.resultsDirectory, 'final_test_results.mat'), 'Tmain', 'Tcue', 'cueNames', 'variantNames', 'nTest');
tableDirectory = fullfile(c.resultsDirectory, 'tables');
if ~isfolder(tableDirectory), mkdir(tableDirectory); end
nCues = numel(cueNames);
nVariants = numel(variantNames);

%% Table 1: metrics of each cue (base variant), mean over the test tiles with the standard error of rF1 and quality

rows = cell(nCues, 1);

for q = 1:nCues
    r = (q - 1) * nVariants + 1; % Row of Tmain with the 'base' variant of cue q
    rows{q} = sprintf('%s & $%.3f \\pm %.3f$ & %.3f & %.3f & %.3f & %.3f & $%.3f \\pm %.3f$ \\\\', latex_text(cueNames{q}), ...
        Tmain.rF1(r), Tmain.rF1_se(r), Tmain.rPrec(r), Tmain.rRec(r), Tmain.Compl(r), Tmain.Corr(r), Tmain.Quality(r), Tmain.Q_se(r));
end

write_table(fullfile(tableDirectory, 'tab_main.tex'), ...
    sprintf('Test-set results (%d tiles) of each cue at its calibrated operating point. Mean $\\pm$ standard error over tiles.', nTest), ...
    'tab:main', 'lcccccc', 'Cue & rF1 & rPrec & rRec & Compl & Corr & Quality \\', rows);

%% Table 2: paired change of rF1 produced by each post-processing variant, with the number of tiles that improve

rows = cell(nCues, 1);

for q = 1:nCues
    entries = cell(1, nVariants - 1);

    for v = 2:nVariants
        r = (q - 1) * nVariants + v; % Row of Tmain with the variant v of cue q
        entries{v - 1} = sprintf('$%+.3f \\pm %.3f$ (%d/%d)', Tmain.dRF1_vs_base(r), Tmain.dRF1_se(r), Tmain.wins(r), nTest);
    end

    rows{q} = sprintf('%s & %s \\\\', latex_text(cueNames{q}), strjoin(entries, ' & '));
end

write_table(fullfile(tableDirectory, 'tab_post.tex'), ...
    'Paired change of the relaxed F1 score with respect to the same cue without post-processing: mean $\pm$ standard error (tiles that improve).', ...
    'tab:post', ['l' repmat('c', 1, nVariants - 1)], ['Cue & ' strjoin(latex_text(variantNames(2:end)), ' & ') ' \\'], rows);

%% Table 3: paired comparison of each cue with -NDVI

rows = cell(height(Tcue), 1);

for q = 1:height(Tcue)
    rows{q} = sprintf('%s & $%+.3f \\pm %.3f$ (%d/%d) & $%+.3f \\pm %.3f$ (%d/%d) \\\\', latex_text(Tcue.cue{q}), ...
        Tcue.dRF1_vs_NDVI(q), Tcue.dRF1_se(q), Tcue.winsRF1(q), nTest, Tcue.dQ(q), Tcue.dQ_se(q), Tcue.winsQ(q), nTest);
end

write_table(fullfile(tableDirectory, 'tab_cues.tex'), ...
    'Paired comparison with -NDVI (base variant): mean per-tile difference $\pm$ standard error (tiles that improve).', ...
    'tab:cues', 'lcc', 'Cue & $\Delta$ rF1 & $\Delta$ Quality \\', rows);

fprintf('LaTeX tables written to %s\n', tableDirectory);

function write_table(fileName, caption, label, columnSpec, header, rows)
    %WRITE_TABLE Write a booktabs table with the given header and rows to a LaTeX file.
    %   WRITE_TABLE(fileName, caption, label, columnSpec, header, rows) writes a single-column
    %   table environment with the caption, label, column specification, header line and
    %   body rows.
    %
    %   Input:
    %       fileName   - Output .tex file (char vector).
    %       caption    - Table caption (LaTeX text).
    %       label      - LaTeX label (char vector).
    %       columnSpec - Column specification of the tabular environment (e.g. 'lccc').
    %       header     - Header line, including the final '\\' (char vector).
    %       rows       - Cell array with one LaTeX row (ending with '\\') per cell.

    fileId = fopen(fileName, 'w');
    fprintf(fileId, '\\begin{table}[t]\n\\centering\n\\caption{%s}\n\\label{%s}\n', caption, label);
    fprintf(fileId, '\\footnotesize\n\\setlength{\\tabcolsep}{3pt}\n\\begin{tabular}{%s}\n\\toprule\n%s\n\\midrule\n', columnSpec, header);

    for r = 1:numel(rows)
        fprintf(fileId, '%s\n', rows{r});
    end

    fprintf(fileId, '\\bottomrule\n\\end{tabular}\n\\end{table}\n');
    fclose(fileId);
end

function out = latex_text(in)
    %LATEX_TEXT Escape the characters of a name that are special in LaTeX text.
    %   out = LATEX_TEXT(in) replaces '_', '%', '&' and '#' with their escaped versions. The
    %   input can be a char vector or a cell array of char vectors.
    %
    %   Input:
    %       in - Char vector or cell array of char vectors.
    %
    %   Output:
    %       out - Escaped text, of the same type as the input.

    out = regexprep(in, '([_%&#])', '\\$1');
end
