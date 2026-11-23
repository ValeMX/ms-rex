%% make_split.m
clear; clc;
c = config();

%% Load the scan results and create a split of the dataset into development and test sets

% Load the scan results from the previous step, which contains information about each tile,
% including whether it has ground truth and the percentage of valid pixels.
load(fullfile(c.resultsDirectory, 'scan_results.mat'), 'T');

% Identify usable tiles that have ground truth and meet the minimum valid pixel threshold.
usable = T.hasGroundTruth & T.validPixels >= c.minValidPixels;
ids = T.id(usable);

% Randomly shuffle the usable tile IDs and split them into development and test sets.
rng(42);

p = randperm(numel(ids));
nDev = 50; % Number of tiles to include in the development set
devIds = ids(p(1:nDev)); % Select the first nDev shuffled IDs for the development set
testIds = ids(p(nDev + 1:end)); % Select the remaining shuffled IDs for the test set

% The tiles that do not have ground truth and have 100% valid pixels are identified as negative examples.
negIds = T.id(~T.hasGroundTruth & T.validPixels == 100);

% Save the split information to a .mat file.
save(fullfile(c.resultsDirectory, 'split.mat'), 'devIds', 'testIds', 'negIds');
fprintf('usable %d | dev %d | test %d | negative %d\n', numel(ids), numel(devIds), numel(testIds), numel(negIds));
