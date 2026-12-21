function tests = test_brain_strain

tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testCase.TestData.originalPath = path;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'src'));
end

function teardownOnce(testCase)
path(testCase.TestData.originalPath);
end

function testTemporalPeakAndInvalidHistory(testCase)
E1 = single(0.01 * ones(3, 3, 3, 100));
E2 = E1;
E3 = E1;
E2(1, 1, 1, 40) = -0.9;
E1(2, 1, 1, 20) = NaN;
E3(3, 1, 1, 80) = Inf;
summary = peak_strain(E1, E2, E3);
verifyEqual(testCase, summary(1, 1, 1), single(0.9));
verifyEqual(testCase, summary(2, 2, 2), single(0.01));
verifyTrue(testCase, isnan(summary(2, 1, 1)) && isnan(summary(3, 1, 1)));
verifyEqual(testCase, size(summary), [3 3 3]);
end

function testPhysicalGraph(testCase)
L = brain_laplacian(true(3, 4, 2), [1 2 3]);
verifyTrue(testCase, issparse(L));
verifyEqual(testCase, L, L.');
verifyEqual(testCase, full(L(1, 2)), -1);
verifyEqual(testCase, full(L(1, 4)), -0.25);
verifyEqual(testCase, full(L(1, 13)), -1/9, 'AbsTol', 1e-14);
verifyLessThan(testCase, norm(L * ones(24, 1)), 1e-12);
end

function testGraphAndSignedHybridAnalyticSolution(testCase)
s = make_settings();
s.graphLambda = 0;
s.hybridLambda = 0;
s.graphPriorWeight = 1;
s.hybridPriorWeight = 1;
L = brain_laplacian(true(4, 4, 4), [1.5 1.5 1.5]);
prior = 2 * ones(64, 1);
measured = repmat([1; 3], 32, 1);
[predictions, solver] = reconstruct_methods(prior, zeros(64, 0), L, (1:64).', measured, s);
verifyTrue(testCase, all([solver.converged]));
verifyEqual(testCase, predictions(:, 4), (measured + prior) / 2, 'AbsTol', 1e-9);
verifyEqual(testCase, predictions(:, 5), (measured + prior) / 2, 'AbsTol', 1e-9);
verifyLessThan(testCase, predictions(1, 5), predictions(1, 3));
verifyGreaterThan(testCase, predictions(2, 5), predictions(2, 3));
end

function testAffineAndRidgeFit(testCase)
s = make_settings();
mu = linspace(0.01, 0.2, 64).';
[Q, ~] = qr([sin((1:64).'), cos((1:64).')], 0);
P = (1:2:64).';
y = 1.7 * mu(P) + 0.03;
L = brain_laplacian(true(4, 4, 4), [1.5 1.5 1.5]);
pred = reconstruct_methods(mu, Q, L, P, y, s);
verifyEqual(testCase, pred(:, 2), 1.7 * mu + 0.03, 'AbsTol', 1e-12);
A = Q(P, :);
penalty = s.svdRidge * trace(A.' * A) / 2;
augmentedA = [A; sqrt(penalty) * eye(2)];
augmentedY = [y - mu(P); zeros(2, 1)];
expected = max(mu + Q * (augmentedA \ augmentedY), 0);
verifyEqual(testCase, pred(:, 3), expected, 'AbsTol', 1e-10);
end

function testStratifiedSensorsRepeatExactly(testCase)
mu = (1:100).';
available = (1:100).';
P = select_measurements(mu, available, 25, 5, 1, 'U01_HJF_0019_01');
verifyEqual(testCase, P, select_measurements(mu, available, 25, 5, 1, 'U01_HJF_0019_01'));
verifyEqual(testCase, numel(unique(P)), 25);
for stratum = 1:5
    verifyEqual(testCase, nnz(P > (stratum - 1) * 20 & P <= stratum * 20), 5);
end
end

function testPersonExclusionAndHiddenTruth(testCase)
[data, s] = fixture();
result = run_reconstruction(data, s);
verifyEqual(testCase, height(result.summaryTable), 20);
verifyEqual(testCase, result.example.sessionID, "U01_HJF_0019_01");
for k = 1:numel(result.folds)
    fold = result.folds{k};
    verifyFalse(testCase, any(fold.trainingPeople == fold.heldoutPerson));
    verifyEqual(testCase, numel(fold.measurementIndices), s.measurementCount);
end

selected = result.example.measurementIndices;
hidden = true(nnz(data(1).mask), 1);
hidden(selected) = false;
volume = data(1).strain;
values = volume(data(1).mask);
hidden = hidden & isfinite(values);
values(hidden) = values(hidden) + 2;
volume(data(1).mask) = values;
data(1).strain = volume;
changed = run_reconstruction(data, s);
verifyEqual(testCase, changed.example.measurementIndices, selected);
verifyEqual(testCase, changed.example.predictions, result.example.predictions, 'AbsTol', 1e-6);
verifyEqual(testCase, numel(unique(result.summaryTable.Method)), 5);
end

function testScannerWorldMapping(testCase)
[data, s] = fixture();
data(2).strain = single(reshape(1:216, [6 6 6]));
data(1).affine(4, 1) = 1.5;
[mu, ~, world] = train_population(data, 1, 2, s.basisDimension);
actual = reshape(mu, [6 6 6]);
expected = double(data(2).strain);
verifyEqual(testCase, actual(1:5, :, :), expected(2:6, :, :), 'AbsTol', 1e-9);
verifyEqual(testCase, world(1, :), [1.5 0 0]);
end

function testMetricsAndFailure(testCase)
world = [0 0 0; 1.5 0 0; 3 0 0];
m = score_reconstruction([1; 2; 3], [1; 3; 2], world);
verifyEqual(testCase, m.PeakDistanceMm, 1.5);
verifyEqual(testCase, m.PeakRelativeError, 0);
verifyEqual(testCase, m.RelativeError, sqrt(2/14), 'AbsTol', 1e-12);
m = score_reconstruction([1; 2; 3], [1; NaN; 3], world);
verifyTrue(testCase, m.Failed);
verifyEqual(testCase, m.RelativeError, Inf);
verifyEqual(testCase, m.ScoredPredictionCoverage, 2/3);
m = score_reconstruction([1; NaN; 3], [1; 100; 3], world);
verifyFalse(testCase, m.Failed);
verifyEqual(testCase, m.RelativeError, 0);
verifyEqual(testCase, m.TruthCoverage, 2/3);
end

function testBroadDiceRegionsAndTies(testCase)
truth = (1:20).';
world = [(1:20).' zeros(20, 2)];
m = score_reconstruction(truth, flipud(truth), world);
verifyEqual(testCase, m.Top50Dice, 0);
verifyEqual(testCase, m.Top95Dice, 18/19, 'AbsTol', 1e-12);
m = score_reconstruction(truth, truth, world);
verifyEqual(testCase, [m.Top5Dice m.Top10Dice m.Top50Dice m.Top95Dice], ones(1, 4));

m = score_reconstruction(ones(20, 1), ones(20, 1), world);
verifyEqual(testCase, [m.Top50Dice m.Top95Dice], [1 1]);
failed = truth;
failed(1) = NaN;
m = score_reconstruction(truth, failed, world);
verifyTrue(testCase, m.Failed && isnan(m.Top50Dice) && isnan(m.Top95Dice));
end

function testHighRankRequestUsesAvailableTrainingModes(testCase)
[data, ~] = fixture();
previousRng = rng;
cleanup = onCleanup(@() rng(previousRng));
rng(42);

for k = 2:13
    data(k) = data(1);
    data(k).strain = single(0.01 + rand(6, 6, 6));
end
[mu, fullBasis, ~, ~, available] = train_population(data, 1, 2:13, 100);
[mu8, basis8] = train_population(data, 1, 2:13, 8);
verifyEqual(testCase, available, 11);
verifyEqual(testCase, size(fullBasis, 2), 11);
verifyEqual(testCase, size(basis8, 2), 8);
verifyEqual(testCase, mu, mu8);

verifyEqual(testCase, fullBasis.' * fullBasis, eye(11), 'AbsTol', 1e-10);

for k = 2:13
    data(k).strain(1) = NaN;
end
data(2).strain(2) = NaN;
[filledMean, filledBasis, ~, coverage, available] = train_population(data, 1, 2:13, 100);
verifyEqual(testCase, coverage(1), 0);
verifyTrue(testCase, all(isfinite(filledMean)));
verifyEqual(testCase, available, 11);
verifyEqual(testCase, size(filledBasis, 2), 11);
end

function testLargeSensorBudgetsAndCap(testCase)
mu = (1:60000).';
available = (1:60000).';
for count = [500 5000 50000]
    selected = select_measurements(mu, available, count, 5, 1, 'U01_HJF_0019_01');
    verifyEqual(testCase, numel(unique(selected)), count);
    for stratum = 1:5
        verifyEqual(testCase, nnz(selected > (stratum-1)*12000 & selected <= stratum*12000), count/5);
    end
end
selected = select_measurements(mu, (1:100).', 50000, 5, 1, 'U01_HJF_0019_01');
verifyEqual(testCase, sort(selected), (1:100).');
end

function testPersonExportsAndFailurePropagation(testCase)
[data, s] = fixture();
s.runFullCohort = true;
result = run_reconstruction(data, s);
folder = tempname;
cleanup = onCleanup(@() remove_folder(folder));
[people, aggregate] = export_results(result, folder);
verifyEqual(testCase, height(people), 15);
for k = 1:height(aggregate)
    method = aggregate.method(k);
    expected = mean(people.relative_error(people.method == method));
    verifyEqual(testCase, aggregate.relative_error(k), expected, 'AbsTol', 1e-12);
end
verifyTrue(testCase, isfile(fullfile(folder, 'person_results.csv')));
verifyTrue(testCase, isfile(fullfile(folder, 'hybrid_vs_svd.csv')));
verifyTrue(testCase, all(ismember({'person', 'method', 'relative_error', 'top5_dice', ...
    'top50_dice', 'top95_dice', 'basis_rank_min', 'basis_rank_max', ...
    'group_count', 'method_order'}, people.Properties.VariableNames)));
for name = {'top50_dice', 'top95_dice'}
    verifyTrue(testCase, ismember(name{1}, aggregate.Properties.VariableNames));
    verifyEqual(testCase, aggregate.(name{1})(1), ...
        mean(people.(name{1})(people.method == aggregate.method(1))), 'AbsTol', 1e-12);
end

result.summaryTable.Top5Dice(1) = NaN;
result.summaryTable.RelativeError(1) = Inf;
result.summaryTable.Failed(1) = true;
[people, aggregate] = export_results(result, folder);
method = result.summaryTable.Method(1);
verifyTrue(testCase, isnan(aggregate.top5_dice(aggregate.method == method)));
verifyEqual(testCase, aggregate.relative_error(aggregate.method == method), Inf);
verifyGreaterThan(testCase, max(people.failed), 0);
end

function [data, s] = fixture()
s = make_settings();
ids = ["U01_HJF_0019_01", "U01_HJF_0019_02", "U01_HJF_0016_01", "U01_HJF_0018_01"];
people = ["0019", "0019", "0016", "0018"];
[a, b, c] = ndgrid(1:6, 1:6, 1:6);
for k = 1:4
    values = single(0.01 * (a + b + c) + 0.003 * k * a);
    values(1) = NaN;
    data(k) = struct('sessionID', ids(k), 'personID', people(k), ...
        'mask', true(6, 6, 6), 'strain', values, ...
        'affine', diag([1.5 1.5 1.5 1]), 'spacingMm', [1.5 1.5 1.5]);
end
end

function s = make_settings()
s = struct('runFullCohort', false, 'exampleSession', 'U01_HJF_0019_01', ...
    'measurementCount', 20, 'seeds', 1:2, 'frames', 3:10, 'basisDimension', 2, ...
    'strataCount', 5, 'svdRidge', 0.1, 'graphLambda', 1, 'graphPriorWeight', 0.01, ...
    'hybridLambda', 1, 'hybridPriorWeight', 0.01, ...
    'solverTolerance', 1e-10, 'solverMaxIterations', 1000);
end

function remove_folder(folder)
if isfolder(folder)
    rmdir(folder, 's');
end
end

function testMPS50ChangesTrainingButKeepsSensors(testCase)
[data, settings] = fixture();
baseline = run_reconstruction(data, settings);
settings.thresholdTraining = true;
filtered = run_reconstruction(data, settings);
for k = 1:numel(baseline.folds)
    verifyEqual(testCase, filtered.folds{k}.measurementIndices, ...
        baseline.folds{k}.measurementIndices);
    verifyEqual(testCase, filtered.folds{k}.measurementValues, ...
        baseline.folds{k}.measurementValues);
end
verifyTrue(testCase, isequaln(filtered.example.truth, baseline.example.truth));
verifyEqual(testCase, filtered.example.predictions(end, 1), ...
    baseline.example.predictions(end, 1), 'AbsTol', 1e-7);
verifyLessThan(testCase, filtered.example.predictions(2, 1), ...
    baseline.example.predictions(2, 1));
end

function testMPS50MaskUsesSameSensorsAndScoringDomain(testCase)
[data, settings] = fixture();
settings.mps50MaskMode = "full_brain";
full = run_reconstruction(data, settings);
settings.mps50MaskMode = "mps50_mask";
restricted = run_reconstruction(data, settings);
verifyEqual(testCase, restricted.example.mask, full.example.mask);
verifyTrue(testCase, isequaln(restricted.example.truth, full.example.truth));
verifyEqual(testCase, restricted.maskCoverage, full.maskCoverage);
verifyLessThan(testCase, nnz(full.example.mask), nnz(data(1).mask));
verifyEqual(testCase, restricted.summaryTable.AnatomicalVoxelCount, ...
    full.summaryTable.AnatomicalVoxelCount);
for k = 1:numel(full.folds)
    original = full.folds{k};
    masked = restricted.folds{k};
    verifyEqual(testCase, masked.measurementIndices, original.measurementIndices);
    verifyEqual(testCase, masked.measurementValues, original.measurementValues);
    verifyEqual(testCase, numel(masked.measurementIndices), settings.measurementCount);
    verifyEqual(testCase, masked.fitVoxelCount, original.scoreVoxelCount);
    verifyLessThan(testCase, masked.fitVoxelCount, original.fitVoxelCount);
end
verifyTrue(testCase, all(full.example.mask(full.folds{1}.measurementIndices)));
verifyEqual(testCase, full.example.truth(full.example.measurementIndices), ...
    single(full.folds{1}.measurementValues));

hidden = true(size(data(1).strain));
hidden(restricted.folds{1}.measurementIndices) = false;
hidden = hidden & isfinite(data(1).strain);
data(1).strain(hidden) = data(1).strain(hidden) + 1;
changed = run_reconstruction(data, settings);
verifyEqual(testCase, changed.example.mask, restricted.example.mask);
verifyEqual(testCase, changed.example.measurementIndices, restricted.example.measurementIndices);
verifyEqual(testCase, changed.example.predictions, restricted.example.predictions, 'AbsTol', 1e-7);
end

function testPairedExports(testCase)
[data, settings] = fixture();
folder = tempname;
cleanup = onCleanup(@() remove_folder(folder));
comparison = run_mps50_comparison(data, settings, folder, false);
verifyEqual(testCase, height(comparison), 10);
verifyTrue(testCase, isfile(fullfile(folder, 'mps50_comparison.csv')));
verifyTrue(testCase, isfile(fullfile(folder, 'mps50_paired_person_results.csv')));
for mode = ["full_brain", "mps50_mask"]
    saved = load(fullfile(folder, mode, 'results.mat'), 'results');
    verifyEqual(testCase, saved.results.settings.mps50MaskMode, mode);
    verifyEqual(testCase, height(saved.results.aggregateTable), 5);
    verifyTrue(testCase, isfile(fullfile(folder, mode, 'runs.csv')));
end
end
