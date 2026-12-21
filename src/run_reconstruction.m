function results = run_reconstruction(data, settings)
% Leave every session of the held-out person out of training.

validateattributes(settings.measurementCount, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(settings.seeds, {'numeric'}, {'vector', 'integer', 'nonnegative', 'nonempty'});
assert(numel(unique(settings.seeds)) == numel(settings.seeds), 'Seeds must be unique.');
validateattributes(settings.basisDimension, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(settings.strataCount, {'numeric'}, {'scalar', 'integer', 'positive'});
validateattributes(settings.svdRidge, {'numeric'}, {'scalar', 'positive', 'finite'});
for name = {'graphPriorWeight', 'hybridPriorWeight', 'solverTolerance'}
    validateattributes(settings.(name{1}), {'numeric'}, {'scalar', 'positive', 'finite'});
end
for name = {'graphLambda', 'hybridLambda'}
    validateattributes(settings.(name{1}), {'numeric'}, {'scalar', 'nonnegative', 'finite'});
end
validateattributes(settings.solverMaxIterations, {'numeric'}, {'scalar', 'integer', 'positive'});
sessionIDs = [data.sessionID];
personIDs = [data.personID];
assert(numel(unique(sessionIDs)) == numel(data), 'Duplicate session IDs.');
assert(numel(unique(personIDs)) >= 3, 'Need at least three people.');
exampleIndex = find(sessionIDs == string(settings.exampleSession));
assert(numel(exampleIndex) == 1, 'Example session is absent or duplicated: %s', settings.exampleSession);
thresholdTraining = isfield(settings, 'thresholdTraining') && settings.thresholdTraining;
maskMode = "";
if isfield(settings, 'mps50MaskMode')
    maskMode = string(settings.mps50MaskMode);
end
assert(isscalar(maskMode) && any(maskMode == ["", "full_brain", "mps50_mask"]), ...
    'Invalid MPS50 mask mode.');
compareMask = maskMode ~= "";
assert(~(compareMask && thresholdTraining), ...
    'The paired mask experiment uses original strain values in its training maps.');
coverageRows = cell(0, 1);
selectorName = "stratified_mean";
if compareMask
    selectorName = "stratified_mean_within_mps50";
end
useRegistered = isfield(settings, 'cohortAverageMapFolder') && ...
    strlength(string(settings.cohortAverageMapFolder)) > 0;
registeredRows = cell(0, 1);
heldSessions = 1:numel(data);
if ~settings.runFullCohort

    heldSessions = find(personIDs == personIDs(exampleIndex));
end
methods = ["subject_mean_only", "subject_mean_affine_sparse", ...
    "subject_mean_svd_sparse", "graph", "graph_svd_hybrid"];
rows = cell(numel(heldSessions) * numel(settings.seeds) * numel(methods), 1);
folds = cell(numel(heldSessions) * numel(settings.seeds), 1);
rowCount = 0;
foldCount = 0;
example = struct();
for held = heldSessions
    training = find(personIDs ~= personIDs(held));
    assert(~any(personIDs(training) == personIDs(held)), 'Held-out person leaked into training.');
    mask = data(held).mask;
    truth = double(data(held).strain(mask));
    available = find(isfinite(truth));
    assert(~isempty(available), 'No finite truth for %s.', sessionIDs(held));
    if settings.measurementCount > numel(available)
        warning('brain_strain:SensorCap', '%s: requested %d sensors; only %d valid voxels available.', ...
            sessionIDs(held), settings.measurementCount, numel(available));
    end
    [meanField, basis, world, coverage, rankAvailable, selectionPrior] = ...
        train_population(data, held, training, settings.basisDimension, thresholdTraining);
    writeMask = mask;
    scoreRows = true(size(truth));
    modelMask = mask;
    modelRows = true(size(truth));
    if compareMask
        cutoff = median(selectionPrior);
        scoreRows = selectionPrior >= cutoff;
        writeMask(mask) = scoreRows;
        available = find(scoreRows & isfinite(truth));
        assert(numel(available) >= settings.measurementCount, ...
            '%s has only %d valid voxels in its MPS50 mask; %d requested.', ...
            sessionIDs(held), numel(available), settings.measurementCount);

        validTruth = isfinite(truth);
        truthTop5 = validTruth & truth >= prctile(truth(validTruth), 95);
        [~, peakIndex] = max(truth(validTruth));
        validIndices = find(validTruth);
        coverageRows{end+1, 1} = struct('Session', sessionIDs(held), ...
            'Person', personIDs(held), 'TrainingMedian', cutoff, ...
            'BrainVoxelCount', nnz(mask), 'MaskVoxelCount', nnz(scoreRows), ...
            'ValidMaskVoxelCount', numel(available), ...
            'TruthTop5VoxelCount', nnz(truthTop5), ...
            'TruthTop5FractionInMask', nnz(truthTop5 & scoreRows) / nnz(truthTop5), ...
            'FirstTruthPeakInMask', scoreRows(validIndices(peakIndex)));

        if maskMode == "mps50_mask"
            modelMask = writeMask;
            modelRows = scoreRows;

            restrictedData = data;
            restrictedData(held).mask = modelMask;
            [meanField, basis, ~, ~, rankAvailable] = ...
                train_population(restrictedData, held, training, settings.basisDimension, false);
        end
    end
    modelIndex = zeros(size(truth));
    modelIndex(modelRows) = (1:nnz(modelRows)).';
    scoredModelRows = modelIndex(scoreRows);
    scoredTruth = truth(scoreRows);
    scoredWorld = world(scoreRows, :);
    if useRegistered
        registered = load_cohort_average(settings.cohortAverageMapFolder, ...
            sessionIDs(held), 'mps_max', 'mean', data(held));
        assert(isequal(size(registered), size(mask)), ...
            'Registered cohort mean grid size differs for %s.', sessionIDs(held));
        registered = registered(mask);
    end
    if settings.basisDimension > rankAvailable
        fprintf('%s: requested rank %d; using %d available modes from %d training sessions.\n', ...
            sessionIDs(held), settings.basisDimension, size(basis, 2), numel(training));
    end
    L = brain_laplacian(modelMask, data(held).spacingMm);
    for seed = settings.seeds(:).'
        selected = select_measurements(selectionPrior, available, settings.measurementCount, ...
            settings.strataCount, seed, sessionIDs(held));
        measured = truth(selected);
        [predictions, solver] = reconstruct_methods(meanField, basis, L, modelIndex(selected), measured, settings);
        scoredPredictions = predictions(scoredModelRows, :);
        if useRegistered
            values = registered(selected);
            denominator = dot(values, values);
            scale = NaN;
            if isfinite(denominator) && denominator > 0
                scale = max(0, dot(values, measured) / denominator);
            end
            scaled = scale * registered;
            registeredRows{end+1, 1} = struct('HeldoutSubject', sessionIDs(held), ...
                'HeldoutPerson', personIDs(held), 'SelectorSeed', seed, ...
                'SensorScale', scale, ...
                'Raw', score_reconstruction(scoredTruth, registered(scoreRows), scoredWorld), ...
                'SensorScaled', score_reconstruction(scoredTruth, scaled(scoreRows), scoredWorld));
        end
        foldCount = foldCount + 1;
        folds{foldCount} = struct('heldoutSession', sessionIDs(held), 'heldoutPerson', personIDs(held), ...
            'trainingSessions', sessionIDs(training), 'trainingPeople', unique(personIDs(training)), ...
            'requestedRank', settings.basisDimension, 'actualRank', size(basis, 2), ...
            'availableRank', rankAvailable, 'seed', seed, 'measurementIndices', selected, ...
            'measurementValues', measured, 'fitVoxelCount', nnz(modelRows), ...
            'scoreVoxelCount', nnz(scoreRows));
        for method = 1:numel(methods)
            metrics = score_reconstruction(scoredTruth, scoredPredictions(:, method), scoredWorld);
            row = struct('HeldoutSubject', sessionIDs(held), 'HeldoutPerson', personIDs(held), ...
                'Method', methods(method), 'Selector', selectorName, 'SelectorSeed', seed, ...
                'BasisDim', settings.basisDimension, 'BasisRank', size(basis, 2), ...
                'AvailableBasisRank', rankAvailable, 'TrainingSessionCount', numel(training), ...
                'NVoxSel', settings.measurementCount, 'ActualNVoxSel', numel(selected), ...
                'MeanTrainCoverage', mean(coverage(modelRows)), ...
                'UnsupportedTrainFraction', mean(coverage(modelRows) == 0), ...
                'SolverConverged', solver(method).converged, 'SolverFlag', solver(method).flag, ...
                'SolverIterations', solver(method).iterations, 'SolverRelativeResidual', solver(method).relativeResidual);
            names = fieldnames(metrics);
            for j = 1:numel(names)
                row.(names{j}) = metrics.(names{j});
            end
            rowCount = rowCount + 1;
            rows{rowCount} = row;
        end
        if held == exampleIndex && seed == settings.seeds(1)
            example = struct('sessionID', sessionIDs(held), 'personID', personIDs(held), ...
                'mask', writeMask, 'truth', single(scoredTruth), 'predictions', single(scoredPredictions), ...
                'methods', methods, 'requestedRank', settings.basisDimension, 'actualRank', size(basis, 2), ...
                'availableRank', rankAvailable, 'seed', seed, 'measurementIndices', selected, ...
                'solver', solver, 'frames', settings.frames);
            if compareMask
                scoreIndex = cumsum(scoreRows);
                example.measurementIndices = scoreIndex(selected);
            end
            if useRegistered
                example.registeredMean = single([registered(scoreRows), scaled(scoreRows)]);
            end
        end
    end
    fprintf('Finished %s: %d training people, %d sensor layouts.\n', ...
        sessionIDs(held), numel(unique(personIDs(training))), numel(settings.seeds));
end
results = struct('settings', settings, 'summaryTable', struct2table(vertcat(rows{:})), ...
    'folds', {folds}, 'example', example, 'sessionIDs', sessionIDs, 'personIDs', personIDs, ...
    'target', 'Temporal maximum of maximum absolute principal strain, frames 3:10');
results.registeredRows = vertcat(registeredRows{:});
if compareMask
    results.maskCoverage = struct2table(vertcat(coverageRows{:}));
end
end
