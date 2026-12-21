function export_registered_comparison(results, outputFolder)

runs = results.summaryTable;
registered = results.registeredRows;
reference = table([registered.HeldoutSubject].', [registered.SelectorSeed].', ...
    [registered.SensorScale].', 'VariableNames', {'HeldoutSubject', 'SelectorSeed', 'SensorScale'});
key = @(T) string(T.HeldoutSubject) + "|" + string(T.SelectorSeed);
assert(numel(unique(key(reference))) == height(reference), 'Duplicate reference rows.');
[matched, location] = ismember(key(runs), key(reference));
assert(all(matched), 'A reconstruction is missing its registered reference.');
metrics = {'RelativeError', 'PeakRelativeError', 'PeakDistanceMm', 'Top5Dice', 'Top10Dice', 'Top50Dice'};
types = {'Raw', 'SensorScaled'};
longRows = cell(numel(metrics) * numel(types), 1);
row = 0;
for type = types
    scores = [registered.(type{1})];
    for metric = metrics
        name = metric{1};
        baseline = reshape([scores.(name)], [], 1);
        baseline = baseline(location);
        model = runs.(name);
        improvement = baseline - model;
        if startsWith(name, 'Top')
            improvement = model - baseline;
        end
        row = row + 1;
        longRows{row} = table(runs.HeldoutSubject, runs.HeldoutPerson, runs.SelectorSeed, ...
            runs.Method, repmat(string(type{1}), height(runs), 1), ...
            repmat(string(name), height(runs), 1), model, baseline, improvement, ...
            reference.SensorScale(location), runs.ActualNVoxSel, ...
            'VariableNames', {'Session', 'Person', 'Seed', 'Method', 'Reference', ...
            'Metric', 'PredictionScore', 'ReferenceScore', 'Improvement', ...
            'ReferenceSensorScale', 'ActualMeasurementCount'});
    end
end
pairs = vertcat(longRows{:});
writetable(pairs, fullfile(outputFolder, 'registered_mean_pairs.csv'));

summaries = cell(2, 1);
for sensitivity = 1:2
    rows = pairs;
    subset = "all_sessions";
    if sensitivity == 2
        subset = "exclude_0002_01_and_0003_01_from_evaluation";
        rows = rows(~ismember(rows.Session, ["U01_HJF_0002_01", "U01_HJF_0003_01"]), :);
    end
    [group, method, baseline, metric, person] = findgroups( ...
        rows.Method, rows.Reference, rows.Metric, rows.Person);
    delta = splitapply(@mean, rows.Improvement, group);
    modelScore = splitapply(@mean, rows.PredictionScore, group);
    referenceScore = splitapply(@mean, rows.ReferenceScore, group);
    people = table(person, method, baseline, metric, modelScore, referenceScore, delta, ...
        'VariableNames', {'Person', 'Method', 'Reference', 'Metric', ...
        'PredictionScore', 'ReferenceScore', 'Improvement'});
    writetable(people, fullfile(outputFolder, sprintf('registered_mean_people_%s.csv', subset)));
    [group, method, baseline, metric] = findgroups(method, baseline, metric);
    stream = RandStream('mt19937ar', 'Seed', 20261204);
    summary = cell(numel(method), 1);
    for k = 1:numel(method)
        selected = group == k;
        valid = selected & isfinite(delta);
        d = delta(valid);
        n = numel(d);
        ci = [NaN NaN];
        if n >= 2
            samples = randi(stream, n, n, 5000);
            ci = prctile(mean(d(samples), 1), [2.5 97.5]);
        end
        summary{k} = table(subset, method(k), baseline(k), metric(k), ...
            nnz(selected), n, mean(modelScore(valid)), mean(referenceScore(valid)), ...
            mean(d), ci(1), ci(2), 'VariableNames', {'EvaluationSubset', ...
            'Method', 'Reference', 'Metric', 'TotalPeople', 'FinitePairs', ...
            'PredictionScore', 'ReferenceScore', 'Improvement', 'CI95Low', 'CI95High'});
    end
    if ~isempty(summary)
        summaries{sensitivity} = vertcat(summary{:});
    end
end
writetable(vertcat(summaries{:}), fullfile(outputFolder, 'registered_mean_summary.csv'));
end
