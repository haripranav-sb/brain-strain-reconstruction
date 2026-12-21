function comparison = run_mps50_comparison(data, settings, outputFolder, makeFigures)

modes = ["full_brain", "mps50_mask"];
runs = cell(1, 2);
people = cell(1, 2);
aggregates = cell(1, 2);
for k = 1:2
    settings.mps50MaskMode = modes(k);
    folder = fullfile(outputFolder, modes(k));
    fprintf('\nFitting %s with %d measurements sampled inside MPS50.\n', ...
        modes(k), settings.measurementCount);
    results = run_reconstruction(data, settings);
    results = save_run(results, folder, makeFigures);
    runs{k} = results;
    people{k} = results.personTable;
    aggregates{k} = results.aggregateTable;
    aggregates{k}.fit_domain = repmat(modes(k), height(aggregates{k}), 1);
    aggregates{k}.score_domain = repmat("training_mean_mps50", height(aggregates{k}), 1);
end

assert(isequaln(runs{1}.maskCoverage, runs{2}.maskCoverage), 'MPS50 coverage differs.');
assert(isequal(runs{1}.example.mask, runs{2}.example.mask), 'Example masks differ.');
assert(numel(runs{1}.folds) == numel(runs{2}.folds), 'Fold counts differ.');
for k = 1:numel(runs{1}.folds)
    a = runs{1}.folds{k};
    b = runs{2}.folds{k};
    assert(a.heldoutSession == b.heldoutSession && a.seed == b.seed && ...
        isequal(a.measurementIndices, b.measurementIndices) && ...
        isequal(a.measurementValues, b.measurementValues), ...
        'Measured inputs differ between the paired runs.');
end
writetable(runs{1}.maskCoverage, fullfile(outputFolder, 'mps50_mask_coverage.csv'));
comparison = vertcat(aggregates{:});
writetable(comparison, fullfile(outputFolder, 'mps50_comparison.csv'));

keys = {'person', 'method'};
assert(isequal(people{1}(:, keys), people{2}(:, keys)), 'Person/method rows differ.');
paired = people{1}(:, keys);
metrics = {'relative_error', 'top5_dice', 'top50_dice', ...
    'peak_relative_error', 'peak_distance_mm', 'failed'};
for k = 1:numel(metrics)
    name = metrics{k};
    paired.(['full_brain_' name]) = people{1}.(name);
    paired.(['mps50_mask_' name]) = people{2}.(name);
    paired.(['delta_' name]) = people{2}.(name) - people{1}.(name);
end
writetable(paired, fullfile(outputFolder, 'mps50_paired_person_results.csv'));

end
