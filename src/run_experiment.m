function outputFolder = run_experiment(settings)
for name = {'measurementCounts', 'basisDimensions'}
    values = settings.(name{1});
    validateattributes(values, {'numeric'}, ...
        {'vector', 'integer', 'positive', 'finite', 'nonempty'});
    assert(numel(unique(values)) == numel(values), '%s must be unique.', name{1});
end
assert(isscalar(string(settings.experimentMode)) && ...
    any(string(settings.experimentMode) == ["mps50_mask", "original"]), ...
    'experimentMode must be mps50_mask or original.');
assert(islogical(settings.trainingModes) && isvector(settings.trainingModes) && ...
    ~isempty(settings.trainingModes), 'trainingModes must be a logical vector.');
assert(numel(unique(settings.trainingModes)) == numel(settings.trainingModes), ...
    'trainingModes must be unique.');
if string(settings.experimentMode) == "original" && ...
        strlength(string(settings.cohortAverageMapFolder)) > 0
    assert(isfolder(settings.cohortAverageMapFolder), ...
        'The optional cohortAverageMapFolder does not exist.');
end
data = load_brain_data(settings.dataRoot, settings.frames);
outputFolder = fullfile(settings.outputRoot, ...
    ['strain_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(outputFolder), 'Output folder already exists.');
mkdir(outputFolder);
comparisons = {};
for count = settings.measurementCounts(:).'
    for rank = settings.basisDimensions(:).'
        settings.measurementCount = count;
        settings.basisDimension = rank;
        condition = sprintf('sensors_%d_rank_%d', count, rank);
        folder = fullfile(outputFolder, condition);
        if string(settings.experimentMode) == "mps50_mask"
            settings.thresholdTraining = false;
            settings.cohortAverageMapFolder = '';
            comparison = run_mps50_comparison(data, settings, folder, settings.makeFigures);
            comparison.condition = repmat(string(condition), height(comparison), 1);
            comparisons{end+1} = comparison;
        else
            settings.mps50MaskMode = "";
            for threshold = settings.trainingModes(:).'
                settings.thresholdTraining = threshold;
                label = string(condition);
                if threshold
                    label = label + "_MPS50_training";
                end
                results = run_reconstruction(data, settings);
                results = save_run(results, fullfile(outputFolder, label), settings.makeFigures);
                comparison = results.aggregateTable;
                comparison.condition = repmat(label, height(comparison), 1);
                comparisons{end+1} = comparison;
            end
        end
        writetable(vertcat(comparisons{:}), fullfile(outputFolder, 'experiment_comparison.csv'));
    end
end
fprintf('\nResults: %s\n', outputFolder);
end
