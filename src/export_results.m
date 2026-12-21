function [people, aggregate] = export_results(results, outputFolder)

runs = results.summaryTable;
methods = ["subject_mean_only", "subject_mean_affine_sparse", ...
    "subject_mean_svd_sparse", "graph", "graph_svd_hybrid"];
methodOrder = [1 3 4 6 7];
metricSource = {'RelativeError', 'Top5Dice', 'Top10Dice', 'Top50Dice', 'Top95Dice', 'PeakRelativeError', ...
    'PeakDistanceMm', 'TruthCoverage', 'PredictionCoverage', 'Failed'};
metricNames = {'relative_error', 'top5_dice', 'top10_dice', 'top50_dice', 'top95_dice', 'peak_relative_error', ...
    'peak_distance_mm', 'truth_coverage', 'prediction_coverage', 'failed'};
selector = unique(runs.Selector);
assert(isscalar(selector), 'Expected one sensor selector per condition.');
personIDs = unique(runs.HeldoutPerson);
rows = cell(numel(personIDs) * numel(methods), 1);
index = 0;
for person = personIDs(:).'
    for method = 1:numel(methods)
        selected = runs.HeldoutPerson == person & runs.Method == methods(method);
        r = struct('person', person, 'method', methods(method), 'selector', selector, ...
            'basis_dim', results.settings.basisDimension, 'n_vox_sel', results.settings.measurementCount, ...
            'group_count', nnz(selected));
        r.basis_rank_min = min(runs.BasisRank(selected));
        r.basis_rank_max = max(runs.BasisRank(selected));
        r.actual_n_vox_sel_min = min(runs.ActualNVoxSel(selected));
        r.actual_n_vox_sel_max = max(runs.ActualNVoxSel(selected));

        for metric = 1:numel(metricNames)
            r.(metricNames{metric}) = mean(runs.(metricSource{metric})(selected));
        end
        r.method_order = methodOrder(method);
        index = index + 1;
        rows{index} = r;
    end
end
people = struct2table(vertcat(rows{:}));
rows = cell(numel(methods), 1);
for method = 1:numel(methods)
    selected = people.method == methods(method);
    r = struct('method', methods(method), 'selector', selector, ...
        'basis_dim', results.settings.basisDimension, 'n_vox_sel', results.settings.measurementCount, ...
        'n_people', nnz(selected));
    r.basis_rank_min = min(people.basis_rank_min(selected));
    r.basis_rank_max = max(people.basis_rank_max(selected));
    r.actual_n_vox_sel_min = min(people.actual_n_vox_sel_min(selected));
    r.actual_n_vox_sel_max = max(people.actual_n_vox_sel_max(selected));
    for metric = 1:numel(metricNames)
        r.(metricNames{metric}) = mean(people.(metricNames{metric})(selected));
    end
    r.method_order = methodOrder(method);
    rows{method} = r;
end
aggregate = struct2table(vertcat(rows{:}));

svdRows = people(people.method == "subject_mean_svd_sparse", :);
hybridRows = people(people.method == "graph_svd_hybrid", :);
assert(isequal(svdRows.person, hybridRows.person), 'Paired method rows are misaligned.');
paired = table(svdRows.person, 'VariableNames', {'person'});
pairedMetrics = {'relative_error', 'top5_dice', 'top50_dice', 'top95_dice', 'peak_relative_error', 'peak_distance_mm'};
for k = 1:numel(pairedMetrics)
    name = pairedMetrics{k};
    paired.(['svd_' name]) = svdRows.(name);
    paired.(['hybrid_' name]) = hybridRows.(name);
end
paired.hybrid_error_improvement = svdRows.relative_error - hybridRows.relative_error;
paired.hybrid_top5dice_improvement = hybridRows.top5_dice - svdRows.top5_dice;
paired.hybrid_peak_error_improvement = svdRows.peak_relative_error - hybridRows.peak_relative_error;
paired.hybrid_peak_distance_improvement = svdRows.peak_distance_mm - hybridRows.peak_distance_mm;
paired.hybrid_better_error = hybridRows.relative_error < svdRows.relative_error;
paired.hybrid_better_top5dice = hybridRows.top5_dice > svdRows.top5_dice;
paired.hybrid_better_peak_error = hybridRows.peak_relative_error < svdRows.peak_relative_error;
paired.hybrid_better_peak_distance = hybridRows.peak_distance_mm < svdRows.peak_distance_mm;
parameter = ["motion"; "summaryMetric"; "principalStrainMode"; "frames"; ...
    "source_sessions"; "source_people"; "evaluated_people"; "target"; "prior_mapping"; ...
    "ssim_scope"; "measurement_count"; "seeds"; "basis_dimension"];
value = ["NR"; "max"; "maxabs"; "3:10"; string(numel(results.sessionIDs)); ...
    string(numel(unique(results.personIDs))); string(numel(personIDs)); string(results.target); ...
    "scanner_world_linear"; "example session, three 2-D slices, first sensor seed"; ...
    string(results.settings.measurementCount); string(mat2str(results.settings.seeds)); ...
    string(results.settings.basisDimension)];
parameter = [parameter; "dice_region_definition"; "basis_rank_min"; "basis_rank_max"];
value = [value; "Top-p%: values >= percentile(100-p), separately for truth/prediction; ties included"; ...
    string(min(runs.BasisRank)); string(max(runs.BasisRank))];
info = table(parameter, value);
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end
writetable(runs, fullfile(outputFolder, 'runs.csv'));
writetable(people, fullfile(outputFolder, 'person_results.csv'));
writetable(aggregate, fullfile(outputFolder, 'aggregate_results.csv'));
writetable(paired, fullfile(outputFolder, 'hybrid_vs_svd.csv'));
writetable(info, fullfile(outputFolder, 'experiment_info.csv'));
end
