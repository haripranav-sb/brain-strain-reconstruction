function results = save_run(results, folder, makeFigures)
[results.personTable, results.aggregateTable] = export_results(results, folder);
resultsFile = fullfile(folder, 'results.mat');
save(resultsFile, 'results', '-v7.3');
if ~isempty(results.registeredRows)
    export_registered_comparison(results, folder);
end
if ~makeFigures
    return;
end
try
    results.ssimTable = example_ssim(results.example);
    writetable(results.ssimTable, fullfile(folder, 'example_ssim.csv'));
catch exception
    warning('brain_strain:SSIMExport', 'Example SSIM export failed: %s.', exception.message);
end
try
    results.peakTable = plot_strain_presentation(results, fullfile(folder, 'figures'));
catch exception
    warning('brain_strain:FigureExport', ...
        'Figure export failed: %s. Numerical results are saved in %s.', exception.message, folder);
end
save(resultsFile, 'results', '-v7.3');
end
