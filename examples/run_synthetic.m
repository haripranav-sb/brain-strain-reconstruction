projectFolder = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(projectFolder, 'src'));
settings = default_settings(projectFolder);
settings.exampleSession = 'synthetic_1';
settings.runFullCohort = false;
settings.measurementCount = 50;
settings.basisDimension = 2;
settings.seeds = 1;
settings.thresholdTraining = false;

[x, y, z] = ndgrid(linspace(-1, 1, 24));
mask = x.^2 + (y / 0.9).^2 + (z / 0.8).^2 < 1;
data = struct('sessionID', {}, 'personID', {}, 'mask', {}, ...
    'strain', {}, 'affine', {}, 'spacingMm', {});
for person = 1:4
    bump = exp(-6 * ((x - 0.04 * person).^2 + y.^2 + z.^2));
    strain = single(0.01 + (0.03 + person * 0.003) * bump + 0.002 * (x + 1));
    strain(~mask) = NaN;
    data(person) = struct('sessionID', "synthetic_" + person, ...
        'personID', string(person), 'mask', mask, 'strain', strain, ...
        'affine', diag([1.5 1.5 1.5 1]), 'spacingMm', [1.5 1.5 1.5]);
end
outputFolder = fullfile(settings.outputRoot, ...
    ['synthetic_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss_SSS'))]);
run_mps50_comparison(data, settings, outputFolder, settings.makeFigures);
fprintf('Synthetic results: %s\n', outputFolder);
