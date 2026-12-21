projectFolder = fileparts(mfilename('fullpath'));
addpath(fullfile(projectFolder, 'src'));

settings = default_settings(projectFolder);
settings.dataRoot = fullfile(projectFolder, 'data', 'BBIR');

outputFolder = run_experiment(settings);
