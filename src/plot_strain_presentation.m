function peakTable = plot_strain_presentation(results, outputFolder)

example = results.example;
mask = logical(example.mask);
truthValues = double(example.truth(:));
methods = string(example.methods(:));
assert(numel(methods) == 5, 'Expected the five current reconstruction methods.');
assert(size(example.predictions, 1) == nnz(mask), 'Prediction/mask dimensions disagree.');
assert(numel(truthValues) == nnz(mask), 'Truth/mask dimensions disagree.');
if ~isfolder(outputFolder), mkdir(outputFolder); end
names = {'Ground Truth', 'Population Mean', 'Affine Mean', 'Sparse SVD', 'Graph', 'Graph + SVD'};
validTruth = isfinite(truthValues);
brainIndices = find(mask);
volumes = cell(1, 6);
peaks = nan(6, 3);
peakValues = nan(6, 1);
failed = false(6, 1);
for field = 1:6
    if field == 1
        values = truthValues;
    else
        values = double(example.predictions(:, field - 1));
    end
    failed(field) = any(~isfinite(values(validTruth))) || ~any(validTruth);
    volume = nan(size(mask));
    volume(brainIndices(validTruth)) = values(validTruth);
    volumes{field} = volume;
    if ~failed(field)
        eligible = find(validTruth);
        [peakValues(field), local] = max(values(validTruth));
        [i, j, k] = ind2sub(size(mask), brainIndices(eligible(local)));
        peaks(field, :) = [i j k];
    end
end
peakError = abs(peakValues(2:6) - peakValues(1)) / peakValues(1);
peakDistance = nan(5, 1);

if isfield(results, 'summaryTable')
    runs = results.summaryTable;
    for method = 1:5
        selected = string(runs.HeldoutSubject) == string(example.sessionID) & ...
            string(runs.Method) == methods(method) & runs.SelectorSeed == example.seed;
        if nnz(selected) == 1
            peakError(method) = runs.PeakRelativeError(selected);
            peakDistance(method) = runs.PeakDistanceMm(selected);
        end
    end
end
peakTable = table(repmat(string(example.sessionID), 5, 1), methods, ...
    repmat(example.seed, 5, 1), repmat(peakValues(1), 5, 1), peakValues(2:6), ...
    peakError, peakDistance, repmat(peaks(1, :), 5, 1), peaks(2:6, :), ...
    'VariableNames', {'session', 'method', 'seed', 'truth_peak', 'prediction_peak', ...
    'peak_relative_error', 'peak_distance_mm', 'truth_ijk', 'prediction_ijk'});
writetable(peakTable, fullfile(outputFolder, 'example_peak_metrics.csv'));

strainLimit = upper_display_limit(volumes{1});
strainColors = turbo(256);
errorColors = interp1([0 0.5 1], [0.1 0.3 0.8; 1 1 1; 0.8 0.1 0.1], linspace(0, 1, 256));
views = {'Sagittal', 'Coronal', 'Axial'};
context = sprintf('%s | seed %d', example.sessionID, example.seed);
maskMode = "";
if isfield(results, 'settings') && isfield(results.settings, 'mps50MaskMode')
    maskMode = string(results.settings.mps50MaskMode);
end
if isfield(results, 'settings')
    context = sprintf('%s | %d measurements | requested rank %d', context, ...
        results.settings.measurementCount, results.settings.basisDimension);
    if isfield(results.settings, 'thresholdTraining') && results.settings.thresholdTraining
        context = [context ' | MPS50 training'];
    end
end
if maskMode == "full_brain"
    context = [context ' | full-brain fit, MPS50 evaluation'];
elseif maskMode == "mps50_mask"
    context = [context ' | MPS50 mask fit and evaluation'];
end
for dimension = 1:3
    other = setdiff(1:3, dimension);
    area = squeeze(sum(sum(mask, other(1)), other(2)));
    [~, index] = max(area(:));
    sliceMask = get_plane(mask, dimension, index);
    truthPlane = get_plane(volumes{1}, dimension, index);
    viewLimit = upper_display_limit(truthPlane);
    errorPlanes = cell(1, 5);
    for method = 1:5
        errorPlanes{method} = truthPlane - get_plane(volumes{method+1}, dimension, index);
    end
    errorLimit = upper_display_limit(abs(cat(3, errorPlanes{:})));
    [fig, layout] = new_page();
    for field = 1:6
        ax = nexttile(layout);
        draw_panel(ax, get_plane(volumes{field}, dimension, index), sliceMask, ...
            [0 viewLimit], strainColors);
        add_markers(ax, peaks(1, :), peaks(field, :), dimension, index, false, field > 1);
        title(ax, names{field}, 'FontSize', 16);
    end
    bar = colorbar(ax); bar.Layout.Tile = 'east';
    bar.Label.String = 'Maximum absolute principal strain';
    title(layout, sprintf('MPS reconstruction: %s slice %d\n%s', ...
        lower(views{dimension}), index, context), 'Interpreter', 'none', 'FontSize', 18);
    marker_note(fig, false, 'Color caps at truth slice P99.');
    save_page(fig, outputFolder, ['MPS_reconstruction_' lower(views{dimension})]);

    [fig, layout] = new_page();
    for method = 1:5
        ax = nexttile(layout);
        draw_panel(ax, errorPlanes{method}, ...
            sliceMask, [-errorLimit errorLimit], errorColors);
        add_markers(ax, peaks(1, :), peaks(method+1, :), dimension, index, false, true);
        title(ax, names{method+1}, 'FontSize', 16);
    end
    bar = colorbar(ax); bar.Layout.Tile = 'east';
    bar.Label.String = 'Truth - prediction';
    ax = nexttile(layout); axis(ax, 'off');
    text(ax, 0.05, 0.8, {'Red: underprediction', 'Blue: overprediction', ...
        'White: near-zero error', 'Black: outside valid tissue'}, ...
        'Units', 'normalized', 'FontSize', 14, 'VerticalAlignment', 'top');
    title(layout, sprintf('Signed error: %s slice %d\n%s', ...
        lower(views{dimension}), index, context), 'Interpreter', 'none', 'FontSize', 18);
    marker_note(fig, false, 'Color caps at pooled P99 absolute slice error.');
    save_page(fig, outputFolder, ['MPS_signed_error_' lower(views{dimension})]);

    if maskMode == ""
        [fig, layout] = new_page();
        for field = 1:6
            volume = volumes{field};
            finite = isfinite(volume);
            cutoff = NaN;
            if any(finite(:))
                cutoff = median(volume(finite));
                volume(volume < cutoff) = NaN;
            end
            ax = nexttile(layout);
            draw_panel(ax, get_plane(volume, dimension, index), ...
                sliceMask, [0 viewLimit], strainColors, 'No retained voxels in slice');
            title(ax, sprintf('%s | P50 %.4f', names{field}, cutoff), 'FontSize', 13);
        end
        bar = colorbar(ax); bar.Layout.Tile = 'east';
        bar.Label.String = 'Maximum absolute principal strain';
        title(layout, sprintf('MPS50: %s slice %d\n%s', ...
            lower(views{dimension}), index, context), 'Interpreter', 'none', 'FontSize', 18);
        page_note(fig, ['Each panel uses its own full-volume median. Black includes voxels below P50. ' ...
            'Color caps at truth slice P99.']);
        save_page(fig, outputFolder, ['MPS50_reconstruction_' lower(views{dimension})]);
    end

    if isfield(example, 'registeredMean')
        [fig, layout] = new_page();
        labels = {'Ground Truth', 'Registered Mean (Raw)', 'Registered Mean (Sensor-Scaled)', ...
            'Sparse SVD', 'Graph', 'Graph + SVD'};
        registeredPlanes = cell(1, 2);
        for k = 1:2
            volume = nan(size(mask));
            volume(brainIndices(validTruth)) = double(example.registeredMean(validTruth, k));
            registeredPlanes{k} = get_plane(volume, dimension, index);
        end
        planes = [{truthPlane}, registeredPlanes, ...
            cellfun(@(v) get_plane(v, dimension, index), volumes(4:6), 'UniformOutput', false)];
        for field = 1:6
            ax = nexttile(layout);
            draw_panel(ax, planes{field}, sliceMask, [0 viewLimit], strainColors);
            title(ax, labels{field}, 'FontSize', 14);
        end
        bar = colorbar(ax); bar.Layout.Tile = 'east';
        bar.Label.String = 'Strain';
        title(layout, sprintf('Subject-space comparison: %s slice %d\n%s', ...
            lower(views{dimension}), index, context), 'Interpreter', 'none', 'FontSize', 18);
        page_note(fig, ['Registered mean includes held-out participants and uses peak E1 over all frames. ' ...
            'Color caps at truth slice P99.']);
        save_page(fig, outputFolder, ['MPS_registered_mean_' lower(views{dimension})]);
    end
end

[fig, layout] = new_page();
dimension = 3;
projectionMask = any(mask, dimension);
for field = 1:6
    volume = volumes{field};
    volume(~isfinite(volume)) = -Inf;
    projection = max(volume, [], dimension);
    projection(~isfinite(projection)) = NaN;
    ax = nexttile(layout);
    draw_panel(ax, projection, projectionMask, [0 strainLimit], strainColors);
    add_markers(ax, peaks(1, :), peaks(field, :), dimension, NaN, true, field > 1);
    if failed(field)
        caption = sprintf('%s\nUnavailable / failed', names{field});
    elseif field == 1
        caption = sprintf('%s\nPeak = %.4f', names{field}, peakValues(field));
    else
        caption = sprintf('%s\nPeak = %.4f\nPeak RE = %.1f%%', names{field}, ...
            peakValues(field), 100 * peakError(field-1));
    end
    title(ax, caption, 'FontSize', 13);
end
bar = colorbar(ax); bar.Layout.Tile = 'east';
bar.Label.String = 'Maximum absolute principal strain';
title(layout, sprintf('Global peaks: axial maximum-intensity projection\n%s', context), ...
    'Interpreter', 'none', 'FontSize', 18);
marker_note(fig, true, 'Color caps at whole-volume truth P99.');
save_page(fig, outputFolder, 'MPS_global_peaks_axial_MIP');
end

function [fig, layout] = new_page()
fig = figure('Color', 'w', 'Position', [60 60 1600 900], 'Visible', 'off');
layout = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
layout.OuterPosition = [0.025 0.13 0.95 0.84];
end

function plane = get_plane(volume, dimension, index)
switch dimension
    case 1, plane = squeeze(volume(index, :, :));
    case 2, plane = squeeze(volume(:, index, :));
    case 3, plane = squeeze(volume(:, :, index));
end
end

function limit = upper_display_limit(values)
values = values(isfinite(values));
limit = eps;
if ~isempty(values)
    candidate = prctile(values, 99);
    if candidate <= 0
        candidate = max(values);
    end
    limit = max(candidate, eps);
end
end

function draw_panel(ax, plane, brain, limits, colors, emptyMessage)
if nargin < 6
    emptyMessage = 'Unavailable / failed';
end
values = plane.';
valid = brain.' & isfinite(values);
indices = ones(size(values));
indices(valid) = 1 + round((size(colors, 1)-1) * ...
    (values(valid)-limits(1)) / (limits(2)-limits(1)));
indices = min(max(indices, 1), size(colors, 1));
rgb = ind2rgb(indices, colors);
for channel = 1:3
    component = rgb(:, :, channel); component(~valid) = 0;
    rgb(:, :, channel) = component;
end
image(ax, rgb); set(ax, 'YDir', 'normal', 'Color', 'k');
axis(ax, 'image', 'off'); colormap(ax, colors); caxis(ax, limits);
[rows, columns] = find(brain);
if ~isempty(rows)

    xlim(ax, [max(0.5, min(rows)-5.5), min(size(brain,1)+0.5, max(rows)+5.5)]);
    ylim(ax, [max(0.5, min(columns)-5.5), min(size(brain,2)+0.5, max(columns)+5.5)]);
end
if ~any(valid(:))
    text(ax, 0.5, 0.5, emptyMessage, 'Units', 'normalized', ...
        'Color', 'w', 'HorizontalAlignment', 'center');
end
end

function add_markers(ax, truthPeak, predictionPeak, dimension, index, projection, showPrediction)
dimensions = setdiff(1:3, dimension);
hold(ax, 'on');
if all(isfinite(truthPeak)) && (projection || truthPeak(dimension) == index)
    plot(ax, truthPeak(dimensions(1)), truthPeak(dimensions(2)), 'p', ...
        'MarkerSize', 14, 'MarkerFaceColor', 'c', 'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
if showPrediction && all(isfinite(predictionPeak)) && ...
        (projection || predictionPeak(dimension) == index)
    plot(ax, predictionPeak(dimensions(1)), predictionPeak(dimensions(2)), 'd', ...
        'MarkerSize', 8, 'MarkerFaceColor', 'm', 'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
hold(ax, 'off');
end

function marker_note(fig, projection, scaleNote)
if projection
    note = ['Cyan star: true global peak. Magenta diamond: predicted global peak. ' ...
        'MIP collapses depth; peak values use the full 3-D field.'];
else
    note = ['Cyan star: true global peak. Magenta diamond: predicted global peak. ' ...
        'Shown only when the actual peak lies in this slice. See the peak MIP for all maxima.'];
end
page_note(fig, [note ' ' scaleNote]);
end

function page_note(fig, note)
annotation(fig, 'textbox', [0.035 0.025 0.93 0.07], 'String', note, ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'FontSize', 12);
end

function save_page(fig, folder, name)
cleanup = onCleanup(@() close(fig));
drawnow;
exportgraphics(fig, fullfile(folder, [name '.png']), 'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(fig, fullfile(folder, [name '.pdf']), 'ContentType', 'vector', 'BackgroundColor', 'white');
end
