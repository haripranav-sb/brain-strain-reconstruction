function ssimTable = example_ssim(example)
mask = example.mask;
truth = nan(size(mask));
truth(mask) = double(example.truth);
predictions = cell(1, 5);
for method = 1:5
    predictions{method} = nan(size(mask));
    predictions{method}(mask) = double(example.predictions(:, method));
end
slices = zeros(1, 3);
[~, slices(1)] = max(squeeze(sum(sum(mask, 2), 3)));
[~, slices(2)] = max(squeeze(sum(sum(mask, 1), 3)));
[~, slices(3)] = max(squeeze(sum(sum(mask, 1), 2)));
scores = nan(5, 3);
for method = 1:5

    if example.solver(method).converged && all(isfinite(example.predictions(:, method)))
        for dimension = 1:3
            scores(method, dimension) = slice_ssim(truth, predictions{method}, mask, dimension, slices(dimension));
        end
    end
end
ssimTable = table(repmat(example.sessionID, 5, 1), example.methods(:), ...
    repmat(example.seed, 5, 1), scores(:, 1), scores(:, 2), scores(:, 3), ...
    mean(scores, 2, 'omitnan'), 'VariableNames', ...
    {'session', 'method', 'seed', 'SSIM_Sagittal', 'SSIM_Coronal', 'SSIM_Axial', 'SSIM_Mean'});
ssimTable.valid_slice_count = sum(isfinite(scores), 2);
ssimTable.sagittal_index = repmat(slices(1), 5, 1);
ssimTable.coronal_index = repmat(slices(2), 5, 1);
ssimTable.axial_index = repmat(slices(3), 5, 1);

end

function image = get_slice(volume, dimension, index)
switch dimension
    case 1
        image = squeeze(volume(index, :, :));
    case 2
        image = squeeze(volume(:, index, :));
    case 3
        image = squeeze(volume(:, :, index));
end
end

function value = slice_ssim(truth, prediction, mask, dimension, index)
truthImage = double(get_slice(truth, dimension, index));
predictionImage = double(get_slice(prediction, dimension, index));
maskImage = logical(get_slice(mask, dimension, index));
valid = maskImage & isfinite(truthImage) & isfinite(predictionImage);
value = NaN;
if nnz(valid) < 25 || exist('ssim', 'file') ~= 2
    return;
end
minimum = min(truthImage(valid));
dynamicRange = max(truthImage(valid)) - minimum;
if ~isfinite(dynamicRange) || dynamicRange <= eps
    return;
end
truthNormalized = (truthImage - minimum) / dynamicRange;
predictionNormalized = (predictionImage - minimum) / dynamicRange;
truthNormalized(~valid) = 0;
predictionNormalized(~valid) = 0;
[rows, columns] = find(maskImage);
rows = min(rows):max(rows);
columns = min(columns):max(columns);
try
    value = ssim(predictionNormalized(rows, columns), truthNormalized(rows, columns), 'DynamicRange', 1);
catch
    value = ssim(predictionNormalized(rows, columns), truthNormalized(rows, columns));
end
end
