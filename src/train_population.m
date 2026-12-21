function [meanField, basis, world, coverage, rankAvailable, selectionPrior] =     train_population(data, held, train, basisDimension, thresholdTraining)
% Build the prior and basis using training sessions and held-out geometry only.

mask = data(held).mask;
[i, j, k] = ind2sub(size(mask), find(mask));
voxelIndices = double([i j k]);
worldHomogeneous = [voxelIndices - 1, ones(nnz(mask), 1)] * data(held).affine;
world = worldHomogeneous(:, 1:3);
trainingFields = nan(nnz(mask), numel(train));
for column = 1:numel(train)
    session = data(train(column));
    volume = double(session.strain);
    volume(~session.mask) = NaN;
    query = [world, ones(size(world, 1), 1)] / session.affine;
    query = query(:, 1:3) + 1;
    nearInteger = abs(query - round(query)) < 1e-7;
    query(nearInteger) = round(query(nearInteger));
    interpolant = griddedInterpolant(volume, 'linear', 'none');
    trainingFields(:, column) = interpolant(query(:, 1), query(:, 2), query(:, 3));
end

[selectionPrior, coverage] = population_mean(trainingFields, mask);
meanField = selectionPrior;
if nargin >= 5 && thresholdTraining
    for column = 1:size(trainingFields, 2)
        values = trainingFields(:, column);
        valid = isfinite(values);
        if any(valid)
            values(valid & values < median(values(valid))) = 0;
        end
        trainingFields(:, column) = values;
    end
    meanField = population_mean(trainingFields, mask);
end
for column = 1:size(trainingFields, 2)
    missing = ~isfinite(trainingFields(:, column));
    trainingFields(missing, column) = meanField(missing);
end

trainingFields = trainingFields - mean(trainingFields, 2);
[U, S, ~] = svd(trainingFields, 'econ');
singularValues = diag(S);
rankTolerance = max(size(trainingFields)) * eps(max(singularValues));
rankAvailable = min(sum(singularValues > rankTolerance), max(numel(train) - 1, 0));
basis = U(:, 1:min(basisDimension, rankAvailable));
end

function [meanField, coverage] = population_mean(trainingFields, mask)
finite = isfinite(trainingFields);
coverage = mean(finite, 2);
zeroFilled = trainingFields;
zeroFilled(~finite) = 0;
counts = sum(finite, 2);
meanField = sum(zeroFilled, 2) ./ max(counts, 1);
meanField(counts == 0) = NaN;
clear zeroFilled finite;

if any(~isfinite(meanField))

    meanVolume = nan(size(mask), 'single');
    meanVolume(mask) = single(meanField);
    supported = mask & isfinite(meanVolume);
    assert(any(supported(:)), 'No training support in held-out anatomy.');
    [~, nearest] = bwdist(supported);
    meanField = double(meanVolume(nearest(mask)));
end
end
