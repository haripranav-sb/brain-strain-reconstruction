function metrics = score_reconstruction(truth, prediction, world)
% Score finite truth; a missing prediction on valid truth is a failure.

truth = double(truth(:));
prediction = double(prediction(:));
valid = isfinite(truth);
metrics = struct('RelativeError', NaN, 'Top5Dice', NaN, 'Top10Dice', NaN, ...
    'Top50Dice', NaN, 'Top95Dice', NaN, ...
    'PeakRelativeError', NaN, 'PeakDistanceMm', NaN, 'TruthPeak', NaN, ...
    'EstimatePeak', NaN, 'AnatomicalVoxelCount', numel(truth), ...
    'ValidTruthVoxelCount', nnz(valid), 'TruthCoverage', mean(valid), ...
    'PredictionCoverage', mean(isfinite(prediction)), ...
    'ScoredPredictionCoverage', nnz(valid & isfinite(prediction)) / max(nnz(valid), 1), ...
    'Failed', any(valid & ~isfinite(prediction)) || ~any(valid));
if any(valid)
    metrics.TruthPeak = max(truth(valid));
end
if metrics.Failed
    metrics.RelativeError = Inf;
    return;
end
observedTruth = truth(valid);
estimate = prediction(valid);
if norm(observedTruth) > eps
    metrics.RelativeError = norm(estimate - observedTruth) / norm(observedTruth);
end
[metrics.TruthPeak, truthPeakIndex] = max(observedTruth);
[metrics.EstimatePeak, estimatePeakIndex] = max(estimate);
if metrics.TruthPeak > eps
    metrics.PeakRelativeError = abs(metrics.EstimatePeak - metrics.TruthPeak) / metrics.TruthPeak;
end
coordinates = world(valid, :);
metrics.PeakDistanceMm = norm(coordinates(truthPeakIndex, :) - coordinates(estimatePeakIndex, :));
metrics.Top5Dice = percentile_dice(observedTruth, estimate, 95);
metrics.Top10Dice = percentile_dice(observedTruth, estimate, 90);
metrics.Top50Dice = percentile_dice(observedTruth, estimate, 50);
metrics.Top95Dice = percentile_dice(observedTruth, estimate, 5);
end

function value = percentile_dice(truth, prediction, percentile)

truthRegion = truth >= prctile(truth, percentile);
predictedRegion = prediction >= prctile(prediction, percentile);
value = 2 * nnz(truthRegion & predictedRegion) / (nnz(truthRegion) + nnz(predictedRegion));
end
