function [predictions, solver] = reconstruct_methods(meanField, basis, L, selected, measured, settings)
% Population, affine, sparse SVD, graph, and SVD plus signed graph correction.

predictions = nan(numel(meanField), 5);
solver = repmat(struct('converged', true, 'flag', 0, ...
    'relativeResidual', 0, 'iterations', 0), 1, 5);
predictions(:, 1) = meanField;

meanObserved = meanField(selected);
centeredMean = meanObserved - mean(meanObserved);
denominator = centeredMean.' * centeredMean;
if abs(denominator) <= eps
    scale = 0;
else
    scale = max(0, centeredMean.' * (measured - mean(measured)) / denominator);
end
offset = mean(measured) - mean(meanObserved) * scale;
predictions(:, 2) = meanField * scale + offset;

if isempty(basis)
    predictions(:, 3) = meanField;
else
    observedBasis = basis(selected, :);
    gram = observedBasis.' * observedBasis;
    ridgeScale = trace(gram) / size(gram, 1);
    if ~isfinite(ridgeScale) || ridgeScale <= eps
        ridgeScale = 1;
    end
    coefficients = (gram + settings.svdRidge * ridgeScale * eye(size(gram))) ...
        \ (observedBasis.' * (measured - meanObserved));
    predictions(:, 3) = meanField + basis * coefficients;
end

predictions(:, 1:3) = max(predictions(:, 1:3), 0);

[predictions(:, 4), solver(4)] = solve_graph(L, selected, measured, meanField, ...
    settings.graphLambda, settings.graphPriorWeight, settings);

base = predictions(:, 3);
[correction, solver(5)] = solve_graph(L, selected, measured - base(selected), ...
    zeros(size(base)), settings.hybridLambda, settings.hybridPriorWeight, settings);
predictions(:, 5) = base + correction;
for method = 1:5
    if ~solver(method).converged
        predictions(:, method) = NaN;
    else
        finite = isfinite(predictions(:, method));
        predictions(finite, method) = max(predictions(finite, method), 0);
    end
end
end

function [prediction, info] = solve_graph(L, selected, measured, prior, lambda, beta, settings)

count = numel(prior);
observed = zeros(count, 1);
observed(selected) = 1;
system = spdiags(observed + beta, 0, count, count) + lambda * L;
rhs = beta * prior;
rhs(selected) = rhs(selected) + measured;
preconditioner = spdiags(diag(system), 0, count, count);
[prediction, flag, residual, iterations] = pcg(system, rhs, ...
    settings.solverTolerance, settings.solverMaxIterations, preconditioner, [], prior);
info = struct('converged', flag == 0, 'flag', flag, ...
    'relativeResidual', residual, 'iterations', iterations);
if flag ~= 0
    prediction(:) = NaN;
end
end
