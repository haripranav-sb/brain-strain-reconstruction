function selected = select_measurements(meanField, available, count, strataCount, seed, sessionID)
% Sample reproducibly across strata of the unfiltered training mean.

count = min(count, numel(available));
sessionCode = double(char(sessionID));
sessionSeed = mod(sum(sessionCode .* (1:numel(sessionCode))), 100000);
previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng));
rng(seed + 100000 * sessionSeed, 'twister');
[~, order] = sort(meanField(available), 'ascend');
edges = round(linspace(1, numel(available) + 1, strataCount + 1));
perStratum = floor(count / strataCount);
remainder = mod(count, strataCount);
local = zeros(0, 1);
for stratum = 1:strataCount
    bin = order(edges(stratum):edges(stratum + 1) - 1);
    take = min(perStratum + double(stratum <= remainder), numel(bin));
    if take > 0
        pick = bin(randperm(numel(bin), take));
        local = [local; pick(:)];
    end
end
if numel(local) < count
    remaining = setdiff((1:numel(available)).', local, 'stable');
    extra = remaining(randperm(numel(remaining), count - numel(local)));
    local = [local; extra(:)];
end
selected = available(local);
end
