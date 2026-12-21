function L = brain_laplacian(mask, spacingMm)
% Six face neighbors, weighted by inverse squared voxel spacing.

node = zeros(size(mask), 'uint32');
node(mask) = uint32(1:nnz(mask));
first = cell(3, 1);
second = cell(3, 1);
weight = cell(3, 1);
for dimension = 1:3
    left = {':', ':', ':'};
    right = left;
    left{dimension} = 1:size(mask, dimension) - 1;
    right{dimension} = 2:size(mask, dimension);
    a = node(left{:});
    b = node(right{:});
    connected = a > 0 & b > 0;
    first{dimension} = double(a(connected));
    second{dimension} = double(b(connected));
    weight{dimension} = ones(nnz(connected), 1) / spacingMm(dimension)^2;
end
first = vertcat(first{:});
second = vertcat(second{:});
weight = vertcat(weight{:});
adjacency = sparse([first; second], [second; first], [weight; weight], nnz(mask), nnz(mask));
L = spdiags(sum(adjacency, 2), 0, nnz(mask), nnz(mask)) - adjacency;
end
