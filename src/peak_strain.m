function summary = peak_strain(E1, E2, E3)
% Maximum absolute principal strain; incomplete voxel histories remain missing.

assert(isequal(size(E1), size(E2), size(E3)), 'Principal-strain dimensions differ.');
valid = all(isfinite(E1) & isfinite(E2) & isfinite(E3), 4);
magnitude = max(max(abs(E1), abs(E2)), abs(E3));
summary = single(max(magnitude, [], 4));
summary(~valid) = NaN;
end
