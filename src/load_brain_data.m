function data = load_brain_data(dataRoot, frames)
% Load the fixed 19-session NR cohort and validate NIfTI geometry.

assert(isfolder(dataRoot), 'Dataset folder does not exist: %s', dataRoot);
assert(isequal(frames, 3:10), 'This experiment requires frames 3:10.');
folders = dir(fullfile(dataRoot, '**', 'U01_HJF_*_v4'));
folders = folders([folders.isdir]);
assert(~isempty(folders), 'No U01_HJF_*_v4 session folders found in %s.', dataRoot);
data = struct('sessionID', {}, 'personID', {}, 'mask', {}, ...
    'strain', {}, 'affine', {}, 'spacingMm', {});

for k = 1:numel(folders)
    token = regexp(folders(k).name, '^(U01_HJF_(\d{4})_\d{2})_v4$', 'tokens', 'once');
    assert(~isempty(token), 'Unexpected session folder name: %s', folders(k).name);
    sessionFolder = fullfile(folders(k).folder, folders(k).name);
    motion = dir(fullfile(sessionFolder, '*_NR_tMRI'));
    motion = motion([motion.isdir]);
    if isempty(motion)
        continue;
    end
    assert(numel(motion) == 1, 'Multiple NR folders in %s.', sessionFolder);
    motionFolder = fullfile(motion.folder, motion.name);
    paths = cell(1, 3);
    headers = cell(1, 3);
    paths{1} = unique_file(motionFolder, '*_E1_fit.nii.gz');
    headers{1} = niftiinfo(paths{1});
    header = headers{1};
    if numel(header.ImageSize) < 3 || ...
            ~isequal(double(header.ImageSize(1:3)), [155 155 155]) || ...
            max(abs(double(header.PixelDimensions(1:3)) - 1.5)) >= 1e-5
        fprintf('Skipping %s: outside NR/155/1.5-mm cohort.\n', token{1});
        continue;
    end
    for component = 2:3
        paths{component} = unique_file(motionFolder, sprintf('*_E%d_fit.nii.gz', component));
        headers{component} = niftiinfo(paths{component});
    end
    maskFolder = dir(fullfile(sessionFolder, '*_register_to_tMRI'));
    maskFolder = maskFolder([maskFolder.isdir]);
    assert(numel(maskFolder) == 1, 'Expected one registered tMRI folder in %s.', sessionFolder);
    maskPath = unique_file(fullfile(maskFolder.folder, maskFolder.name), '*_tMRIreg_brainmask.nii.gz');
    maskHeader = niftiinfo(maskPath);
    affine = validate_geometry(headers, maskHeader, frames);

    components = cell(1, 3);
    for component = 1:3
        volume = single(niftiread(paths{component}));
        components{component} = volume(:, :, :, frames);
    end
    clear volume;
    strain = peak_strain(components{1}, components{2}, components{3});
    clear components;
    rawMask = niftiread(maskPath);
    assert(all(isfinite(rawMask(:))), 'Mask contains nonfinite values: %s', maskPath);
    mask = logical(rawMask);
    assert(isequal(size(mask), size(strain)) && any(mask(:)), 'Invalid brain mask: %s', maskPath);
    strain(~mask) = NaN;
    assert(any(isfinite(strain(mask))), 'No complete finite strain histories in %s.', token{1});
    data(end + 1) = struct('sessionID', string(token{1}), ...
        'personID', string(token{1}(9:12)), 'mask', mask, 'strain', strain, ...
        'affine', affine, 'spacingMm', sqrt(sum(affine(1:3, 1:3).^2, 2)).');
    fprintf('Loaded %s: %d brain voxels, %.1f%% valid truth.\n', ...
        token{1}, nnz(mask), 100 * nnz(isfinite(strain(mask))) / nnz(mask));
end

assert(numel(data) == 19, 'Expected 19 NR/1.5-mm sessions; found %d.', numel(data));
assert(numel(unique([data.personID])) == 16, 'Expected 16 unique people.');
assert(numel(unique([data.sessionID])) == numel(data), 'Duplicate session folders found.');
[~, order] = sort([data.sessionID]);
data = data(order);
end

function path = unique_file(folder, pattern)
files = dir(fullfile(folder, pattern));
assert(numel(files) == 1, 'Expected one %s in %s; found %d.', pattern, folder, numel(files));
path = fullfile(files.folder, files.name);
end

function affine = validate_geometry(headers, maskHeader, frames)
reference = headers{1};
assert(numel(reference.ImageSize) == 4 && reference.ImageSize(4) >= max(frames), ...
    'Strain data must contain all selected time frames.');
affine = double(reference.Transform.T);
assert(isequal(size(affine), [4 4]) && all(isfinite(affine(:))) && abs(det(affine)) > eps, ...
    'Invalid NIfTI affine transform.');
allHeaders = [headers, {maskHeader}];
for k = 1:numel(allHeaders)
    h = allHeaders{k};
    assert(isequal(h.ImageSize(1:3), reference.ImageSize(1:3)), 'Strain/mask grid mismatch.');
    if k <= 3
        assert(isequal(h.ImageSize, reference.ImageSize), 'Principal-strain frame counts differ.');
    end
    spacing = double(h.PixelDimensions(1:3));
    transform = double(h.Transform.T);
    assert(max(abs(spacing - 1.5)) < 1e-5, 'Expected 1.5-mm spacing.');
    assert(max(abs(sqrt(sum(transform(1:3, 1:3).^2, 2)) - spacing(:))) < 1e-5, ...
        'Affine and header spacing disagree.');

    assert(max(abs(transform(:) - affine(:))) < 1e-5, 'Strain/mask affine mismatch.');
end
end
