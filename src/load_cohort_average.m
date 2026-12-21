function [vol, info] = load_cohort_average(mapFolder, sessionID, quantity, stat, geometry)

if nargin < 3 || isempty(quantity), quantity = 'mps_max'; end
if nargin < 4 || isempty(stat), stat = 'mean'; end
quantity = validatestring(quantity, {'mps_max_norm', 'mps_max', 'disp_max'});
stat = validatestring(stat, {'mean', 'std'});

t = regexp(char(sessionID), '^U01_HJF_(\d{4})_(\d+)(?:_v4)?$', 'tokens', 'once');
assert(~isempty(t), 'load_cohort_average:id', 'Unrecognised session ID: %s', sessionID);
name = sprintf('U01_HJF_%s_%d_rot_U01_all_%s_%s.nii.gz', t{1}, str2double(t{2}), quantity, stat);
f = fullfile(mapFolder, name);
assert(isfile(f), 'load_cohort_average:missing', 'No cohort-average map: %s', f);

info = niftiinfo(f);
vol = double(niftiread(info));

if nargin >= 5 && ~isempty(geometry)

    d = max(abs(info.Transform.T(:) - double(geometry.affine(:))));
    assert(d < 1e-4, 'load_cohort_average:grid', ...
        'Affine of %s differs from the session geometry by %.3g mm.', name, d);
    assert(max(abs(info.PixelDimensions(1:3) - geometry.spacingMm(:)')) < 1e-4, ...
        'load_cohort_average:grid', 'Voxel size of %s differs from the session.', name);
end
end
