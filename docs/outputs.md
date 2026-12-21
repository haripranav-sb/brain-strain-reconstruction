# Outputs

## Generated files

The default pipeline saves each measurement-count/rank pair under `outputs/strain_<timestamp>/sensors_<count>_rank_<rank>/`.

| File or directory | Contents |
| --- | --- |
| `full_brain/` | Full-brain fit, scored on MPS50 |
| `mps50_mask/` | MPS50 fit, scored on MPS50 |
| `mps50_comparison.csv` | Both fit domains' aggregate scores |
| `mps50_mask_coverage.csv` | Per-session mask size, top-5% capture, and peak inclusion |
| `mps50_paired_person_results.csv` | Per-person paired metrics and restricted-minus-full deltas |

Each individual fit contains:

| File | Contents |
| --- | --- |
| `results.mat` | Settings, run table, training membership, sensor indices/values, and one example's truth/predictions |
| `runs.csv` | One row per held-out session, seed, and method |
| `person_results.csv` | Run means within each person |
| `aggregate_results.csv` | Equal-weight mean across people |
| `hybrid_vs_svd.csv` | Matched person-level SVD and hybrid scores |
| `experiment_info.csv` | Counts, frames, target, rank, selector, and metric conventions |
| `example_ssim.csv` | Exploratory SSIM on three example slices, when figures are enabled |
| `figures/` | PNG/PDF reconstructions, signed errors, peak projections, and `example_peak_metrics.csv` |

An `experiment_comparison.csv` at the timestamp directory combines all requested counts and ranks. In original mode, each condition is directly under that directory; zeroed-training conditions have the suffix `_MPS50_training`.

Optional registered-reference exports are `registered_mean_pairs.csv`, `registered_mean_people_*.csv`, and `registered_mean_summary.csv`.

Selected saved examples retain their original figure filenames and numerical CSV contents.

## Metrics

| Metric | Definition |
| --- | --- |
| `relative_error` | Euclidean norm of prediction error divided by truth norm on finite truth voxels |
| `top5_dice` | Dice overlap of the separately thresholded truth/prediction regions at their own 95th percentiles |
| `top10_dice`, `top50_dice`, `top95_dice` | Same convention, using percentiles 90, 50, and 5 |
| `peak_relative_error` | Absolute error between maximum values, divided by the true maximum |
| `peak_distance_mm` | Full 3-D distance between first maxima in scanner-world coordinates |
| `failed` | Failure indicator per run, averaged to a failure rate in summaries |

Percentile thresholds include ties using `>=`; a constant map therefore retains every voxel. A top-p% region may contain more than p% of the voxels. Peak ties use the first maximum in MATLAB voxel order. Metrics with a zero truth denominator remain undefined.

A nonfinite prediction at any finite truth voxel fails the run. Relative error becomes `Inf`, and overlap/peak errors remain undefined. Summary means propagate these failures instead of silently omitting them. Sessions and layouts are averaged within each person, then person means are averaged equally across the cohort.

## Figures

Reconstruction panels share the truth slice's zero-to-P99 scale. Signed-error panels share a symmetric range from their pooled P99 absolute slice error. Clipping affects display colors only. Signed error is truth minus prediction: red indicates underprediction, blue overprediction. Black indicates excluded or unavailable voxels.

The axial maximum-intensity projection retains each in-plane location's largest value over depth. Peak markers on slices appear only if the actual global maximum lies in that slice. MIP markers project the full 3-D maxima, while exported peak distances remain full 3-D distances.

In original mode, additional MPS50 display pages threshold each displayed map at its own median. These pages are visual summaries, not the training-only mask used in the default experiment. Registered-reference pages appear when the example includes those maps.

SSIM is exploratory: it uses the first seed and three slices chosen by maximum mask area, truth-derived intensity normalization, and zero-filled background within the mask bounding box. It is not a full-volume or cohort SSIM estimate.

## Regenerate plots

```matlab
addpath('src')
saved = load('/path/to/a/fit/results.mat', 'results');
plot_strain_presentation(saved.results, '/path/to/new/figures');
```

This uses saved predictions and does not retrain. Treat generated MATLAB workspaces as local research outputs; they contain example volumes and sensor values and are ignored by Git.
