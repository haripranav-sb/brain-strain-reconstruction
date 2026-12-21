# Saved results

These examples are copied from the supplied project, before repository refactoring. They can be viewed directly on GitHub without MATLAB or the source data. No new reconstruction run was performed during packaging.

## Provenance

| Measurement count | Original saved run | Included numerical source |
| ---: | --- | --- |
| 500 | `results/strain_20261208_170252/` | [mps50_comparison.csv](sensors_500/mps50_comparison.csv) |
| 50,000 | `results/strain_20261208_172221/` | [mps50_comparison.csv](sensors_50000/mps50_comparison.csv) |

Both runs used rank 8, seeds 1–5, 19 sessions, and 16 people. The example images show session `U01_HJF_0015_01`, seed 1. Experiment metadata are in each budget directory's `experiment_info.csv`. CSV contents and copied PNG figures are unchanged. The overview chart is drawn from the MPS50-mask rows in those CSVs.

Both fits sample measurements inside the training-derived MPS50 mask and are scored on that same mask. The `full_brain` label describes its fit domain, not the measurement or evaluation domain.

![MPS50 metric comparison](mps50_metrics.png)

## MPS50 fit: 500 measurements

![Axial reconstruction with 500 measurements](sensors_500/mps50_mask/MPS_reconstruction_axial.png)

## MPS50 fit: 50,000 measurements

![Axial reconstruction with 50,000 measurements](sensors_50000/mps50_mask/MPS_reconstruction_axial.png)

## Signed error and global peaks

Positive signed error means underprediction. Peak projection panels show the maximum over the depth axis; peak distances in numerical exports use the full 3-D coordinates. Display colors saturate at the documented P99 limits without changing numerical metrics.

![Signed error for the 50,000-measurement MPS50 fit](sensors_50000/mps50_mask/MPS_signed_error_axial.png)

![Peak projection for the 50,000-measurement MPS50 fit](sensors_50000/mps50_mask/MPS_global_peaks_axial_MIP.png)

## All included panels

| Measurements | Fit domain | Reconstruction | Signed error | Peak projection |
| ---: | --- | --- | --- | --- |
| 500 | `full_brain` | [PNG](sensors_500/full_brain/MPS_reconstruction_axial.png) | [PNG](sensors_500/full_brain/MPS_signed_error_axial.png) | [PNG](sensors_500/full_brain/MPS_global_peaks_axial_MIP.png) |
| 500 | `mps50_mask` | [PNG](sensors_500/mps50_mask/MPS_reconstruction_axial.png) | [PNG](sensors_500/mps50_mask/MPS_signed_error_axial.png) | [PNG](sensors_500/mps50_mask/MPS_global_peaks_axial_MIP.png) |
| 50,000 | `full_brain` | [PNG](sensors_50000/full_brain/MPS_reconstruction_axial.png) | [PNG](sensors_50000/full_brain/MPS_signed_error_axial.png) | [PNG](sensors_50000/full_brain/MPS_global_peaks_axial_MIP.png) |
| 50,000 | `mps50_mask` | [PNG](sensors_50000/mps50_mask/MPS_reconstruction_axial.png) | [PNG](sensors_50000/mps50_mask/MPS_signed_error_axial.png) | [PNG](sensors_50000/mps50_mask/MPS_global_peaks_axial_MIP.png) |

The included figures and aggregate results derive from the [BBIR collection on NITRC](https://www.nitrc.org/frs/?group_id=1390). Source collection terms apply. Source NIfTIs, per-person tables, sensor values, and MATLAB result volumes are excluded.
