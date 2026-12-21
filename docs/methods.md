# Methods and experiments

## Training and measurements

For each held-out session, all sessions from the same person are excluded from training. Training fields are linearly interpolated into the held-out grid using NIfTI scanner-world coordinates. This is coordinate mapping, not an anatomical registration algorithm.

The population mean uses finite training values at each voxel. Voxels with no training support are filled from the nearest supported location. Missing values in individual training fields are replaced with the prior before centering and computing an economy SVD. The requested basis rank is capped by the available numerical rank; null modes are not added to reach a requested dimension.

Measurement locations are stratified by the unfiltered training mean, using five strata by default. Each session and seed gives a deterministic layout. Only finite held-out values are eligible for measurement. Their magnitudes are used at measured voxels and for evaluation; they do not determine the training prior, basis, or MPS50 threshold. Held-out masks, geometry, and finite-data availability are assumed known.

## Reconstruction methods

| Method | Fit |
| --- | --- |
| Population mean | Training prior without measurement calibration |
| Affine mean | Nonnegative scale and free intercept fitted to measured values |
| Sparse SVD | Ridge fit of centered low-rank coefficients at measured locations |
| Graph | Sparse measurement fit, physical graph smoothness, and a weak population prior |
| SVD + graph | Sparse SVD prediction plus a signed graph correction to its measurement residuals |

The graph connects the six face-neighbors within the fit domain. Edge weights are inverse squared voxel spacing. With sampling operator \(P\), observations \(y\), prior \(\mu\), and Laplacian \(L\), the graph estimate solves:

\[
\min_x \|Px-y\|_2^2+\lambda x^T Lx+\beta\|x-\mu\|_2^2.
\]

The hybrid solves the same type of problem for a correction, using residual observations and a zero correction prior. Corrections may be negative. Final physical strain predictions are clipped to zero. Graph systems use preconditioned conjugate gradients; a nonconverged solve is recorded as a failure rather than scored as a successful partial reconstruction.

The default ridge coefficient is 0.1, scaled by the mean diagonal of the observed-basis Gram matrix. Graph and hybrid weights are `lambda = 1`, `beta = 0.01`; solver tolerance is `1e-7` with at most 1,000 iterations. These are inherited experimental settings, not parameters tuned by this repository.

## Default: paired MPS50 domains

Set `experimentMode = "mps50_mask"`.

For each held-out session, retain voxels at or above the median of the unfiltered training mean within the native brain mask. Ties are retained, so the mask may contain more than half of the voxels.

The full-brain fit builds its prior, basis, and graph on the complete brain mask. The MPS50 fit rebuilds those objects inside the restricted mask using the original training magnitudes. Both receive the exact same measured locations and values sampled **inside MPS50**. Both are scored inside that same mask. The paired exporter checks mask coverage, measurement indices, measurement values, session IDs, and seeds before writing the combined comparison.

This experiment does not compare sensors sampled anywhere in the full brain against sensors sampled in MPS50. It changes the fitted domain while keeping measured inputs and evaluation voxels fixed. A requested count larger than the valid MPS50 domain is an error.

The mask-coverage output separately reports how much of the held-out whole brain's true top-5% region falls inside MPS50, and whether its first global maximum is included.

## Original: full versus zeroed training maps

```matlab
settings.experimentMode = "original";
settings.trainingModes = [false true];
```

`false` uses full training maps. `true` sets each interpolated training map's finite values below its own median to zero before fitting the prior and SVD basis. Missing values keep the normal fill behavior. Both conditions use layouts from the unfiltered training prior and score the full finite held-out brain domain. This is different from restricting the fit domain in the paired experiment.

For this original experiment only, the sampler caps the count at the number of finite available voxels and records the actual count. The paired MPS50 experiment requires the requested count exactly.

## Optional registered reference

In original mode, a nonempty `cohortAverageMapFolder` adds raw and sensor-scaled registered-mean scores. Sensor scaling fits one nonnegative multiplier to the same sparse measured values.

This external mean includes held-out participants and summarizes peak E1 over all frames. The reconstruction target uses maximum absolute principal strain over frames 3–10. Treat these reference scores as descriptive comparisons, not a leakage-free baseline with an identical target.

Reference exports include matched run scores, person means, and a paired person-bootstrap interval from 5,000 resamples. A sensitivity summary excludes sessions `U01_HJF_0002_01` and `U01_HJF_0003_01` from evaluation because the original project notes flag a strain-component swap. That summary does not retrain folds or recompute the supplied reference.
