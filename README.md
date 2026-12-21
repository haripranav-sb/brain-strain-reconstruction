# Brain Strain Reconstruction

MATLAB experiments for reconstructing three-dimensional brain strain fields from sparse voxel measurements. The project compares a population mean, an affine-calibrated mean, a low-rank SVD fit, graph regularization, and an SVD–graph hybrid using leave-one-person-out evaluation.

The default experiment compares fitting on the full brain against fitting inside a training-derived MPS50 mask. Both fits receive identical measurements inside that mask and are evaluated on the same voxels.

## Results at a glance

These results come from the saved experiments included with the original project: 19 neck-rotation sessions from 16 people, rank 8, and five measurement layouts per session. Runs are averaged within each person, then equally across people. The figures and CSVs are included in [examples/results](examples/results); MATLAB and the source dataset are not needed to view them.

![Saved MPS50 reconstruction metrics](examples/results/mps50_metrics.png)

| Method | Relative error, 500 measurements | Top-5% Dice, 500 | Relative error, 50,000 measurements | Top-5% Dice, 50,000 |
| --- | ---: | ---: | ---: | ---: |
| Population mean | 0.3776 | 0.1463 | 0.3776 | 0.1463 |
| Affine mean | 0.2950 | 0.1463 | 0.2945 | 0.1463 |
| Sparse SVD | 0.3165 | 0.2303 | 0.3148 | 0.2301 |
| Graph | 0.3326 | 0.2829 | 0.0693 | 0.8903 |
| SVD + graph | 0.2966 | 0.2636 | 0.0898 | 0.8223 |

The table reports **MPS50-mask fits scored inside MPS50**. Relative error is a ratio, with lower values better; Dice ranges from 0 to 1, with higher values better. The two measurement budgets should be read as separate runs; their sampled locations are not guaranteed to be nested. The CSVs also contain the full-brain fits evaluated on that same mask.

An example with 50,000 measurements:

![Ground truth and five reconstructed fields on an axial slice](examples/results/sensors_50000/mps50_mask/MPS_reconstruction_axial.png)

See the [result gallery](examples/results/README.md) for the 500-measurement example, signed errors, peak projections, and the original output provenance. These are existing experimental results, not a rerun of the refactored code.

## Requirements

- MATLAB R2022a or newer
- Image Processing Toolbox for NIfTI input, nearest-neighbor filling, and example SSIM
- The BBIR strain files described in [docs/data-layout.md](docs/data-layout.md), for a real-data run

The source files are ordinary MATLAB functions. No external MATLAB packages or parallel pool are required. Loading the original 4-D volumes can require several GB of memory.

## Run

Download or clone the repository and open MATLAB in its root directory.

To try the numerical pipeline on small synthetic fields without downloading the study data:

```matlab
run('examples/run_synthetic.m')
```

For a real-data run, obtain the source data, edit `settings.dataRoot` in [main.m](main.m), and run:

```matlab
main
```

The defaults evaluate both 500 and 50,000 measurements at rank 8, with five layouts per session. For a shorter diagnostic, use:

```matlab
addpath('src')
settings = default_settings();
settings.dataRoot = '/path/to/extracted/BBIR';
settings.runFullCohort = false;
settings.measurementCounts = 500;
settings.seeds = 1;
outputFolder = run_experiment(settings);
```

The diagnostic evaluates the example person's sessions while training on the other people. It still loads the complete cohort. Set `settings.makeFigures = false` to save only numerical results.

All configurable parameters are in [src/default_settings.m](src/default_settings.m). To run the original full-domain versus zeroed-training experiment, set `settings.experimentMode = "original"`. Details of both experiments and the optional registered-mean reference are in [docs/methods.md](docs/methods.md).

## Repository layout

| Path | Contents |
| --- | --- |
| `main.m` | Local data path and real-data entry script |
| `src/default_settings.m` | Experiment and solver settings |
| `src/run_experiment.m` | Loads the cohort once and runs each condition |
| `src/` | Data loading, training, reconstruction, scoring, export, and plotting functions |
| `examples/run_synthetic.m` | Small example that needs no participant data |
| `examples/results/` | Saved PNG figures, aggregate CSVs, and experiment metadata |
| `tests/` | Synthetic MATLAB tests |
| `docs/` | Input layout, methods, outputs, and publishing instructions |
| `data/` | Local source data; ignored by Git except its README |
| `outputs/` | Generated runs; created as needed and ignored by Git |

## Data source

The brain biomechanics imaging data used by this project come from the [Brain Biomechanics Imaging Resources (BBIR) collection on NITRC](https://www.nitrc.org/frs/?group_id=1390), the same collection used in [brain-tasc-dmd](https://github.com/haripranav-sb/brain-tasc-dmd).

Download the data from NITRC and follow the collection's release notes, citation guidance, access requirements, and data-use terms. This repository includes selected derived figures and aggregate results; participant NIfTI files and saved MATLAB volumes are excluded. The expected processed file names and cohort checks are documented in [docs/data-layout.md](docs/data-layout.md).

## Outputs

Each real-data run creates `outputs/strain_<timestamp>/`. In the default experiment, each `sensors_<count>_rank_<rank>/` directory contains paired `full_brain/` and `mps50_mask/` fits, their CSV summaries, and a comparison table. Numerical results are saved before figure export.

See [docs/outputs.md](docs/outputs.md) for filenames, metric definitions, and commands to regenerate figures from saved predictions.

## Tests and validation

```matlab
testResults = runtests('tests');
assertSuccess(testResults);
```

The tests cover the strain summary, physical graph weights, analytical reconstruction cases, sensor reproducibility, person exclusion, hidden-truth independence, scanner-coordinate mapping, failure handling, aggregation, paired MPS50 inputs, and output files. They use synthetic data.

MATLAB was unavailable during repository preparation, so the MATLAB test suite and real-data pipeline have not been rerun after refactoring. The reconstruction, training, selection, scoring, and NIfTI-loading calculations were retained; the main changes are configuration, orchestration, plotting cleanup, and packaging.

## Scope

The loader targets the original 19-session, 16-person NR cohort on 155 × 155 × 155 grids with 1.5-mm voxels. Training maps are interpolated through their NIfTI scanner coordinates; this does not perform cross-person anatomical registration.

The reconstruction target is the temporal maximum of the **largest absolute principal strain** over frames 3–10. Both tensile and compressive magnitudes contribute. Existing filenames use `MPS`, but this target differs from maximum tensile principal strain alone. MPS50 is a strain threshold derived from training, not a geometric shell or a label for noise.

This is a research implementation. The saved results describe the supplied cohort and settings.

## License

The source code is provided under the [MIT License](LICENSE). BBIR data and data-derived figures remain subject to the source collection's applicable terms.
