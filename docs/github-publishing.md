# Publish on GitHub

Suggested repository name: `brain-strain-reconstruction`

Suggested description: `MATLAB comparison of population, low-rank SVD, graph, and hybrid brain strain reconstruction from sparse measurements.`

Suggested topics: `matlab`, `brain-biomechanics`, `mri`, `graph-signal-processing`, `svd`, `sparse-reconstruction`.

Create an empty repository under your account. To keep the initial push straightforward, leave GitHub's README, license, and .gitignore initialization options unchecked; those files are already included here.

From the extracted project directory:

```bash
git init -b main
git add .
git commit -m "Add brain strain reconstruction experiments and saved examples"
git remote add origin https://github.com/haripranav-sb/brain-strain-reconstruction.git
git push -u origin main
```

Use your actual repository URL if you choose another owner or name. You can also upload the extracted contents through GitHub's web interface. Keep `README.md`, `main.m`, and `src/` at the repository root rather than placing another project folder around them.

The included examples are selected derived images and aggregate tables. Original source NIfTIs, participant tables, measurement values, and MATLAB result volumes are not packaged. Source collection terms continue to apply to the derived examples.
