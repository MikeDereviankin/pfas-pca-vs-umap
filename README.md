![pfas-pca-vs-umap](figures/banner.png)

# PFAS fingerprinting: imputation, normalization and PCA versus UMAP

Mike Dereviankin, McMaster University, 2026.

[![PCA morphing into UMAP for the same 328 fingerprints](figures/pca-to-umap.gif)](docs/pfas-pca-vs-umap-tour.mp4)

*The same 328 fingerprints as PCA (separate islands) and UMAP (the plume as one pathway). Click for the 37-second video tour.*

A reproducible R workflow for PFAS fingerprinting: how 328 groundwater samples from an AFFF-impacted site, each with 43 PFAS, go from a lab table to a map of fingerprints. The sample dataset in `data/` runs end to end, and the scripts work on any table with the same layout. It covers three steps only: imputing non-detects, choosing a normalization, and comparing PCA with UMAP. Clustering, fate and transport, and classification are not included.

![Workflow: lab table, imputation, normalization, PCA versus UMAP](figures/workflow.png)

## Run it

Clone the repository and run from its root:

```
Rscript run_workflow.R
```

It takes about 5 to 10 minutes, most of it in the UMAP sensitivity grid. Required R packages: `mice`, `uwot`, `FNN`, `ggplot2`, `patchwork`, `jsonlite`. The random seed is fixed (714), so results repeat exactly.

Outputs go to `results/` (tables) and `figures/` (light and dark versions of each figure).

## Step 1. Imputation of non-detects

**Problem.** 46.9% of all values are non-detects, recorded as 0. A zero is not a true zero: the compound may be present below the detection limit. Zeros also break any log-ratio transform, and setting them all to one value (such as half the detection limit) adds artificial structure.

**Method.** Multiple imputation by chained equations (MICE), on the log10 scale:

- Non-detects are set to missing. Each analyte gets an assumed method detection limit (MDL) from `data/assumed_detection_limits.csv`, lowered where needed so that no detected value sits below its MDL.
- Each missing value is predicted by Bayesian linear regression from the analytes that correlate with it, plus three site covariates: distance from the Burn Building, position along the groundwater flow path, and the sample's total detected PFAS.
- A regression fitted to detects predicts values above the MDL, so each analyte's imputed values are rescaled, keeping their rank order, into the interval from MDL/10 to the MDL. MICE decides which non-detects are likely higher or lower; the detection limit decides how high they can be.
- Five imputations are run and averaged on the log scale.

**Check.** Imputed values make up a median 0.001% of each sample's total (maximum 0.9%), so they fill the gaps without changing any fingerprint. Replace the assumed MDLs with laboratory values where available.

![Representative fingerprint for six sampling areas](figures/Fig02_example_fingerprints.png)

**Outputs.** `results/01_nondetect_summary.csv` (non-detect fraction, MDL and median imputed value per analyte); `figures/Fig02_example_fingerprints.png` (one representative fingerprint per area).

## Step 2. Normalization

**Problem.** Fingerprints are compared by shape, not size, and most multivariate methods work best on roughly normal, symmetric variables. Concentrations span several orders of magnitude and are strongly skewed.

**Method.** Seven transforms are applied to the imputed concentrations, and each analyte is tested with Shapiro-Wilk:

| Transform | Median W |
| --- | --- |
| Centred log-ratio (CLR) | 0.907 |
| log10 percent | 0.864 |
| Square-root percent | 0.842 |
| Arcsine square root | 0.839 |
| log10 concentration | 0.790 |
| Percent of total | 0.646 |
| Raw concentration | 0.375 |

W = 1 is perfectly normal. Data from several sources are multimodal by nature, so no transform passes for every analyte; the test ranks the transforms rather than certifying normality.

**Result.** CLR ranks first and is used for PCA. It is also the standard transform for compositional data: it removes the constant-sum constraint of percentages, and it needed the imputation in Step 1, since the log of zero is undefined.

![Shapiro-Wilk W for each analyte under seven transforms](figures/Fig03_normalization_shapiro.png)

**Outputs.** `results/02_shapiro_summary.csv`, `results/02_shapiro_by_analyte.csv`, `figures/Fig03_normalization_shapiro.png`.

## Step 3. PCA versus UMAP

**PCA** rotates the data onto the directions of greatest variance across all samples. It is linear and keeps the big picture: large distances stay large. Here it is computed on the CLR data; the first two components explain 56% of the variance (39% and 17%).

**UMAP** builds a graph of each sample's nearest neighbours and lays it out so that neighbours stay together. It is non-linear and keeps local structure: who sits next to whom. The site UMAP is a fixed three-dimensional embedding of the square-root percent profiles (15 neighbours, minimum distance 0.1, Euclidean distance), read from `data/presentation_umap_v5.csv` rather than recomputed, so every figure uses the same map.

**What each map shows (`figures/Fig04_pca_vs_umap.png`).** PCA separates the sampling areas into islands, and the downgradient canal samples overlap Burn Storage. UMAP lays the samples out as a continuous pathway from the Burn Building, through Burn Storage, to the canal, with the canal samples strung between the upstream canal water and the site: the flow path and the mixing are visible on one map.

![PCA versus UMAP of the site](figures/Fig04_pca_vs_umap.png)

**How each map is scored (`results/03_embedding_comparison.csv`).**

- Local structure: trustworthiness and continuity at 15 neighbours. Are a sample's neighbours on the map its true neighbours in the 43-analyte data, and the reverse?
- Global structure: Spearman correlation between all pairwise distances before and after.
- Same-area neighbours: the share of each sample's 15 nearest map neighbours from its own sampling area.

PCA scores higher on global structure, as expected for a linear method. UMAP keeps local neighbourhoods (trustworthiness 0.95) while bending the layout to follow the gradient between sources. The two maps answer different questions: PCA says which groups differ most; UMAP says how samples connect.

**UMAP sensitivity (`figures/Fig05_umap_grid.png`).** UMAP depends on its settings, so the same input was embedded 90 times: 6 neighbour counts by 5 minimum distances by 3 distance metrics. Each run is scored as the mean of its local and global scores. Scores range from 0.65 to 0.91, and the outlined cell is the setting of the site UMAP. Report the settings with any UMAP, and check that conclusions hold across them.

![UMAP sensitivity grid](figures/Fig05_umap_grid.png)

**Other outputs.** `results/03_pca_variance.csv`, `results/03_pca_loadings.csv`, `results/03_coordinates.csv` (PCA and UMAP coordinates for every sample), `results/03_umap_sensitivity_grid.csv`, `figures/Fig06_pca_scree_loadings.png`.

## Folder contents

```
pfas-pca-vs-umap/
├── README.md               this file
├── LICENSE                 MIT
├── run_workflow.R          runs Steps 1 to 3
├── R/
│   ├── 00_setup.R          packages, paths, analyte families, colours, plot theme
│   ├── 01_impute.R         Step 1
│   ├── 02_normalize.R      Step 2
│   └── 03_dimred.R         Step 3
├── data/                   sample dataset, fixed UMAP, assumed detection limits (see data/README.md)
├── figures/                Fig02 to Fig06 (light and dark), banner, workflow diagram, animation
├── docs/                   video tour (MP4)
└── results/                created on run: tables, key_numbers.json, sessionInfo.txt
```

The full project, including clustering, fate and transport, and the CNN comparison, is at https://github.com/MikeDereviankin/whose-pfas.

## Use your own data

Replace `data/PFAS_AFFF_Site_v5.csv` with a table that has `Sample_ID`, `General_Area`, `X_coord`, `Y_coord` and one column per analyte (non-detects as 0), and `data/assumed_detection_limits.csv` with your laboratory detection limits. Analyte names and families are set in `R/00_setup.R`. The site UMAP in Step 3 is read from `data/presentation_umap_v5.csv`; for new data, compute it with `run_umap()` in `R/03_dimred.R` and report the settings.

## Citation

Dereviankin, M. (2026). pfas-pca-vs-umap: PFAS fingerprinting with imputation, normalization and PCA versus UMAP. https://github.com/MikeDereviankin/pfas-pca-vs-umap

## Licence

MIT. See `LICENSE`.
