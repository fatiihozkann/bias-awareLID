# biasawareLID

**Group-Aware Screening of Local Item Dependence in Factor-Model Residual Networks**  
Version 0.4.2

This repository hosts the `biasawareLID` R package and portable replication materials for *Detecting Group-Specific Local Item Dependence in Factor Models: Pooled and Hybrid Residual-Network Screening* (Ozkan, 2026).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25590569.svg)](https://doi.org/10.5281/zenodo.25590569) [![R-CMD-check](https://github.com/fatiihozkann/bias-awareLID/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/fatiihozkann/bias-awareLID/actions/workflows/R-CMD-check.yaml) [![Release](https://img.shields.io/github/v/release/fatiihozkann/bias-awareLID?style=flat-square)](https://github.com/fatiihozkann/bias-awareLID/releases) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg?style=flat-square)](LICENSE.md) [![R-universe](https://fatiihozkann.r-universe.dev/badges/biasawareLID)](https://fatiihozkann.r-universe.dev/biasawareLID)

![Group-aware residual-network LID screening pipeline](figures/Fig1_pipeline.png)

## Installation

```r
# Install pre-compiled binary from R-universe (recommended)
install.packages("biasawareLID", repos = c("https://fatiihozkann.r-universe.dev", "https://cloud.r-project.org"))

# Or install development version from GitHub
remotes::install_github("fatiihozkann/bias-awareLID")

# Or install locally from a cloned copy
install.packages("path/to/bias-awareLID", repos = NULL, type = "source")
```

## Key Capabilities in Version 0.4.2

- **Analytical CFA Residual Centering (`cfa_residualize()`, `model_baseline()`):** Computes pooled MLR/FIML Bartlett-score OLS residuals and centers residual correlations against $C^0 = \operatorname{cov2cor}\{\mathbf{\Theta} - \mathbf{\Lambda}(\mathbf{\Lambda}^\top \mathbf{\Theta}^{-1} \mathbf{\Lambda})^{-1} \mathbf{\Lambda}^\top\}$ (with `allow_correlated_theta = TRUE` support for correlated-uniqueness sensitivity models and baseline-relative parametric simulation under `null = "parametric"`).
- **Matched Topological & Direct Screening (`group_aware_lid()`):** Supports `stat = "wTO"` (clique/testlet dependence) and `stat = "Q3"` ($|Q_3^*|$, isolated pairs) across `screen = "pooled"` and `screen = "hybrid"` (subgroup-max screening for minority-group and opposite-sign dependence).
- **Decoupled Heterogeneity Contrasts:** `het_stat` offers `"wTO_dev"`, `"Q3_dev"`, `"Q3_signed_range"`, and `"Q3_weighted_z"` (inverse-variance weighted Fisher-$z$ contrast on raw subgroup residual correlations).
- **Split-Sample Confirmatory Inference (`inference = "split_sample"`):** Stratified within-group splitting into discovery ($D$) and independent confirmation ($C$) samples eliminates post-selection heterogeneity false-positive inflation under `screen = "hybrid"`. When `inference = "in_sample"` and `screen = "hybrid"`, `het_exploratory = TRUE` flags results as exploratory screening.
- **Bootstrap Stability (`lid_bootstrap()`):** Supports both person-level and cluster-level (`cluster = ...`) stratified resampling with `converged` and `post.check` admissibility tracking.

## Replication & Verification

Raw third-party educational assessment microdata (TIMSS 2019, PISA 2022, and restricted IMPACT data) are excluded from this repository. To install the bundled Version `0.4.2` package into an isolated library (`r_lib/`), run all `126` unit tests, and execute all `339` automated numerical verification checks against the archived simulation and empirical summary outputs:

```bash
Rscript --vanilla analysis/run_all.R --mode=verify
```

See [`analysis/PROVENANCE.md`](analysis/PROVENANCE.md) for the script-to-output provenance matrix, external raw-data flags (`--raw-data-dir=...`, `--skip-impact`), and software environment details.
