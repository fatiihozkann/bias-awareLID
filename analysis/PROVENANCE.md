# Replication Provenance & Software Version Matrix (`biasawareLID` 0.4.2)

All Version 4.5 and Version 4.6 methodological extensions, Stage-1 calibration simulations, controlled four-condition correlated-uniqueness comparisons, genuine $B = B_{\text{het}} = 10{,}000$ Study D reanalyses, adequate-resolution reevaluations, C++ parity validations, and new PISA Bifactor whole-school bootstraps in this archive were executed in a self-contained, path-portable workspace using **`biasawareLID` version 0.4.2** (which adds full symmetric positive-definite `Theta` covariance matrix support under `allow_correlated_theta = TRUE` in `.parametric_pvalues()`, preserves `0.4.0`/`0.4.1` screening/splitting/bootstrap estimators identically across all other settings, and upgrades `testthat` to `126/126` passing assertions). Archived `0.4.0`/`0.4.1` outputs (`v3_*`, `v4_*`, `v43_*`, `TIMSS_*`, `PISA_*`, `IMPACT_*`) and historical `0.3.0`/`0.3.2–0.3.3` baseline/sensitivity CSVs (`analysis/archived/`) are retained verbatim and explicitly distinguished from `0.4.2` outputs (`v45_*`, `v46_*`, `PISA_*_BF_wholeschool_*`).

## Software Versions & Execution Environment (`sessionInfo()`)

| Component | Version / Source | Notes |
|---|---|---|
| R | `R 4.5.3 (2026-03-11)`, `aarch64-apple-darwin20` (`macOS 27.2.1`) | Single portable entry point: `analysis/run_all.R` |
| `biasawareLID` | **0.4.2** (bundled in `biasawareLID/`) | Automatically installed into local library `r_lib/` by `analysis/run_all.R`; `126/126` `testthat` assertions passing; `R CMD check --no-manual` `OK` (0 errors, 0 warnings, 0 notes beyond standard timestamp/HTML checks) |
| Key CRAN dependencies | `lavaan 0.7-2`, `Matrix 1.7-4`, `Rcpp 1.1.1`, `haven`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `ragg`, `officer`, `flextable`, `xml2` | `sim_helpers_v4.R` prepends `r_lib/` to `.libPaths()` |

## Data Provenance Matrix

| Output Directory / Script | Software Engine Used | Origin Status | External Raw Data Needed? |
|---|---|---|---|
| `analysis/simulations/run_v46_validate_cpp_engine.R` -> `v46_cpp_stage1_validation.csv` | `biasawareLID` **0.4.2** + `v45_stage1_engine.cpp` | **New v4.6:** Runnable C++ parity driver across `64` factorial configs (`p={6,10,20,30} x allow_cu={F,T} x null x 4 arms`, `10,960` pairs); $|\Delta\text{stat}| \le 1.998\times 10^{-15}, \Delta p = 0$, $0$ `E0` mismatches | No (synthetic CFA data) |
| `analysis/simulations/run_v46_cu_controlled.R` -> `v46_cu_native041_20reps.csv`, `v46_cu_controlled_summary.csv`, `v46_cu_controlled_reps.csv` | `biasawareLID` **0.4.2** (+ optional `0.4.1` subprocess check) | **New v4.6:** Controlled 4-condition CU reconstruction (`R=500, B=2,000`) & separate 20-seed native `0.4.1` vs.\ `0.4.2` pooled-$|Q_3^*|$ check | No (synthetic CFA data) |
| `analysis/simulations/run_v46_studyD_B10000.R` -> `v46_studyD_B10000_*.csv` | `biasawareLID` **0.4.2** | **New v4.6:** Genuine $B = B_{\text{het}} = 10{,}000$ Study D reanalysis (`130` datasets changed on $\ge 1$ heterogeneity outcome across `228/4,800` rows; `90` changed E2E GS across `165` rows; `v46_studyD_B10000_vs_B2000.csv`) | No (synthetic CFA data) |
| `analysis/empirical/run_v46_pisa_weights.R` -> `PISA_VNM_WFSTUWT_sensitivity.csv` | `biasawareLID` **0.4.2** + `lavaan` + `haven` | **New v4.6:** Portable PISA 2022 Vietnam `W_FSTUWT` weighted-CFA & weighted-Bartlett-OLS reconstruction matching archived CSV ($\le 4.996\times 10^{-16}$) | Yes: PISA 2022 (`CY08MSP_STU_QQQ.SAV`) |
| `analysis/simulations/run_v45_stage1_calibration.R` (+ `v45_stage1_engine.cpp`) -> `v45_cpp_stage1_validation.csv`, `v45_stage1_cal_*.csv` | `biasawareLID` **0.4.2** + C++ engine (`Rcpp`) | **New v4.5 (Phase 1):** 27-cell Stage-1 reference calibration (`shuffled`, `param_norefit`, `param_refit`, $p=8$ bifactor, `400/100` alts); superseded for CU baseline attribution by `v46_cu_*` | No (synthetic CFA data) |
| `analysis/simulations/run_v45_historical_disaggregation.R` -> `v45_historical_null_disagg.csv`, `v45_historical_main_disagg.csv` | Historical `0.3.0` CSVs | **New v4.5 (Phase 2A):** Test-length/cell disaggregation of `null_replications.csv` & `main_replications.csv` | No |
| `analysis/simulations/run_v45_p30_global_null.R` -> `v45_p30_global_null_*.csv` | `biasawareLID` **0.4.2** + `v45_stage1_engine.cpp` | **New v4.5 (Phase 2B):** $p = 30, 250/250, B = 10{,}000, R = 1{,}000$ global null across all 4 arms (`pooled`/`hybrid` $\times$ `Q3`/`wTO`) | No (synthetic CFA data) |
| `analysis/simulations/run_v45_baseline_resolution.R` -> `v45_baseline_null_B5000_*.csv`, `v45_baseline_grid_B10000_*.csv` | `biasawareLID` **0.4.2** + `v45_stage1_engine.cpp` | **New v4.5 (Phase 2C):** Paired $B = 2{,}000$ vs.\ $5{,}000$ on 18-cell null ($R = 1{,}800/p$) & paired $B = 2{,}000$ vs.\ $10{,}000$ across all 108 baseline grid cells ($R = 100$/cell) | No (synthetic CFA data) |
| `analysis/simulations/run_v45_studyD_B10000.R` -> `v45_studyD_B10000_*.csv` | `biasawareLID` **0.4.2** | **New v4.5 (Phase 3):** Study D reanalysis at $B = B_{\text{het}} = 10{,}000 > 3{,}799$ on identical original seeds vs.\ $B = 2{,}000$ | No (synthetic CFA data) |
| `analysis/simulations/run_v3_split_sample.R` -> `v3_split_null_*.csv`, `v3_split_power_*.csv`, `v3_global_null_*.csv` | `biasawareLID` **0.4.0 / 0.4.1** | Archived Study A/B & global-null replications | No (synthetic CFA data) |
| `analysis/simulations/run_v3_targeted_checks.R` -> `v3_matched_fdr_*.csv`, `v3_robustness_*.csv` | `biasawareLID` **0.4.0 / 0.4.1** | Archived Study D ($B=2{,}000$) & Study C skew/noninvariance | No (synthetic CFA data) |
| `analysis/simulations/run_v4_unequal_theta.R` -> `v4_unequal_theta_*.csv` | `biasawareLID` **0.4.1** | Archived Study C genuine $2\times$ unequal residual-variance extension | No (synthetic CFA data) |
| `analysis/simulations/run_v43_ablation_and_benchmarks.R` (+ `direct_ablation_engine.cpp`) -> `v43_*.csv` | `biasawareLID` **0.4.1** + C++ engine (`Rcpp`) | Archived 5-arm ablation (2,000 shared Study A/B datasets), C++ parity validation, exact projection propagation, Study D half-split & Study E paired CIs | No (synthetic CFA data) |
| `analysis/simulations/run_v3_mgcfa_benchmark.R` -> `v3_mgcfa_benchmark_*.csv`, `v3_mgcfa_lrt_vs_wald_check.csv` | `biasawareLID` **0.4.0 / 0.4.1** + `lavaan` | Archived Study E genuine MG-CFA $\theta_{ij}^{(g)}$ Wald & scaled LRT/diff benchmark (28 cells) | No (synthetic CFA data) |
| `analysis/empirical/01_timss_v4.R` -> `TIMSS_*` | `biasawareLID` **0.4.0 / 0.4.1** + `lavaan` + `haven` | TIMSS 2019 screening ($B = 20{,}000$), student/disjoint CV ($B = 5{,}000$), whole-school & person bootstraps ($B = 2{,}000$) | Yes: TIMSS 2019 Grade 8 (`bsgusam7.sav`) |
| `analysis/empirical/02_pisa_v4.R` -> `PISA_*` | `biasawareLID` **0.4.1 / 0.4.2** + `lavaan` + `haven` | PISA 2022 `RELATST` sample cascade, `1F`, `2F_Wording`, `Bifactor_Neg`, common-split CU, school-disjoint split, person & **new `0.4.2` Bifactor whole-school bootstraps** (country-nested `919` schools, $B = 2{,}000$) | Yes: PISA 2022 student questionnaire (`CY08MSP_STU_QQQ.SAV`) |
| `analysis/empirical/03_impact_supplement_v4.R` -> `IMPACT_*` | `biasawareLID` **0.4.1** + `lavaan` | Online Supplement S6 (`X11SK`-removed bootstrap, 218/216 MG-CFA breakdown, quantile tertile sizes) | Optional (restricted): `Impact.csv` |
| `analysis/archived/` (`main_replications.csv`, `null_replications.csv`, `uva25_*`, `ext1*`–`ext4*`, `table2*`–`table4*`, `*_SEM_Invariance.csv`, `PISA_VNM_WFSTUWT_sensitivity.csv`, `TIMSS_score_impact_*.csv`) | Historical **`biasawareLID` 0.3.0** and **`0.3.2`–`0.3.3`** | Archived verbatim from earlier benchmark runs for cross-version auditability | Not required to verify numbers or build figures/docs |

## External Raw Data Configuration (Portable Execution)

Raw third-party assessment files (`bsgusam7.sav`, `CY08MSP_STU_QQQ.SAV`, and restricted `Impact.csv`) are **not** bundled in public distribution archives. `sim_helpers_v4.R` resolves raw-data directories via `resolve_data_dir()` in the following deterministic priority order:

1. Explicit CLI flag `--raw-data-dir=/path/to/raw_data` passed to `analysis/run_all.R` or empirical scripts.
2. Environment variable `BIASAWARE_RAW_DATA_DIR` (recommended on a clean machine).
3. Legacy alias environment variable `BIASAWARE_DATA_DIR`.
4. Workspace fallback `../hepsi` or local `./data` if present.

If `Impact.csv` is unavailable, `analysis/run_all.R` automatically detects its absence or honors `--skip-impact`, running all simulations, TIMSS, PISA, figures (omitting Figure S6 when IMPACT outputs are absent), and verification checks cleanly.

## Portable Master Reproduction Commands

```bash
# 1. Cold-start clean-machine verification (installs bundled 0.4.2 into r_lib/, runs 126 unit tests, runs all automated numerical checks):
Rscript --vanilla analysis/run_all.R --mode=verify

# 2. Full reproduction with raw data (all simulations, empirical analyses, figures, DOCX/PDF docs, verification):
Rscript --vanilla analysis/run_all.R --mode=all --raw-data-dir=/path/to/raw_data
# Or via environment variable:
BIASAWARE_RAW_DATA_DIR=/path/to/raw_data Rscript --vanilla analysis/run_all.R --mode=all

# 3. Public / restricted-data-free reproduction (skips IMPACT if Impact.csv absent):
BIASAWARE_RAW_DATA_DIR=/path/to/public_pisa_timss Rscript --vanilla analysis/run_all.R --mode=all --skip-impact

# 4. Regenerate APA 7 DOCX files, compile LaTeX PDFs, and verify document parity/blinding (Full archive only; excluded from anonymized reviewer archive):
Rscript --vanilla analysis/run_all.R --mode=docs
```

*Archive Note:* The full portable archive (`biasawareLID_0.4.2_Replication_v4.8.zip`) supports all modes (`--mode=verify`, `--mode=docs`, `--mode=figures`, `--mode=simulations`, `--mode=empirical`, `--mode=all`). The anonymized reviewer archive (`MBR_v4.8_Anonymized_Replication.zip`) excludes `build_docs_v4.8.R` and `verify_docs_v48.R` and is scoped for `Rscript --vanilla analysis/run_all.R --mode=verify` (unit tests and automated numerical checks) alongside pre-rendered neutral blinded manuscript and supplement files (`Manuscript_Blinded_v4.8.*`, `Online_Supplement_Blinded_v4.8.*`).

## Version 4.4 and 4.5 Execution & Archival Notes

Historical `0.3.0` (`main_replications.csv`, `null_replications.csv`), `0.4.0`/`0.4.1` (`v3_*`, `v4_*`, `v43_*`), and `0.4.2` (`v45_*`, `PISA_*_BF_wholeschool_*`) CSV files remain separated so no previously archived baseline is overwritten. Version `0.4.2` preserves `v3`/`v4`/`v43` estimators identically while fixing `.parametric_pvalues()` under `allow_correlated_theta = TRUE` to retain the full symmetric positive-definite `Theta` matrix instead of only its diagonal.

The numerical archive retains the original v43 filenames, data, labels and seeds. Version 4.4 retains biasawareLID 0.4.1. The columns het_fdr and het_false_any score localization relative to planted group-specific pairs. The first averages the off-target fraction with zero for an empty flag set. The second records any off-target flag. Neither measures rejection of true projected-correlation nulls under arbitrary alternatives. For Study C, the unequal-theta condition preserves error correlations while changing covariances. In the projection file the 44 off-target pairs in the opposite-sign design all have nonzero projected shifts.

The five simulation entry points and three empirical entry points use analysis_workers() in sim_helpers_v4.R. It returns one worker on Windows or when core detection is unavailable. Otherwise it reserves two logical cores when possible, with one to eight workers.

For a short run, use a disposable extraction, run verify first and then run the following command. The script writes reduced CSVs to its own simulation directory. Never run it in the only copy of the full archive.

    Rscript --vanilla analysis/simulations/run_v43_ablation_and_benchmarks.R --bench

The source archive contains author names and contact information. The blinded review documents are separate. No raw student data are included.
