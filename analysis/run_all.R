#!/usr/bin/env Rscript
# Master Portable Reproduction Script for Group-Aware LID Screening (biasawareLID 0.4.2)
# Usage:
#   Rscript --vanilla analysis/run_all.R --mode=verify       # Install local 0.4.2, run testthat, verify numbers (default)
#   Rscript --vanilla analysis/run_all.R --mode=simulations  # Run v3/v4/v4.3/v4.5/v4.6 simulation scripts
#   Rscript --vanilla analysis/run_all.R --mode=empirical    # Run TIMSS, PISA, (and IMPACT unless --skip-impact)
#   Rscript --vanilla analysis/run_all.R --mode=figures      # Regenerate Figures 1-5 and S1-S8 from CSV outputs
#   Rscript --vanilla analysis/run_all.R --mode=docs         # Build APA 7 DOCX & LaTeX PDFs (v4.8) & verify docs
#   Rscript --vanilla analysis/run_all.R --mode=all          # Execute all stages in order
# Flags:
#   --raw-data-dir=/path/to/raw   Explicit raw-data directory (overrides BIASAWARE_RAW_DATA_DIR / BIASAWARE_DATA_DIR)
#   --skip-impact                 Skip restricted IMPACT dataset scripts and Figure S6

cli_args <- commandArgs(trailingOnly = TRUE)
f_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", f_args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()

resolve_root <- function(start_dir) {
  env_root <- Sys.getenv("BIASAWARE_ROOT", unset = "")
  if (nzchar(env_root) && dir.exists(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = FALSE))
  }
  cur <- normalizePath(start_dir, winslash = "/", mustWork = FALSE)
  for (k in seq_len(6L)) {
    if ((dir.exists(file.path(cur, "biasawareLID")) || file.exists(file.path(cur, "DESCRIPTION"))) && dir.exists(file.path(cur, "analysis"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  stop("Cannot locate project root containing 'biasawareLID/' and 'analysis/'; set BIASAWARE_ROOT.")
}

REV_ROOT <- resolve_root(script_dir)
PKG_DIR  <- if (dir.exists(file.path(REV_ROOT, "biasawareLID"))) file.path(REV_ROOT, "biasawareLID") else REV_ROOT
RLIB_DIR <- file.path(REV_ROOT, "r_lib")

mode_arg <- grep("^--mode=", cli_args, value = TRUE)
mode <- if (length(mode_arg)) sub("^--mode=", "", mode_arg[1]) else "verify"
valid_modes <- c("verify", "simulations", "empirical", "figures", "docs", "all")
if (!(mode %in% valid_modes)) {
  stop(sprintf("Invalid --mode=%s; choose one of: %s", mode, paste(valid_modes, collapse = ", ")))
}

raw_flag <- grep("^--raw-data-dir=", cli_args, value = TRUE)
if (length(raw_flag) > 0L) {
  Sys.setenv(BIASAWARE_RAW_DATA_DIR = normalizePath(sub("^--raw-data-dir=", "", raw_flag[1]),
                                                   winslash = "/", mustWork = FALSE))
}
skip_impact <- any(cli_args == "--skip-impact")

run_step <- function(cmd, wd = REV_ROOT) {
  old <- getwd(); setwd(wd); on.exit(setwd(old), add = TRUE)
  cat(">>", cmd, "\n")
  st <- system(cmd)
  if (st != 0L) stop(sprintf("Command failed with exit status %d: %s", st, cmd))
}

ensure_local_pkg <- function() {
  dir.create(RLIB_DIR, showWarnings = FALSE, recursive = TRUE)
  run_step(sprintf('R CMD INSTALL -l "%s" "%s"', RLIB_DIR, PKG_DIR))
  .libPaths(c(RLIB_DIR, .libPaths()))
  cur_rlibs <- Sys.getenv("R_LIBS", unset = "")
  Sys.setenv(R_LIBS = paste(c(RLIB_DIR, if (nzchar(cur_rlibs)) cur_rlibs), collapse = .Platform$path.sep))
}

if (mode %in% c("verify", "all")) {
  cat("\n=== [1] INSTALL & TEST biasawareLID 0.4.2 ===\n")
  ensure_local_pkg()
  res_tt <- as.data.frame(testthat::test_local(PKG_DIR))
  print(res_tt)
  if (any(res_tt$failed > 0) || any(res_tt$error > 0)) {
    stop("Unit tests failed in biasawareLID.")
  }
  ver_script <- file.path(REV_ROOT, "analysis", "verify_manuscript_numbers.R")
  if (file.exists(ver_script)) {
    run_step(sprintf('Rscript "%s"', ver_script))
  }
} else if (!dir.exists(file.path(RLIB_DIR, "biasawareLID"))) {
  ensure_local_pkg()
} else {
  .libPaths(c(RLIB_DIR, .libPaths()))
  cur_rlibs <- Sys.getenv("R_LIBS", unset = "")
  Sys.setenv(R_LIBS = paste(c(RLIB_DIR, if (nzchar(cur_rlibs)) cur_rlibs), collapse = .Platform$path.sep))
}

if (mode %in% c("simulations", "all")) {
  cat("\n=== [2] RUNNING SIMULATIONS ===\n")
  for (sc in c("run_v3_split_sample.R", "run_v3_targeted_checks.R",
               "run_v3_mgcfa_benchmark.R", "run_v4_unequal_theta.R",
               "run_v43_ablation_and_benchmarks.R",
               "run_v45_historical_disaggregation.R",
               "run_v45_p30_global_null.R",
               "run_v45_studyD_B10000.R",
               "run_v45_stage1_calibration.R",
               "run_v45_baseline_resolution.R",
               "run_v46_validate_cpp_engine.R",
               "run_v46_cu_controlled.R",
               "run_v46_studyD_B10000.R")) {
    sc_path <- file.path(REV_ROOT, "analysis", "simulations", sc)
    if (file.exists(sc_path)) run_step(sprintf('Rscript "%s"', sc_path))
  }
}

if (mode %in% c("empirical", "all")) {
  cat("\n=== [3] RUNNING EMPIRICAL ANALYSES ===\n")
  raw_arg_str <- if (length(raw_flag) > 0L) paste0(" ", raw_flag[1]) else ""
  for (sc in c("01_timss_v4.R", "02_pisa_v4.R", "run_v46_pisa_weights.R")) {
    run_step(sprintf('Rscript "%s"%s', file.path(REV_ROOT, "analysis", "empirical", sc), raw_arg_str))
  }
  if (!skip_impact) {
    imp_sc <- file.path(REV_ROOT, "analysis", "empirical", "03_impact_supplement_v4.R")
    raw_dir_chk <- Sys.getenv("BIASAWARE_RAW_DATA_DIR", Sys.getenv("BIASAWARE_DATA_DIR", file.path(dirname(REV_ROOT), "hepsi")))
    if (file.exists(imp_sc) && (file.exists(file.path(raw_dir_chk, "Impact.csv")) || file.exists(file.path(REV_ROOT, "data", "Impact.csv")))) {
      run_step(sprintf('Rscript "%s"%s', imp_sc, raw_arg_str))
    } else {
      cat("Note: Impact.csv not found; skipping restricted 03_impact_supplement_v4.R cleanly.\n")
      skip_impact <- TRUE
    }
  } else {
    cat("Note: --skip-impact set; skipping 03_impact_supplement_v4.R.\n")
  }
}

if (mode %in% c("figures", "all")) {
  cat("\n=== [4] GENERATING PUBLICATION FIGURES ===\n")
  fig_flags <- if (skip_impact || !file.exists(file.path(REV_ROOT, "analysis", "empirical", "IMPACT_noX11SK_boot_edge_stability.csv"))) {
    " --skip-impact"
  } else ""
  run_step(sprintf('Rscript "%s"%s', file.path(REV_ROOT, "analysis", "make_figures_v4.8.R"), fig_flags))
}

if (mode %in% c("docs", "all")) {
  cat("\n=== [5] BUILDING DOCX & PDF DOCUMENTS ===\n")
  run_step(sprintf('Rscript "%s" --pdf', file.path(REV_ROOT, "build_docs_v4.8.R")))
  doc_ver <- file.path(REV_ROOT, "analysis", "verify_docs_v48.R")
  if (file.exists(doc_ver)) {
    run_step(sprintf('Rscript "%s"', doc_ver))
  }
}

if (mode == "all") {
  cat("\n=== [6] FINAL AUTOMATED NUMBER VERIFICATION ===\n")
  run_step(sprintf('Rscript "%s"', file.path(REV_ROOT, "analysis", "verify_manuscript_numbers.R")))
}

cat("\nCompleted run_all.R (--mode=", mode, ") successfully.\n", sep = "")
