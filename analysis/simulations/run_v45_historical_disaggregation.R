#!/usr/bin/env Rscript
# Phase 2A: Independent Disaggregation of Historical Archives (null_replications.csv & main_replications.csv)
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

nr <- read.csv(file.path(ARCHIVED_DIR, "null_replications.csv"))
nr$any_final_perm  <- nr$final_perm > 0
nr$any_final_param <- nr$final_param > 0
nr$any_bh_perm     <- nr$bh_perm > 0
nr$any_bh_param    <- nr$bh_param > 0

null_by_p <- summarize_with_ci(nr, "p", c("any_final_perm", "any_final_param", "any_bh_perm", "any_bh_param"))
null_by_p$cell_level <- "by_p"
null_by_p$N <- NA_integer_; null_by_p$loadings <- "ALL"

null_by_cell <- summarize_with_ci(nr, c("p", "N", "loadings"), c("any_final_perm", "any_final_param", "any_bh_perm", "any_bh_param"))
null_by_cell$cell_level <- "by_p_N_loadings"

common_cols <- intersect(names(null_by_p), names(null_by_cell))
null_out <- rbind(null_by_p[, common_cols], null_by_cell[, common_cols])
write.csv(null_out, file.path(SIM_OUT_DIR, "v45_historical_null_disagg.csv"), row.names = FALSE)

mr <- read.csv(file.path(ARCHIVED_DIR, "main_replications.csv"))
mr$any_bh <- mr$n_bh > 0
mr$any_E0 <- mr$n_E0 > 0
mr$any_final <- mr$n_final > 0

m_metrics <- c("recall", "fdr_uncond", "recall_gs", "recall_cs", "het_power_gs",
               "n_bh", "n_E0", "n_final", "q3_20_recall", "q3_20_fdr", "uva20_recall", "uva20_fdr")

d_pr <- summarize_with_ci(mr, c("p", "rho"), m_metrics)
d_pr$agg_level <- "p_x_rho"; d_pr$loadings <- "ALL"; d_pr$k <- NA_integer_

d_prl <- summarize_with_ci(mr, c("p", "rho", "loadings"), m_metrics)
d_prl$agg_level <- "p_x_rho_x_loadings"; d_prl$k <- NA_integer_

d_prk <- summarize_with_ci(mr, c("p", "rho", "k"), m_metrics)
d_prk$agg_level <- "p_x_rho_x_k"; d_prk$loadings <- "ALL"

mc_cols <- Reduce(intersect, list(names(d_pr), names(d_prl), names(d_prk)))
main_out <- rbind(d_pr[, mc_cols], d_prl[, mc_cols], d_prk[, mc_cols])
write.csv(main_out, file.path(SIM_OUT_DIR, "v45_historical_main_disagg.csv"), row.names = FALSE)

cat("=== Historical null_replications.csv by p ===\n")
print(null_by_p[, c("p", "n_reps", "any_final_perm_mean", "any_final_param_mean", "any_bh_perm_mean", "any_bh_param_mean")])
cat("\n=== Historical main_replications.csv by p x rho ===\n")
print(d_pr[, c("p", "rho", "n_reps", "recall_mean", "fdr_uncond_mean", "q3_20_recall_mean", "uva20_recall_mean")])
