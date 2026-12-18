#!/usr/bin/env Rscript
# Portable PISA 2022 Vietnam Survey-Weight (W_FSTUWT) Sensitivity Generator (v4.6)
# Reconstructs analysis/archived/PISA_VNM_WFSTUWT_sensitivity.csv directly from CY08MSP_STU_QQQ.SAV
# using lavaan sampling.weights = "W_FSTUWT", weighted Bartlett OLS residualization, and weighted correlations.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(dirname(script_dir), "simulations", "sim_helpers_v4.R"))

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
})

data_dir <- resolve_data_dir()
emp_dir  <- file.path(REV_ROOT, "analysis", "empirical")
arch_dir <- file.path(REV_ROOT, "analysis", "archived")
sav_path <- file.path(data_dir, "CY08MSP_STU_QQQ.SAV")
if (!file.exists(sav_path)) stop("Missing PISA file: ", sav_path)

items_p <- paste0("ST267Q0", seq_len(8), "JA")
pisa_raw <- haven::read_sav(
  sav_path,
  col_select = dplyr::matches("^(CNT$|CNTSCHID$|ST267Q0|ST004D01T$|ESCS$|W_FSTUWT$)")
)
for (v in items_p) {
  pisa_raw[[v]] <- as.numeric(pisa_raw[[v]])
  pisa_raw[[v]][pisa_raw[[v]] < 0 | pisa_raw[[v]] > 90] <- NA
}
pisa_raw$Gender <- as.numeric(pisa_raw$ST004D01T); pisa_raw$Gender[pisa_raw$Gender < 0] <- NA
pisa_raw$ESCS <- as.numeric(pisa_raw$ESCS); pisa_raw$ESCS[pisa_raw$ESCS < -90] <- NA
pisa_raw$W_FSTUWT <- as.numeric(pisa_raw$W_FSTUWT)
pisa_raw$CNTSCHID <- as.character(pisa_raw$CNTSCHID)

vnm <- pisa_raw |>
  dplyr::filter(
    stats::complete.cases(pisa_raw[, c(items_p, "Gender", "ESCS", "W_FSTUWT", "CNTSCHID")]),
    CNT == "VNM"
  )
Xv <- as.matrix(vnm[, items_p])
storage.mode(Xv) <- "double"

m1_p <- paste0("F1 =~ ", paste(items_p, collapse = " + "))
mb_p <- "Gen =~ ST267Q01JA + ST267Q02JA + ST267Q03JA + ST267Q04JA + ST267Q05JA + ST267Q06JA + ST267Q07JA + ST267Q08JA
Neg =~ w*ST267Q04JA + w*ST267Q08JA
Gen ~~ 0*Neg"

ut <- upper.tri(diag(length(items_p)))
ij <- which(ut, arr.ind = TRUE)
pair_lbls <- paste(items_p[ij[, 1]], items_p[ij[, 2]], sep = "--")

out_list <- list()
for (m_nm in c("1F", "Bifactor_Neg")) {
  mod <- if (m_nm == "1F") m1_p else mb_p
  rz_un <- cfa_residualize(Xv, mod)
  cw_un <- biasawareLID:::.centered_W(rz_un$residuals, model_baseline(rz_un$fit, items_p))

  d_wt <- as.data.frame(Xv)
  d_wt$wt <- vnm$W_FSTUWT
  fit_wt <- lavaan::cfa(mod, data = d_wt, std.lv = TRUE, estimator = "MLR", sampling.weights = "wt")
  bl_wt <- model_baseline(fit_wt, items_p)
  wt_norm <- d_wt$wt / sum(d_wt$wt)
  fs_wt <- lavaan::lavPredict(fit_wt, method = "Bartlett")
  res_wt <- sapply(items_p, function(it) stats::resid(stats::lm(d_wt[[it]] ~ fs_wt, weights = wt_norm)))
  Q_wt <- stats::cov.wt(res_wt, wt = wt_norm, cor = TRUE)$cor - bl_wt
  diag(Q_wt) <- 0
  A_wt <- abs(Q_wt)
  W_wt <- (A_wt %*% A_wt + A_wt) / (outer(rowSums(A_wt), rowSums(A_wt), pmin) + 1 - A_wt)
  diag(W_wt) <- 0

  out_list[[length(out_list) + 1L]] <- data.frame(
    model = m_nm,
    pair = pair_lbls,
    wTO_unweighted = cw_un$W[ut],
    wTO_W_FSTUWT   = W_wt[ut],
    Q3_unweighted  = cw_un$Q[ut],
    Q3_W_FSTUWT    = Q_wt[ut],
    stringsAsFactors = FALSE
  )
}

res_df <- do.call(rbind, out_list)
write.csv(res_df, file.path(emp_dir, "PISA_VNM_WFSTUWT_sensitivity.csv"), row.names = FALSE)

# Verify exact parity against archived PISA_VNM_WFSTUWT_sensitivity.csv
arch_path <- file.path(arch_dir, "PISA_VNM_WFSTUWT_sensitivity.csv")
if (file.exists(arch_path)) {
  arch_df <- read.csv(arch_path)
  merged <- merge(res_df, arch_df, by = c("model", "pair"), sort = FALSE)
  max_diff <- max(abs(as.matrix(merged[, c("wTO_unweighted.x", "wTO_W_FSTUWT.x", "Q3_unweighted.x", "Q3_W_FSTUWT.x")]) -
                        as.matrix(merged[, c("wTO_unweighted.y", "wTO_W_FSTUWT.y", "Q3_unweighted.y", "Q3_W_FSTUWT.y")])))
  cat(sprintf("PISA W_FSTUWT max abs diff vs archived CSV: %.3e\n", max_diff))
  stopifnot(max_diff < 1e-12)
}

for (m_nm in c("1F", "Bifactor_Neg")) {
  sub <- res_df[res_df$model == m_nm, ]
  cat(sprintf("Model %-12s | cor(wTO)=%.6f | cor(Q3_signed)=%.6f\n",
              m_nm, stats::cor(sub$wTO_unweighted, sub$wTO_W_FSTUWT),
              stats::cor(sub$Q3_unweighted, sub$Q3_W_FSTUWT)))
}
