#!/usr/bin/env Rscript
# Phase 2B: New p = 30 Global-Null Calibration (N = 500, 250/250, B = 10,000, R = 1,000)
# Evaluates all 4 arms (pooled_Q3, hybrid_Q3, pooled_wTO, hybrid_wTO) on shared datasets & permutation draws.
# Uses exact run_v3_split_sample.R Study C generator & seeds (530000L + r, 540000L + r).
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp(file.path(script_dir, "v45_stage1_engine.cpp"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()
R <- if (is_bench) 10L else 1000L
B <- if (is_bench) 500L else 10000L

sim_null_p30 <- function(n1 = 250L, n2 = 250L, p = 30L, lam_val = 0.70, seed = 1L) {
  set.seed(seed)
  lam <- rep(lam_val, p)
  th <- 1 - lam^2
  items <- paste0("X", seq_len(p))
  gen_one <- function(n) {
    Ehalf <- diag(sqrt(th), p, p)
    eta <- stats::rnorm(n)
    E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    outer(eta, lam) + E
  }
  X <- rbind(gen_one(n1), gen_one(n2))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(data = X, group = grp, items = items)
}

cat(sprintf("=== Phase 2B: p=30 Global Null (R=%d, B=%d, workers=%d) ===\n", R, B, n_cores))
t0 <- Sys.time()

rep_rows <- parallel::mclapply(seq_len(R), function(r) {
  dat <- sim_null_p30(250L, 250L, 30L, 0.70, seed = 530000L + r)
  rz <- suppressWarnings(cfa_residualize(dat$data))
  conv <- isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "converged"), error = function(e) FALSE))
  adm  <- conv && isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "post.check"), error = function(e) FALSE))
  Xres <- rz$residuals
  bl <- model_baseline(rz$fit, dat$items)
  obs <- cpp_centered_W_parity(Xres, bl)
  gidx <- split(seq_len(nrow(Xres)), dat$group)
  cwg <- lapply(gidx, function(ix) cpp_centered_W_parity(Xres[ix, , drop = FALSE], bl))

  T_obs <- list(
    pooled_Q3  = obs$A,
    hybrid_Q3  = Reduce(pmax, c(list(obs$A), lapply(cwg, `[[`, "A"))),
    pooled_wTO = obs$W,
    hybrid_wTO = Reduce(pmax, c(list(obs$W), lapply(cwg, `[[`, "W")))
  )

  mc <- cpp_stage1_perm_batch(
    Xres, gidx,
    T_obs$pooled_wTO, T_obs$pooled_Q3,
    T_obs$hybrid_wTO, T_obs$hybrid_Q3,
    B, 0L, 540000L + r
  )

  ut <- upper.tri(obs$W)
  out_r <- vector("list", 4L)
  arms <- c("pooled_Q3", "hybrid_Q3", "pooled_wTO", "hybrid_wTO")
  for (k in seq_along(arms)) {
    nm <- arms[k]
    pv <- mc[[paste0("pv_", nm)]]
    S <- biasawareLID:::.bh_select(pv, ut, 0.05)
    E0 <- S & !is.na(T_obs[[nm]]) & (T_obs[[nm]] > 0.10)
    pts <- strsplit(nm, "_")[[1]]
    out_r[[k]] <- data.frame(
      rep = r, cell = "p30_250_250_B10000", p = 30L, B = B,
      arm = nm, screen = pts[1], stat = pts[2],
      n_bh = sum(S[ut]), n_E0 = sum(E0[ut]),
      any_bh = (sum(S[ut]) > 0L), any_sel = (sum(E0[ut]) > 0L),
      max_stat = max(T_obs[[nm]][ut]),
      cfa_conv = as.integer(conv), cfa_adm = as.integer(adm),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out_r)
}, mc.cores = n_cores)

df <- do.call(rbind, rep_rows)
el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("Phase 2B finished in %.1f s.\n", el))

if (!is_bench) {
  write.csv(df, file.path(SIM_OUT_DIR, "v45_p30_global_null_reps.csv"), row.names = FALSE)
  summ <- summarize_with_ci(df, c("cell", "p", "B", "arm", "screen", "stat"))
  write.csv(summ, file.path(SIM_OUT_DIR, "v45_p30_global_null_summary.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(SIM_OUT_DIR, "v45_p30_global_null_session.txt"))
  print(summ[, c("arm", "n_reps", "any_bh_mean", "any_sel_mean", "any_sel_ci_low", "any_sel_ci_high", "any_sel_se", "cfa_conv_mean", "cfa_adm_mean")])
} else {
  print(aggregate(cbind(any_bh, any_sel) ~ arm, df, mean))
}
