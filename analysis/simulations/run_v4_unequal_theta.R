# Targeted v4 Extension of Study C: Genuine 2x Unequal Residual Variances (Equal planted correlations, unequal covariances)
# n1 = 200, n2 = 600, p = 10, equal loadings lambda = .70, equal latent variance psi1 = psi2 = 1.0,
# Group 1 residual variance theta_jj = .51 vs Group 2 residual variance theta_jj = 1.02 (2x unequal theta),
# 2 consistent pairs (X1--X2, X3--X4) at true residual correlation rho = .30 in both groups (covariances .153 and .306).
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()

sim_unequal_theta_2x <- function(n1 = 200L, n2 = 600L, p = 10L, rho = 0.30, seed = 1L) {
  set.seed(seed)
  items <- paste0("X", seq_len(p))
  lam <- rep(0.70, p)
  th1 <- rep(1 - 0.70^2, p)       # 0.51 in Group 1
  th2 <- 2.0 * th1                 # 1.02 in Group 2 (2x unequal residual variances)
  pairs <- list(c(1L, 2L), c(3L, 4L))

  gen_grp <- function(n, th_vec) {
    Psi <- diag(th_vec)
    for (pr in pairs) {
      i <- pr[1]; j <- pr[2]
      Psi[i, j] <- Psi[j, i] <- rho * sqrt(th_vec[i] * th_vec[j])
    }
    ev <- eigen(Psi, symmetric = TRUE)
    stopifnot(min(ev$values) > 1e-8)
    Ehalf <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors)
    eta <- stats::rnorm(n)
    E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    outer(eta, lam) + E
  }
  X <- rbind(gen_grp(n1, th1), gen_grp(n2, th2))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(data = X, group = grp, cs_pairs = c("X1--X2", "X3--X4"), gs_pairs = character(0))
}

run_unequal_theta <- function(R = 300L, B = 2000L) {
  t0 <- Sys.time()
  rep_rows <- parallel::mclapply(seq_len(R), function(r) {
    dat <- sim_unequal_theta_2x(seed = 830000L + r)
    s_seed <- 840000L + r
    rp <- suppressWarnings(group_aware_lid(
      dat$data, dat$group, B = B, seed = s_seed,
      heterogeneity_test = TRUE, screen = "pooled", stat = "Q3",
      het_stat = "Q3_weighted_z", penalty = "none", inference = "in_sample"
    ))
    hi <- suppressWarnings(group_aware_lid(
      dat$data, dat$group, B = B, seed = s_seed,
      heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
      het_stat = "Q3_weighted_z", penalty = "none", inference = "in_sample"
    ))
    hs <- suppressWarnings(group_aware_lid(
      dat$data, dat$group, B = B, seed = s_seed,
      heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
      het_stat = "Q3_weighted_z", penalty = "none", inference = "split_sample"
    ))
    mk <- function(res, scr, inf, arm) {
      sc <- score_lid_v3(res, dat$cs_pairs, dat$gs_pairs)
      sc$rep <- r; sc$scenario <- "unequal_theta_2x_null"
      sc$screen <- scr; sc$inference <- inf; sc$arm <- arm
      sc
    }
    rbind(
      mk(rp, "pooled", "in_sample",    "pooled_insample_Q3_wz"),
      mk(hi, "hybrid", "in_sample",    "hybrid_insample_Q3_wz"),
      mk(hs, "hybrid", "split_sample", "hybrid_split_Q3_wz")
    )
  }, mc.cores = n_cores)
  df <- do.call(rbind, rep_rows)
  cat(sprintf("2x unequal theta, equal planted correlations (R=%d) finished in %.1f s\n",
              R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  df
}

if (is_bench) {
  run_unequal_theta(R = 10L, B = 500L)
} else {
  df <- run_unequal_theta(R = 300L, B = 2000L)
  summ <- summarize_with_ci(df, c("scenario", "screen", "inference", "arm"))
  write.csv(df,   file.path(SIM_OUT_DIR, "v4_unequal_theta_reps.csv"),    row.names = FALSE)
  write.csv(summ, file.path(SIM_OUT_DIR, "v4_unequal_theta_summary.csv"), row.names = FALSE)
  print(summ[, c("arm", "het_false_any_mean", "het_false_any_ci_low", "het_false_any_ci_high",
                 "het_fdr_mean", "het_false_cs_rate_mean")], row.names = FALSE)
}
