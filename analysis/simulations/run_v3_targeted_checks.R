# Targeted v3 Checks:
# Part A: Matched-FDR Q3 vs wTO & Decoupled het_stat (Q3_weighted_z) on Clustered Cliques
# Part B: Nonnormality + Unequal Subgroup Factor Variances & Combined Loading+Intercept Noninvariance
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()

# ==============================================================================
# Part A: Two disjoint 4-item cliques (X1-4 consistent, X5-8 group-specific in G1)
# ==============================================================================
clique_pairs <- function(idx) {
  cm <- combn(idx, 2)
  canon(paste0("X", cm[1, ]), paste0("X", cm[2, ]))
}

sim_cliques_2grp <- function(rho, N = 500L, p = 20L, seed = 1L) {
  set.seed(seed)
  n1 <- N %/% 2L; n2 <- N - n1
  lam <- rep(0.70, p)
  th <- 1 - lam^2
  items <- paste0("X", seq_len(p))
  gen_one <- function(n, blocks) {
    Psi <- diag(th)
    for (blk in blocks) {
      for (a in seq_along(blk)) for (b in seq_along(blk)) {
        if (a < b) {
          i <- blk[a]; j <- blk[b]
          Psi[i, j] <- Psi[j, i] <- rho * sqrt(th[i] * th[j])
        }
      }
    }
    ev <- eigen(Psi, symmetric = TRUE)
    stopifnot(min(ev$values) > 1e-6)
    Ehalf <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors)
    eta <- stats::rnorm(n)
    E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    outer(eta, lam) + E
  }
  X <- rbind(gen_one(n1, list(1:4, 5:8)), gen_one(n2, list(1:4)))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(data = X, group = grp, cs_pairs = clique_pairs(1:4), gs_pairs = clique_pairs(5:8))
}

run_part_a <- function(R = 200L, B = 2000L) {
  taus <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
  rhos <- c(0.30, 0.40)
  stats_vec <- c("Q3", "wTO")
  t0 <- Sys.time()
  all_list <- list()
  for (rho in rhos) {
    rep_rows <- parallel::mclapply(seq_len(R), function(r) {
      dat <- sim_cliques_2grp(rho = rho, N = 500L, p = 20L, seed = 610000L + round(rho * 100) * 1000L + r)
      out_r <- list()
      for (st in stats_vec) {
        # Run at tau = 0.05 with decoupled het_stat = "Q3_weighted_z"
        res_base <- suppressWarnings(group_aware_lid(
          dat$data, dat$group, B = B, tau = 0.05, seed = 620000L + r,
          heterogeneity_test = TRUE, screen = "pooled", stat = st,
          het_stat = "Q3_weighted_z", penalty = "none", inference = "in_sample"
        ))
        ed <- res_base$edges
        ekey <- canon(ed$item_i, ed$item_j)
        true_p <- c(dat$cs_pairs, dat$gs_pairs)
        het_df <- res_base$heterogeneity
        h_map <- if (!is.null(het_df) && nrow(het_df) > 0L) {
          stats::setNames(het_df$p_het, canon(het_df$item_i, het_df$item_j))
        } else numeric(0)

        for (tv in taus) {
          sel <- ed$BH & !is.na(ed$screen_stat) & (ed$screen_stat > tv)
          tp <- sum(sel & (ekey %in% true_p))
          fp <- sum(sel & !(ekey %in% true_p))
          n_sel <- tp + fp
          tp_cs <- sum(sel & (ekey %in% dat$cs_pairs))
          tp_gs <- sum(sel & (ekey %in% dat$gs_pairs))

          # Recompute exact BH across E0(tv) for heterogeneity (subset of E0(0.05))
          het_gs <- 0L; het_fp <- 0L
          if (any(sel) && length(h_map) > 0L) {
            e0_keys <- ekey[sel]
            ph <- as.numeric(h_map[e0_keys])
            m_h <- length(ph)
            ps <- sort(ph)
            k_h <- which(ps <= seq_len(m_h) * 0.05 / m_h)
            cut_h <- if (length(k_h)) ps[max(k_h)] else 0
            flagged <- ph <= cut_h
            het_gs <- sum(flagged & (e0_keys %in% dat$gs_pairs))
            het_fp <- sum(flagged & !(e0_keys %in% dat$gs_pairs))
          }
          het_tot <- het_gs + het_fp
          out_r[[length(out_r) + 1L]] <- data.frame(
            rep = r, rho = rho, stat = st, het_stat = "Q3_weighted_z", tau = tv,
            n_sel = n_sel,
            recall = tp / length(true_p),
            recall_cs = tp_cs / length(dat$cs_pairs),
            recall_gs = tp_gs / length(dat$gs_pairs),
            precision = if (n_sel > 0L) tp / n_sel else NA_real_,
            fdr = if (n_sel > 0L) fp / n_sel else 0,
            het_overall_gs = het_gs / length(dat$gs_pairs),
            het_fdr = if (het_tot > 0L) het_fp / het_tot else 0,
            het_false_any = het_fp > 0L,
            stringsAsFactors = FALSE
          )
        }
      }
      do.call(rbind, out_r)
    }, mc.cores = n_cores)
    all_list[[length(all_list) + 1L]] <- do.call(rbind, rep_rows)
  }
  df <- do.call(rbind, all_list)
  cat(sprintf("Part A (R=%d) finished in %.1f s\n", R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  df
}

# ==============================================================================
# Part B: Nonnormality + unequal factor variance & Combined Metric+Scalar Noninv
# ==============================================================================
r_std_chi2 <- function(n, df = 3) (stats::rchisq(n, df = df) - df) / sqrt(2 * df)

sim_robust <- function(scenario, N = 800L, p = 10L, seed = 1L) {
  set.seed(seed)
  items <- paste0("X", seq_len(p))
  if (scenario == "skew_psi_unequal_ng") {
    n1 <- 200L; n2 <- 600L
    lam1 <- lam2 <- rep(0.70, p)
    nu1 <- nu2 <- rep(0, p)
    psi1 <- 1.0; psi2 <- 1.8
    g1_pairs <- list(list(i = 1L, j = 2L, rho = 0.30), list(i = 3L, j = 4L, rho = 0.30))
    g2_pairs <- g1_pairs
    cs_pairs <- c("X1--X2", "X3--X4"); gs_pairs <- character(0)
    skewed <- TRUE
  } else if (scenario == "comb_noninv_null_het") {
    n1 <- 400L; n2 <- 400L
    lam1 <- rep(0.70, p)
    lam2 <- lam1; lam2[1:2] <- 0.85; lam2[3:4] <- 0.55
    nu1 <- rep(0, p)
    nu2 <- rep(0, p); nu2[1:2] <- 0.40; nu2[3:4] <- -0.40
    psi1 <- 1.0; psi2 <- 1.0
    g1_pairs <- list(list(i = 1L, j = 2L, rho = 0.30), list(i = 3L, j = 4L, rho = 0.30))
    g2_pairs <- g1_pairs
    cs_pairs <- c("X1--X2", "X3--X4"); gs_pairs <- character(0)
    skewed <- FALSE
  } else if (scenario == "comb_noninv_with_gs") {
    n1 <- 400L; n2 <- 400L
    lam1 <- rep(0.70, p)
    lam2 <- lam1; lam2[1:2] <- 0.85; lam2[3:4] <- 0.55
    nu1 <- rep(0, p)
    nu2 <- rep(0, p); nu2[1:2] <- 0.40; nu2[3:4] <- -0.40
    psi1 <- 1.0; psi2 <- 1.0
    g1_pairs <- list(list(i = 1L, j = 2L, rho = 0.30), list(i = 5L, j = 6L, rho = 0.40))
    g2_pairs <- list(list(i = 1L, j = 2L, rho = 0.30))
    cs_pairs <- c("X1--X2"); gs_pairs <- c("X5--X6")
    skewed <- FALSE
  } else stop("Unknown scenario")

  gen_grp <- function(n, lam, nu, psi_sd, pairs, is_skew) {
    th <- 1 - lam^2
    Psi <- diag(th)
    for (sp in pairs) Psi[sp$i, sp$j] <- Psi[sp$j, sp$i] <- sp$rho * sqrt(th[sp$i] * th[sp$j])
    ev <- eigen(Psi, symmetric = TRUE)
    Ehalf <- ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8))) %*% t(ev$vectors)
    if (is_skew) {
      eta <- r_std_chi2(n) * psi_sd
      E <- matrix(r_std_chi2(n * p), n, p) %*% Ehalf
    } else {
      eta <- stats::rnorm(n) * psi_sd
      E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    }
    sweep(outer(eta, lam) + E, 2, nu, `+`)
  }
  X <- rbind(gen_grp(n1, lam1, nu1, sqrt(psi1), g1_pairs, skewed),
             gen_grp(n2, lam2, nu2, sqrt(psi2), g2_pairs, skewed))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(data = X, group = grp, cs_pairs = cs_pairs, gs_pairs = gs_pairs)
}

run_part_b <- function(R = 300L, B = 2000L) {
  scenarios <- c("skew_psi_unequal_ng", "comb_noninv_null_het", "comb_noninv_with_gs")
  arms <- list(
    list(arm = "pooled_insample_Q3_wz", screen = "pooled", stat = "Q3", het_stat = "Q3_weighted_z", inference = "in_sample"),
    list(arm = "hybrid_insample_Q3_wz", screen = "hybrid", stat = "Q3", het_stat = "Q3_weighted_z", inference = "in_sample"),
    list(arm = "hybrid_split_Q3_wz",    screen = "hybrid", stat = "Q3", het_stat = "Q3_weighted_z", inference = "split_sample")
  )
  t0 <- Sys.time()
  all_list <- list()
  for (sc_name in scenarios) {
    rep_rows <- parallel::mclapply(seq_len(R), function(r) {
      s_base <- switch(sc_name,
        skew_psi_unequal_ng  = 710000L,
        comb_noninv_null_het = 720000L,
        comb_noninv_with_gs  = 730000L
      )
      dat <- sim_robust(sc_name, seed = s_base + r)
      out <- vector("list", length(arms))
      for (k in seq_along(arms)) {
        a <- arms[[k]]
        res <- suppressWarnings(group_aware_lid(
          dat$data, dat$group, B = B, seed = s_base + 50000L + r,
          heterogeneity_test = TRUE, screen = a$screen, stat = a$stat,
          het_stat = a$het_stat, penalty = "none", inference = a$inference
        ))
        sc <- score_lid_v3(res, cs_pairs = dat$cs_pairs, gs_pairs = dat$gs_pairs, use_col = "E0")
        sc$rep <- r; sc$scenario <- sc_name; sc$arm <- a$arm
        sc$screen <- a$screen; sc$inference <- a$inference
        out[[k]] <- sc
      }
      do.call(rbind, out)
    }, mc.cores = n_cores)
    all_list[[length(all_list) + 1L]] <- do.call(rbind, rep_rows)
  }
  df <- do.call(rbind, all_list)
  cat(sprintf("Part B (3 scenarios x R=%d) finished in %.1f s\n", R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  df
}

if (is_bench) {
  cat("=== BENCHMARK MODE (R=5) ===\n")
  da <- run_part_a(R = 5L)
  db <- run_part_b(R = 5L)
  print(aggregate(cbind(recall, fdr, het_overall_gs) ~ rho + stat + tau, da, mean))
  print(aggregate(cbind(het_false_any, het_overall_gs) ~ scenario + arm, db, mean, na.action = na.pass))
} else {
  cat("=== FULL MODE ===\n")
  da <- run_part_a(R = 200L)
  write.csv(da, file.path(SIM_OUT_DIR, "v3_matched_fdr_reps.csv"), row.names = FALSE)
  sa <- summarize_with_ci(da, c("rho", "stat", "het_stat", "tau"))
  write.csv(sa, file.path(SIM_OUT_DIR, "v3_matched_fdr_summary.csv"), row.names = FALSE)
  print(sa[, c("rho", "stat", "tau", "recall_mean", "fdr_mean", "het_overall_gs_mean", "het_fdr_mean")])

  db <- run_part_b(R = 300L)
  write.csv(db, file.path(SIM_OUT_DIR, "v3_robustness_reps.csv"), row.names = FALSE)
  sb <- summarize_with_ci(db, c("scenario", "arm", "screen", "inference"))
  write.csv(sb, file.path(SIM_OUT_DIR, "v3_robustness_summary.csv"), row.names = FALSE)
  print(sb[, c("scenario", "arm", "n_reps", "het_false_any_mean", "het_false_any_ci_low", "het_false_any_ci_high",
               "het_false_cs_rate_mean", "het_overall_gs_mean")])
}
