#!/usr/bin/env Rscript
# Phase 2C: Adequate-Resolution Reevaluation of the 108-Cell Baseline Grid (B=2,000 vs B=10,000)
# and 18-Cell Baseline Global-Null (B=2,000 vs B=5,000).
# Recovers exact 108-cell DGP & seeds from Revision/biasawareLID/analysis/simulation/rerun_main_sim_v3.R.
# Usage:
#   Rscript --vanilla run_v45_baseline_resolution.R [--bench] [--part=all|grid|null18]
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp(file.path(script_dir, "v45_stage1_engine.cpp"))

cli_args <- commandArgs(trailingOnly = TRUE)
is_bench <- any(grepl("^--bench$", cli_args))
part_arg <- grep("^--part=", cli_args, value = TRUE)
run_part <- if (length(part_arg)) sub("^--part=", "", part_arg[1]) else "all"
n_cores <- analysis_workers()

CKPT_GRID <- file.path(SIM_OUT_DIR, "checkpoints_v45_baseline_grid")
CKPT_NULL <- file.path(SIM_OUT_DIR, "checkpoints_v45_baseline_null")
dir.create(CKPT_GRID, showWarnings = FALSE, recursive = TRUE)
dir.create(CKPT_NULL, showWarnings = FALSE, recursive = TRUE)

extract_param_mats_diag <- function(fit, items) {
  est <- lavaan::lavInspect(fit, "est")
  L <- as.matrix(est$lambda)
  biasawareLID:::.check_order(items, rownames(L))
  ix <- match(items, rownames(L))
  L <- L[ix, , drop = FALSE]
  th_diag <- pmax(diag(as.matrix(est$theta)), 1e-8)
  Th <- diag(th_diag, nrow = length(th_diag), ncol = length(th_diag))
  dimnames(Th) <- list(rownames(est$theta), rownames(est$theta))
  Th <- Th[ix, ix, drop = FALSE]
  Th_half <- diag(sqrt(diag(Th)), nrow = nrow(Th), ncol = nrow(Th))
  Ph <- as.matrix(est$psi)
  Phalf <- t(biasawareLID:::.safe_chol(Ph))
  Wb <- solve(t(L) %*% solve(Th) %*% L) %*% t(L) %*% solve(Th)
  nu <- if (is.null(est$nu)) rep(0, nrow(L)) else as.numeric(est$nu)[ix]
  list(tPhalf = t(Phalf), tL = t(L), Th_half = Th_half, tWb = t(Wb), nu = nu)
}

# ==============================================================================
# Part 1: 108-Cell Baseline Grid (B = 2,000 vs B = 10,000 paired)
# ==============================================================================
grid108 <- expand.grid(
  N = c(250L, 500L, 1000L),
  p = c(10L, 20L, 30L),
  rho = c(0.10, 0.30, 0.50),
  k = c(2L, 3L),
  loadings = c("equal", "spread"),
  stringsAsFactors = FALSE
)
grid108$cid <- seq_len(nrow(grid108))

run_grid_cell <- function(cd, REPS = 100L, B_full = 10000L, B_ckpt = 2000L, B_het = 1000L) {
  cf <- file.path(CKPT_GRID, sprintf("cid_%03d.rds", cd$cid))
  if (file.exists(cf)) return(readRDS(cf))

  t0 <- Sys.time()
  lam <- if (cd$loadings == "equal") 0.70 else seq(0.40, 0.85, length.out = cd$p)
  ut <- upper.tri(diag(cd$p))
  ij <- which(ut, arr.ind = TRUE)
  items <- paste0("X", seq_len(cd$p))
  pkeys <- canon(items[ij[, 1]], items[ij[, 2]])

  rows_list <- parallel::mclapply(seq_len(REPS), function(rep) {
    d_seed <- 100000L * cd$cid + rep
    s_seed <- 5000000L + 100000L * cd$cid + rep
    s <- simulate_lid_data(N = cd$N, p = cd$p, rho = cd$rho, n_groups = cd$k, loading = lam, seed = d_seed)
    tr <- s$truth
    cs_p <- canon(tr$item_i[tr$class == "consistent"], tr$item_j[tr$class == "consistent"])
    gs_p <- canon(tr$item_i[tr$class == "group_specific"], tr$item_j[tr$class == "group_specific"])
    planted_ut <- pkeys %in% c(cs_p, gs_p)
    cs_ut <- pkeys %in% cs_p
    gs_ut <- pkeys %in% gs_p

    rz <- suppressWarnings(cfa_residualize(s$data))
    conv <- isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "converged"), error = function(e) FALSE))
    adm  <- conv && isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "post.check"), error = function(e) FALSE))
    Xres <- rz$residuals
    bl <- model_baseline(rz$fit, items)
    obs <- cpp_centered_W_parity(Xres, bl)
    gidx <- split(seq_len(nrow(Xres)), s$group)
    cwg <- lapply(gidx, function(ix) cpp_centered_W_parity(Xres[ix, , drop = FALSE], bl))

    pm <- extract_param_mats_diag(rz$fit, items)
    mc <- cpp_stage1_param_batch(
      nrow(Xres), pm$tPhalf, pm$tL, pm$Th_half, pm$tWb, pm$nu, bl, gidx,
      obs$W, obs$A, obs$W, obs$A,
      compute_hybrid = FALSE, B = B_full, B_ckpt = B_ckpt, seed_dbl = s_seed
    )

    # Precompute het_stat matrices (wTO_dev and Q3_weighted_z)
    P_wto <- biasawareLID:::.het_stat_from_cwg(cwg, Xres, gidx, obs$W, stat = "wTO", het_stat = "wTO_dev", W_obs = obs$W, A_obs = obs$A)
    P_wz  <- biasawareLID:::.het_stat_from_cwg(cwg, Xres, gidx, obs$A, stat = "Q3",  het_stat = "Q3_weighted_z", W_obs = obs$W, A_obs = obs$A)

    # Run Stage-2 permutation once on union of E0 masks (B = B_het) if any E0 non-empty
    eval_arm <- function(pv_mat, T_mat, use_ret, hs_nm, P_mat) {
      S <- biasawareLID:::.bh_select(pv_mat, ut, 0.05)
      E0 <- S & !is.na(T_mat) & (T_mat > 0.10)
      if (use_ret) {
        sel <- biasawareLID:::.beta_select(T_mat, P_mat, E0, 0.10, 0.90)
        fin <- sel$final
      } else {
        fin <- E0
      }
      list(S = S, E0 = E0, fin = fin)
    }

    wto_2k  <- eval_arm(mc$ckpt_pv_pooled_wTO, obs$W, TRUE,  "wTO_dev", P_wto)
    wto_10k <- eval_arm(mc$pv_pooled_wTO,      obs$W, TRUE,  "wTO_dev", P_wto)
    wto_np_2k  <- eval_arm(mc$ckpt_pv_pooled_wTO, obs$W, FALSE, "wTO_dev", P_wto)
    wto_np_10k <- eval_arm(mc$pv_pooled_wTO,      obs$W, FALSE, "wTO_dev", P_wto)
    q3_2k   <- eval_arm(mc$ckpt_pv_pooled_Q3,  obs$A, FALSE, "Q3_weighted_z", P_wz)
    q3_10k  <- eval_arm(mc$pv_pooled_Q3,       obs$A, FALSE, "Q3_weighted_z", P_wz)

    E0_union <- wto_2k$E0 | wto_10k$E0 | q3_2k$E0 | q3_10k$E0
    phet_wto_mat <- matrix(NA_real_, cd$p, cd$p)
    phet_wz_mat  <- matrix(NA_real_, cd$p, cd$p)
    if (any(E0_union & ut)) {
      idx_u <- which(E0_union & ut, arr.ind = TRUE)
      cnt_w <- numeric(nrow(idx_u)); cnt_z <- numeric(nrow(idx_u))
      n_tot <- nrow(Xres)
      set.seed(s_seed + 7L)
      for (b in seq_len(B_het)) {
        gb <- split(seq_len(n_tot), s$group[sample.int(n_tot)])
        cwgb <- lapply(gb, function(ix) cpp_centered_W_parity(Xres[ix, , drop = FALSE], bl))
        Pbw <- biasawareLID:::.het_stat_from_cwg(cwgb, Xres, gb, obs$W, stat = "wTO", het_stat = "wTO_dev", W_obs = obs$W, A_obs = obs$A)
        Pbz <- biasawareLID:::.het_stat_from_cwg(cwgb, Xres, gb, obs$A, stat = "Q3",  het_stat = "Q3_weighted_z", W_obs = obs$W, A_obs = obs$A)
        cnt_w <- cnt_w + (Pbw[idx_u] >= P_wto[idx_u])
        cnt_z <- cnt_z + (Pbz[idx_u] >= P_wz[idx_u])
      }
      phet_wto_mat[idx_u] <- (1 + cnt_w) / (B_het + 1)
      phet_wz_mat[idx_u]  <- (1 + cnt_z) / (B_het + 1)
    }

    score_arm <- function(arm_res, B_lbl, method_lbl, phet_mat) {
      e0_u  <- arm_res$E0[ut]
      fin_u <- arm_res$fin[ut]
      bh_u  <- arm_res$S[ut]
      tp <- sum(fin_u & planted_ut); fp <- sum(fin_u & !planted_ut)
      n_fin <- sum(fin_u)
      het_gs <- 0L; het_cs <- 0L; het_np <- 0L
      if (any(e0_u)) {
        ph <- phet_mat[ut][e0_u]
        ps <- sort(ph); mh <- length(ph); kh <- which(ps <= seq_len(mh) * 0.05 / mh)
        cut <- if (length(kh)) ps[max(kh)] else 0
        flg <- ph <= cut
        het_gs <- sum(flg & gs_ut[e0_u])
        het_cs <- sum(flg & cs_ut[e0_u])
        het_np <- sum(flg & !planted_ut[e0_u])
      }
      n_het_tot <- het_gs + het_cs + het_np
      data.frame(
        cid = cd$cid, rep = rep, N = cd$N, p = cd$p, rho = cd$rho, k = cd$k, loadings = cd$loadings,
        B = B_lbl, method = method_lbl,
        n_bh = sum(bh_u), n_E0 = sum(e0_u), n_final = n_fin,
        recall = tp / sum(planted_ut),
        recall_cs = sum(fin_u & cs_ut) / sum(cs_ut),
        recall_gs = if (sum(gs_ut) > 0L) sum(fin_u & gs_ut) / sum(gs_ut) else NA_real_,
        fdr_uncond = if (n_fin > 0L) fp / n_fin else 0.0,
        gs_in_E0 = sum(e0_u & gs_ut),
        het_gs = het_gs,
        het_overall_gs = if (sum(gs_ut) > 0L) het_gs / sum(gs_ut) else NA_real_,
        het_fdr = if (n_het_tot > 0L) (het_cs + het_np) / n_het_tot else 0.0,
        het_false_cs = het_cs,
        q3_20_recall = sum((obs$A[ut] > 0.20) & planted_ut) / sum(planted_ut),
        q3_20_fdr    = if (sum(obs$A[ut] > 0.20) > 0L) sum((obs$A[ut] > 0.20) & !planted_ut) / sum(obs$A[ut] > 0.20) else 0.0,
        cfa_conv = as.integer(conv), cfa_adm = as.integer(adm),
        stringsAsFactors = FALSE
      )
    }

    rbind(
      score_arm(wto_2k,     B_ckpt, "wTO_retention", phet_wto_mat),
      score_arm(wto_10k,    B_full, "wTO_retention", phet_wto_mat),
      score_arm(wto_np_2k,  B_ckpt, "wTO_nopenalty", phet_wto_mat),
      score_arm(wto_np_10k, B_full, "wTO_nopenalty", phet_wto_mat),
      score_arm(q3_2k,      B_ckpt, "Q3_nopenalty",  phet_wz_mat),
      score_arm(q3_10k,     B_full, "Q3_nopenalty",  phet_wz_mat)
    )
  }, mc.cores = n_cores)

  out_df <- do.call(rbind, rows_list)
  saveRDS(out_df, cf)
  cat(sprintf("[Grid cid %03d/%d] p=%2d N=%4d rho=%.1f k=%d %-6s in %.1f s\n",
              cd$cid, nrow(grid108), cd$p, cd$N, cd$rho, cd$k, cd$loadings,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  out_df
}

# ==============================================================================
# Part 2: 18-Cell Baseline Global-Null (p in {10,20} x N x 3 loadings, B=2000 vs B=5000)
# ==============================================================================
grid_null18 <- expand.grid(
  p = c(10L, 20L),
  N = c(250L, 500L, 1000L),
  loadings = c("equal", "spread_30_90", "spread_50_80"),
  stringsAsFactors = FALSE
)
grid_null18$ncid <- seq_len(nrow(grid_null18))

run_null18_cell <- function(cd, REPS = 200L, B_full = 5000L, B_ckpt = 2000L) {
  cf <- file.path(CKPT_NULL, sprintf("ncid_%02d.rds", cd$ncid))
  if (file.exists(cf)) return(readRDS(cf))

  t0 <- Sys.time()
  lam <- switch(cd$loadings,
    equal        = rep(0.70, cd$p),
    spread_30_90 = seq(0.30, 0.90, length.out = cd$p),
    spread_50_80 = seq(0.50, 0.80, length.out = cd$p)
  )
  th <- 1 - lam^2
  items <- paste0("X", seq_len(cd$p))
  ut <- upper.tri(diag(cd$p))
  n1 <- cd$N %/% 2L; n2 <- cd$N - n1
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))

  rows_list <- parallel::mclapply(seq_len(REPS), function(rep) {
    d_seed <- 9100000L + 1000L * cd$ncid + rep
    s_seed <- 9200000L + 1000L * cd$ncid + rep
    set.seed(d_seed)
    eta <- stats::rnorm(cd$N)
    E <- sweep(matrix(stats::rnorm(cd$N * cd$p), cd$N, cd$p), 2, sqrt(th), `*`)
    X <- outer(eta, lam) + E
    colnames(X) <- items

    rz <- suppressWarnings(cfa_residualize(X))
    conv <- isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "converged"), error = function(e) FALSE))
    adm  <- conv && isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "post.check"), error = function(e) FALSE))
    Xres <- rz$residuals
    bl <- model_baseline(rz$fit, items)
    obs <- cpp_centered_W_parity(Xres, bl)
    gidx <- split(seq_len(nrow(Xres)), grp)
    cwg <- lapply(gidx, function(ix) cpp_centered_W_parity(Xres[ix, , drop = FALSE], bl))

    T_obs <- list(
      pooled_wTO = obs$W,
      pooled_Q3  = obs$A,
      hybrid_wTO = Reduce(pmax, c(list(obs$W), lapply(cwg, `[[`, "W"))),
      hybrid_Q3  = Reduce(pmax, c(list(obs$A), lapply(cwg, `[[`, "A")))
    )
    mc_shuf <- cpp_stage1_perm_batch(Xres, gidx, T_obs$pooled_wTO, T_obs$pooled_Q3,
                                     T_obs$hybrid_wTO, T_obs$hybrid_Q3, B_full, B_ckpt, s_seed)
    pm <- extract_param_mats_diag(rz$fit, items)
    mc_para <- cpp_stage1_param_batch(nrow(Xres), pm$tPhalf, pm$tL, pm$Th_half, pm$tWb,
                                      pm$nu, bl, gidx,
                                      T_obs$pooled_wTO, T_obs$pooled_Q3,
                                      T_obs$hybrid_wTO, T_obs$hybrid_Q3,
                                      TRUE, B_full, B_ckpt, s_seed)

    out_r <- list()
    for (ref_nm in c("shuffled", "parametric")) {
      mc <- if (ref_nm == "shuffled") mc_shuf else mc_para
      for (B_info in list(list(B = B_ckpt, pfx = "ckpt_pv_"), list(B = B_full, pfx = "pv_"))) {
        for (arm_nm in c("pooled_wTO", "pooled_Q3", "hybrid_wTO", "hybrid_Q3")) {
          pv <- mc[[paste0(B_info$pfx, arm_nm)]]
          S <- biasawareLID:::.bh_select(pv, ut, 0.05)
          E0 <- S & !is.na(T_obs[[arm_nm]]) & (T_obs[[arm_nm]] > 0.10)
          out_r[[length(out_r) + 1L]] <- data.frame(
            ncid = cd$ncid, rep = rep, p = cd$p, N = cd$N, loadings = cd$loadings,
            ref_method = ref_nm, B = B_info$B, arm = arm_nm,
            n_bh = sum(S[ut]), n_E0 = sum(E0[ut]),
            any_bh = (sum(S[ut]) > 0L), any_sel = (sum(E0[ut]) > 0L),
            cfa_conv = as.integer(conv), cfa_adm = as.integer(adm),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    do.call(rbind, out_r)
  }, mc.cores = n_cores)

  out_df <- do.call(rbind, rows_list)
  saveRDS(out_df, cf)
  cat(sprintf("[Null18 %02d/%d] p=%2d N=%4d %-12s in %.1f s\n",
              cd$ncid, nrow(grid_null18), cd$p, cd$N, cd$loadings,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  out_df
}

REPS_GRID <- if (is_bench) 3L else 100L
B_GRID_F  <- if (is_bench) 500L else 10000L
B_GRID_C  <- if (is_bench) 200L else 2000L
B_GRID_H  <- if (is_bench) 200L else 1000L

REPS_N18  <- if (is_bench) 3L else 200L
B_N18_F   <- if (is_bench) 500L else 5000L
B_N18_C   <- if (is_bench) 200L else 2000L

if (run_part %in% c("all", "grid")) {
  cat(sprintf("=== Phase 2C Part 1: 108-Cell Grid (R=%d, B=%d vs %d, workers=%d) ===\n",
              REPS_GRID, B_GRID_C, B_GRID_F, n_cores))
  g_list <- lapply(seq_len(nrow(grid108)), function(i) {
    run_grid_cell(grid108[i, ], REPS = REPS_GRID, B_full = B_GRID_F, B_ckpt = B_GRID_C, B_het = B_GRID_H)
  })
  g_df <- do.call(rbind, g_list)
  if (!is_bench) {
    write.csv(g_df, file.path(SIM_OUT_DIR, "v45_baseline_grid_B10000_reps.csv"), row.names = FALSE)
    g_sum <- summarize_with_ci(g_df, c("p", "rho", "B", "method"),
                               c("recall", "recall_cs", "recall_gs", "fdr_uncond", "n_bh", "n_E0", "n_final", "het_overall_gs", "het_fdr", "q3_20_recall", "q3_20_fdr"))
    g_sum_all <- summarize_with_ci(g_df, c("rho", "loadings", "B", "method"),
                                   c("recall", "fdr_uncond", "het_overall_gs", "het_fdr"))
    write.csv(g_sum, file.path(SIM_OUT_DIR, "v45_baseline_grid_B10000_summary.csv"), row.names = FALSE)
    write.csv(g_sum_all, file.path(SIM_OUT_DIR, "v45_baseline_grid_B10000_by_loadings.csv"), row.names = FALSE)

    # Paired B=10000 minus B=2000 differences
    pdiff_rows <- list()
    for (mth in unique(g_df$method)) {
      for (pv in unique(g_df$p)) {
        for (rh in unique(g_df$rho)) {
          s2 <- g_df[g_df$method == mth & g_df$p == pv & abs(g_df$rho - rh) < 1e-6 & g_df$B == B_GRID_C, ]
          s10 <- g_df[g_df$method == mth & g_df$p == pv & abs(g_df$rho - rh) < 1e-6 & g_df$B == B_GRID_F, ]
          s2 <- s2[order(s2$cid, s2$rep), ]; s10 <- s10[order(s10$cid, s10$rep), ]
          stopifnot(identical(s2$cid, s10$cid), identical(s2$rep, s10$rep))
          for (mt in c("recall", "fdr_uncond", "n_bh", "n_E0", "het_overall_gs")) {
            d <- s10[[mt]] - s2[[mt]]; d <- d[!is.na(d)]
            se <- stats::sd(d) / sqrt(length(d)); mn <- mean(d)
            tcrit <- if (se > 0) stats::qt(0.975, length(d) - 1L) else 0
            pdiff_rows[[length(pdiff_rows) + 1L]] <- data.frame(
              method = mth, p = pv, rho = rh, metric = mt, n = length(d),
              b2000_mean = mean(s2[[mt]], na.rm = TRUE), b10000_mean = mean(s10[[mt]], na.rm = TRUE),
              diff = mn, mcse = se, ci_low = mn - tcrit * se, ci_high = mn + tcrit * se,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    write.csv(do.call(rbind, pdiff_rows), file.path(SIM_OUT_DIR, "v45_baseline_grid_paired_diff.csv"), row.names = FALSE)
  } else {
    print(aggregate(cbind(recall, fdr_uncond) ~ p + rho + B + method, g_df, mean))
    unlink(CKPT_GRID, recursive = TRUE)
  }
}

if (run_part %in% c("all", "null18")) {
  cat(sprintf("=== Phase 2C Part 2: 18-Cell Global Null (R=%d, B=%d vs %d, workers=%d) ===\n",
              REPS_N18, B_N18_C, B_N18_F, n_cores))
  n_list <- lapply(seq_len(nrow(grid_null18)), function(i) {
    run_null18_cell(grid_null18[i, ], REPS = REPS_N18, B_full = B_N18_F, B_ckpt = B_N18_C)
  })
  n_df <- do.call(rbind, n_list)
  if (!is_bench) {
    write.csv(n_df, file.path(SIM_OUT_DIR, "v45_baseline_null_B5000_reps.csv"), row.names = FALSE)
    n_sum <- summarize_with_ci(n_df, c("p", "ref_method", "B", "arm"), c("any_bh", "any_sel", "n_bh", "n_E0", "cfa_conv", "cfa_adm"))
    n_sum_cell <- summarize_with_ci(n_df, c("p", "N", "loadings", "ref_method", "B", "arm"), c("any_bh", "any_sel"))
    write.csv(n_sum, file.path(SIM_OUT_DIR, "v45_baseline_null_B5000_summary.csv"), row.names = FALSE)
    write.csv(n_sum_cell, file.path(SIM_OUT_DIR, "v45_baseline_null_B5000_by_cell.csv"), row.names = FALSE)
    print(n_sum[n_sum$arm %in% c("pooled_wTO", "pooled_Q3"), c("p", "ref_method", "B", "arm", "any_bh_mean", "any_sel_mean", "any_sel_ci_low", "any_sel_ci_high")])
  } else {
    print(aggregate(cbind(any_bh, any_sel) ~ p + ref_method + B + arm, n_df, mean))
    unlink(CKPT_NULL, recursive = TRUE)
  }
}
