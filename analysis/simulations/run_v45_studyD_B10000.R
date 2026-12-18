#!/usr/bin/env Rscript
# Phase 3: Study D Matched-FDR Reanalysis at Adequate Permutation Resolution (B = 10,000 vs B = 2,000)
# Replicates exact run_v3_targeted_checks.R Part A DGP & seeds (610000L + round(rho*100)*1000L + r, 620000L + r)
# across R = 200 replications per rho in {.30, .40}, Q3 vs wTO, full tau grid {.05..30}.
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp(file.path(script_dir, "v45_stage1_engine.cpp"))
Rcpp::sourceCpp(file.path(script_dir, "direct_ablation_engine.cpp"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()
R <- if (is_bench) 5L else 200L
B_FULL <- if (is_bench) 500L else 10000L
B_CKPT <- if (is_bench) 200L else 2000L
B_HET  <- if (is_bench) 200L else 2000L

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

build_perm_ix <- function(grp, B = 2000L, seed = 49L) {
  n <- length(grp)
  gi <- as.integer(grp)
  small_lvl <- which.min(table(grp))
  idx1 <- which(gi == small_lvl)
  set.seed(seed)
  perms <- vapply(seq_len(B), function(b) which(gi[sample.int(n)] == small_lvl), integer(length(idx1)))
  cbind(idx1, perms)
}

# Validate C++ Stage-2 vs group_aware_lid on r = 1..3
p <- 20L
ut <- upper.tri(diag(p))
ij <- which(ut, arr.ind = TRUE)
items <- paste0("X", seq_len(p))
pkeys <- canon(items[ij[, 1]], items[ij[, 2]])
taus <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
rhos <- c(0.30, 0.40)

cat(sprintf("=== Phase 3: Study D Reanalysis (R=%d, B_ckpt=%d, B_full=%d, B_het=%d, workers=%d) ===\n",
            R, B_CKPT, B_FULL, B_HET, n_cores))
t0 <- Sys.time()

all_list <- list()
for (rho in rhos) {
  rep_rows <- parallel::mclapply(seq_len(R), function(r) {
    d_seed <- 610000L + round(rho * 100) * 1000L + r
    s_seed <- 620000L + r
    h_seed <- s_seed + 7L
    dat <- sim_cliques_2grp(rho = rho, N = 500L, p = 20L, seed = d_seed)
    rz <- suppressWarnings(cfa_residualize(dat$data))
    conv <- isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "converged"), error = function(e) FALSE))
    adm  <- conv && isTRUE(tryCatch(lavaan::lavInspect(rz$fit, "post.check"), error = function(e) FALSE))
    Xres <- rz$residuals
    bl <- model_baseline(rz$fit, items)
    obs <- cpp_centered_W_parity(Xres, bl)
    gidx <- split(seq_len(nrow(Xres)), dat$group)

    # Pooled Stage-1 permutation at B_CKPT (2,000) and B_FULL (10,000) on identical draws
    mc <- cpp_stage1_perm_batch(Xres, gidx, obs$W, obs$A, obs$W, obs$A, B_FULL, B_CKPT, s_seed)

    # Stage-2 Q3_weighted_z permutation across all 190 pairs via verified C++ engine
    # Note: direct_het_two_group iterates j = 1..p-1, l = 0..j-1 (column-major upper tri order matches which(upper.tri()))
    ix_h <- build_perm_ix(dat$group, B = B_HET, seed = h_seed)
    ymat <- direct_het_two_group(Xres, ix_h)
    ph_all <- (1 + rowSums(ymat[, -1L, drop = FALSE] >= ymat[, 1L])) / (B_HET + 1)

    true_p <- c(dat$cs_pairs, dat$gs_pairs)
    planted_ut <- pkeys %in% true_p
    cs_ut <- pkeys %in% dat$cs_pairs
    gs_ut <- pkeys %in% dat$gs_pairs

    out_r <- list()
    for (B_info in list(list(B = B_CKPT, pfx = "ckpt_pv_pooled_"), list(B = B_FULL, pfx = "pv_pooled_"))) {
      for (st in c("Q3", "wTO")) {
        pv <- mc[[paste0(B_info$pfx, st)]]
        Tmat <- if (st == "Q3") obs$A else obs$W
        S_bh <- biasawareLID:::.bh_select(pv, ut, 0.05)[ut]
        t_vec <- Tmat[ut]
        for (tv in taus) {
          sel <- S_bh & !is.na(t_vec) & (t_vec > tv)
          tp <- sum(sel & planted_ut)
          fp <- sum(sel & !planted_ut)
          n_sel <- tp + fp
          tp_cs <- sum(sel & cs_ut)
          tp_gs <- sum(sel & gs_ut)

          het_gs <- 0L; het_cs <- 0L; het_np <- 0L
          if (any(sel)) {
            ph <- ph_all[sel]
            mh <- length(ph); ps <- sort(ph)
            kh <- which(ps <= seq_len(mh) * 0.05 / mh)
            cut_h <- if (length(kh)) ps[max(kh)] else 0
            flg <- ph <= cut_h
            het_gs <- sum(flg & gs_ut[sel])
            het_cs <- sum(flg & cs_ut[sel])
            het_np <- sum(flg & !planted_ut[sel])
          }
          het_fp <- het_cs + het_np
          het_tot <- het_gs + het_fp
          out_r[[length(out_r) + 1L]] <- data.frame(
            rep = r, rho = rho, B = B_info$B, stat = st, het_stat = "Q3_weighted_z", tau = tv,
            n_bh = sum(S_bh), n_sel = n_sel,
            recall = tp / length(true_p),
            recall_cs = tp_cs / length(dat$cs_pairs),
            recall_gs = tp_gs / length(dat$gs_pairs),
            precision = if (n_sel > 0L) tp / n_sel else NA_real_,
            fdr = if (n_sel > 0L) fp / n_sel else 0.0,
            het_overall_gs = het_gs / length(dat$gs_pairs),
            het_fdr = if (het_tot > 0L) het_fp / het_tot else 0.0,
            het_false_cs = het_cs / length(dat$cs_pairs),
            het_false_any = (het_fp > 0L),
            cfa_conv = as.integer(conv), cfa_adm = as.integer(adm),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    do.call(rbind, out_r)
  }, mc.cores = n_cores)
  all_list[[length(all_list) + 1L]] <- do.call(rbind, rep_rows)
}
df <- do.call(rbind, all_list)
cat(sprintf("Phase 3 Study D finished in %.1f s.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

if (!is_bench) {
  write.csv(df, file.path(SIM_OUT_DIR, "v45_studyD_B10000_reps.csv"), row.names = FALSE)
  summ <- summarize_with_ci(df, c("rho", "B", "stat", "het_stat", "tau"))
  write.csv(summ, file.path(SIM_OUT_DIR, "v45_studyD_B10000_summary.csv"), row.names = FALSE)

  # Paired Q3 - wTO at B=10,000 for matched-FDR thresholds (<= .03)
  paired_ci <- function(sa, sb, mt, ds_lbl, con_lbl) {
    sa <- sa[order(sa$rep), ]; sb <- sb[order(sb$rep), ]
    stopifnot(identical(sa$rep, sb$rep))
    d <- as.numeric(sa[[mt]]) - as.numeric(sb[[mt]])
    se <- stats::sd(d) / sqrt(length(d)); mn <- mean(d)
    tc <- if (se > 0) stats::qt(0.975, length(d) - 1L) else 0
    data.frame(
      design = ds_lbl, contrast = con_lbl, metric = mt, R = length(d),
      arm_a_mean = mean(as.numeric(sa[[mt]])), arm_b_mean = mean(as.numeric(sb[[mt]])),
      diff = mn, mcse = se, ci_low = mn - tc * se, ci_high = mn + tc * se,
      stringsAsFactors = FALSE
    )
  }

  # Determine highest-recall tau <= .03 FDR at B=10,000 per rho x stat
  s10 <- summ[summ$B == B_FULL, ]
  cat("\n=== Study D B=10,000 Summary ===\n")
  print(s10[, c("rho", "stat", "tau", "recall_mean", "recall_cs_mean", "recall_gs_mean", "fdr_mean", "het_overall_gs_mean", "het_fdr_mean")], digits = 4)

  d10 <- df[df$B == B_FULL, ]
  p_rows <- list()
  hs_rows <- list()
  set.seed(124567L)
  for (h in rhos) {
    sub_s <- s10[abs(s10$rho - h) < 1e-6, ]
    q3_ok <- sub_s[sub_s$stat == "Q3"  & sub_s$fdr_mean <= 0.03, ]
    wt_ok <- sub_s[sub_s$stat == "wTO" & sub_s$fdr_mean <= 0.03, ]
    t_q3 <- q3_ok$tau[which.max(q3_ok$recall_mean)]
    t_wt <- wt_ok$tau[which.max(wt_ok$recall_mean)]
    cat(sprintf("Matched <= .03 FDR optimal tau at rho=%.2f (B=10000): Q3 tau=%.2f, wTO tau=%.2f\n", h, t_q3, t_wt))

    sa <- d10[abs(d10$rho - h) < 1e-6 & d10$stat == "Q3"  & abs(d10$tau - t_q3) < 1e-6, ]
    sb <- d10[abs(d10$rho - h) < 1e-6 & d10$stat == "wTO" & abs(d10$tau - t_wt) < 1e-6, ]
    for (mt in c("recall", "recall_cs", "recall_gs", "fdr", "het_overall_gs", "het_fdr")) {
      pc <- paired_ci(sa, sb, mt, sprintf("rho_%.2f", h), sprintf("Q3_tau%.2f_minus_wTO_tau%.2f", t_q3, t_wt))
      pc$q3_tau <- t_q3; pc$wto_tau <- t_wt
      p_rows[[length(p_rows) + 1L]] <- pc
    }

    # Also compare B=10,000 vs B=2,000 paired at same (stat, tau)
    for (st in c("Q3", "wTO")) {
      for (tv in c(0.10, 0.15, 0.20)) {
        a10 <- df[abs(df$rho - h) < 1e-6 & df$B == B_FULL & df$stat == st & abs(df$tau - tv) < 1e-6, ]
        b2  <- df[abs(df$rho - h) < 1e-6 & df$B == B_CKPT & df$stat == st & abs(df$tau - tv) < 1e-6, ]
        for (mt in c("recall", "recall_cs", "recall_gs", "fdr", "het_overall_gs")) {
          pc2 <- paired_ci(a10, b2, mt, sprintf("rho_%.2f_%s_tau%.2f", h, st, tv), "B10000_minus_B2000")
          pc2$q3_tau <- tv; pc2$wto_tau <- tv
          p_rows[[length(p_rows) + 1L]] <- pc2
        }
      }
    }

    # 2,000 internal random 50/50 replication splits at B = 10,000
    sub_r <- d10[abs(d10$rho - h) < 1e-6, ]
    mat_by_stat <- lapply(c("Q3", "wTO"), function(st) {
      z <- sub_r[sub_r$stat == st, ]
      z <- z[order(z$tau, z$rep), ]
      lapply(z[, c("fdr", "recall", "recall_cs", "recall_gs", "het_overall_gs")], matrix, nrow = R)
    })
    th <- sort(unique(sub_r$tau))
    hs_l <- lapply(1:2000, function(sp_i) {
      tr <- sample.int(R, R %/% 2L)
      pick_one <- function(mm) {
        ok_j <- which(colMeans(mm$fdr[tr, ]) <= 0.03)
        j <- if (length(ok_j)) ok_j[which.max(colMeans(mm$recall[tr, ok_j, drop = FALSE]))] else length(th)
        c(tau = th[j], vapply(mm, function(m) mean(m[-tr, j]), numeric(1)))
      }
      q_res <- pick_one(mat_by_stat[[1L]])
      w_res <- pick_one(mat_by_stat[[2L]])
      data.frame(
        rho = h, split = sp_i,
        Q3_tau = q_res[["tau"]], Q3_fdr = q_res[["fdr"]], Q3_recall = q_res[["recall"]],
        Q3_recall_cs = q_res[["recall_cs"]], Q3_recall_gs = q_res[["recall_gs"]], Q3_het_gs = q_res[["het_overall_gs"]],
        wTO_tau = w_res[["tau"]], wTO_fdr = w_res[["fdr"]], wTO_recall = w_res[["recall"]],
        wTO_recall_cs = w_res[["recall_cs"]], wTO_recall_gs = w_res[["recall_gs"]], wTO_het_gs = w_res[["het_overall_gs"]]
      )
    })
    hs_df <- do.call(rbind, hs_l)
    hs_rows[[length(hs_rows) + 1L]] <- data.frame(
      rho = h, n_splits = nrow(hs_df),
      Q3_recall_mean = mean(hs_df$Q3_recall), Q3_recall_cs_mean = mean(hs_df$Q3_recall_cs),
      Q3_recall_gs_mean = mean(hs_df$Q3_recall_gs), Q3_het_gs_mean = mean(hs_df$Q3_het_gs),
      Q3_fdr_mean = mean(hs_df$Q3_fdr), Q3_fdr_exceed_03 = mean(hs_df$Q3_fdr > 0.03),
      Q3_tau_015_pct = mean(abs(hs_df$Q3_tau - 0.15) < 1e-9),
      Q3_tau_020_pct = mean(abs(hs_df$Q3_tau - 0.20) < 1e-9),
      wTO_recall_mean = mean(hs_df$wTO_recall), wTO_recall_cs_mean = mean(hs_df$wTO_recall_cs),
      wTO_recall_gs_mean = mean(hs_df$wTO_recall_gs), wTO_het_gs_mean = mean(hs_df$wTO_het_gs),
      wTO_fdr_mean = mean(hs_df$wTO_fdr), wTO_fdr_exceed_03 = mean(hs_df$wTO_fdr > 0.03),
      wTO_tau_015_pct = mean(abs(hs_df$wTO_tau - 0.15) < 1e-9),
      wTO_tau_020_pct = mean(abs(hs_df$wTO_tau - 0.20) < 1e-9)
    )
  }
  p_df <- do.call(rbind, p_rows)
  write.csv(p_df[grepl("^Q3_tau", p_df$contrast), ], file.path(SIM_OUT_DIR, "v45_studyD_B10000_paired.csv"), row.names = FALSE)
  write.csv(p_df[p_df$contrast == "B10000_minus_B2000", ], file.path(SIM_OUT_DIR, "v45_studyD_B10000_vs_B2000.csv"), row.names = FALSE)
  write.csv(do.call(rbind, hs_rows), file.path(SIM_OUT_DIR, "v45_studyD_B10000_halfsplit.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(SIM_OUT_DIR, "v45_studyD_B10000_session.txt"))
} else {
  print(aggregate(cbind(recall, fdr, het_overall_gs) ~ rho + B + stat + tau, df[df$tau %in% c(0.10, 0.15, 0.20), ], mean))
}
