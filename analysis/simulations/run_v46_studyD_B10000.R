#!/usr/bin/env Rscript
# Phase 3 (v4.6): Genuine Study D Reanalysis at B = 10,000 AND B_het = 10,000
# Fixes v4.5 where run_v45_studyD_B10000.R left B_HET = 2000 while reporting B = B_het = 10,000.
# Replicates exact run_v3_targeted_checks.R Part A DGP & seeds (610000 + round(rho*100)*1000 + r, 620000 + r)
# across R = 200 replications per rho in {.30, .40}, Q3 vs wTO, tau in {.05..30}.
# Records explicit B and B_het columns across Stage-1 {2000, 10000} and Stage-2 {2000, 10000}.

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
R          <- if (is_bench) 5L else 200L
B_CKPT     <- if (is_bench) 200L else 2000L
B_FULL     <- if (is_bench) 500L else 10000L
B_HET_CKPT <- if (is_bench) 200L else 2000L
B_HET_FULL <- if (is_bench) 500L else 10000L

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

build_perm_ix <- function(grp, B = 10000L, seed = 49L) {
  n <- length(grp)
  gi <- as.integer(grp)
  small_lvl <- which.min(table(grp))
  idx1 <- which(gi == small_lvl)
  set.seed(seed)
  perms <- vapply(seq_len(B), function(b) which(gi[sample.int(n)] == small_lvl), integer(length(idx1)))
  cbind(idx1, perms)
}

p <- 20L
ut <- upper.tri(diag(p))
ij <- which(ut, arr.ind = TRUE)
items <- paste0("X", seq_len(p))
pkeys <- canon(items[ij[, 1]], items[ij[, 2]])
taus <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
rhos <- c(0.30, 0.40)

cat(sprintf("=== Phase 3 (v4.6): Genuine Study D Reanalysis (R=%d, B={%d,%d}, B_het={%d,%d}, workers=%d) ===\n",
            R, B_CKPT, B_FULL, B_HET_CKPT, B_HET_FULL, n_cores))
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

    # Stage 1 permutations at B_CKPT (2,000) and B_FULL (10,000) on shared draw stream
    mc <- cpp_stage1_perm_batch(Xres, gidx, obs$W, obs$A, obs$W, obs$A, B_FULL, B_CKPT, s_seed)

    # Stage 2 permutations generated up to B_HET_FULL (10,000); first B_HET_CKPT (2,000) draws reused for comparison
    ix_h <- build_perm_ix(dat$group, B = B_HET_FULL, seed = h_seed)
    ymat <- direct_het_two_group(Xres, ix_h)
    ph_2k  <- (1 + rowSums(ymat[, 2L:(B_HET_CKPT + 1L), drop = FALSE] >= ymat[, 1L])) / (B_HET_CKPT + 1)
    ph_10k <- (1 + rowSums(ymat[, 2L:(B_HET_FULL + 1L), drop = FALSE] >= ymat[, 1L])) / (B_HET_FULL + 1)

    true_p <- c(dat$cs_pairs, dat$gs_pairs)
    planted_ut <- pkeys %in% true_p
    cs_ut <- pkeys %in% dat$cs_pairs
    gs_ut <- pkeys %in% dat$gs_pairs

    out_r <- list()
    for (B_info in list(list(B = B_CKPT, pfx = "ckpt_pv_pooled_"), list(B = B_FULL, pfx = "pv_pooled_"))) {
      for (Bhet_info in list(list(B_het = B_HET_CKPT, ph_all = ph_2k), list(B_het = B_HET_FULL, ph_all = ph_10k))) {
        # Emit (2000, 2000), (10000, 2000), and (10000, 10000) — plus (2000, 10000) for completeness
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
              ph <- Bhet_info$ph_all[sel]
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
              rep = r, rho = rho, B = B_info$B, B_het = Bhet_info$B_het,
              stat = st, het_stat = "Q3_weighted_z", tau = tv,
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
    }
    do.call(rbind, out_r)
  }, mc.cores = n_cores)
  all_list[[length(all_list) + 1L]] <- do.call(rbind, rep_rows)
}
df <- do.call(rbind, all_list)
cat(sprintf("Phase 3 Study D finished in %.1f s.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

if (!is_bench) {
  write.csv(df, file.path(SIM_OUT_DIR, "v46_studyD_B10000_reps.csv"), row.names = FALSE)
  summ <- summarize_with_ci(df, c("rho", "B", "B_het", "stat", "het_stat", "tau"))
  write.csv(summ, file.path(SIM_OUT_DIR, "v46_studyD_B10000_summary.csv"), row.names = FALSE)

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

  s10 <- summ[summ$B == B_FULL & summ$B_het == B_HET_FULL, ]
  cat("\n=== Study D Genuine B=10,000, B_het=10,000 Summary ===\n")
  print(s10[, c("rho", "stat", "tau", "recall_mean", "recall_cs_mean", "recall_gs_mean", "fdr_mean", "het_overall_gs_mean", "het_fdr_mean", "het_false_any_mean")], digits = 4)

  d10 <- df[df$B == B_FULL & df$B_het == B_HET_FULL, ]
  p_rows <- list()
  hs_rows <- list()
  set.seed(124567L)
  for (h in rhos) {
    sub_s <- s10[abs(s10$rho - h) < 1e-6, ]
    q3_ok <- sub_s[sub_s$stat == "Q3"  & sub_s$fdr_mean <= 0.03, ]
    wt_ok <- sub_s[sub_s$stat == "wTO" & sub_s$fdr_mean <= 0.03, ]
    t_q3 <- q3_ok$tau[which.max(q3_ok$recall_mean)]
    t_wt <- wt_ok$tau[which.max(wt_ok$recall_mean)]

    sa <- d10[abs(d10$rho - h) < 1e-6 & d10$stat == "Q3"  & abs(d10$tau - t_q3) < 1e-6, ]
    sb <- d10[abs(d10$rho - h) < 1e-6 & d10$stat == "wTO" & abs(d10$tau - t_wt) < 1e-6, ]
    for (mt in c("recall", "recall_cs", "recall_gs", "fdr", "het_overall_gs", "het_fdr", "het_false_any")) {
      pc <- paired_ci(sa, sb, mt, sprintf("rho_%.2f", h), sprintf("Q3_tau%.2f_minus_wTO_tau%.2f", t_q3, t_wt))
      pc$B <- B_FULL; pc$B_het <- B_HET_FULL; pc$q3_tau <- t_q3; pc$wto_tau <- t_wt
      p_rows[[length(p_rows) + 1L]] <- pc
    }

    # Paired B_het=10,000 vs B_het=2,000 at fixed B=10,000; and B=10,000 vs B=2,000 at B_het=2,000
    for (st in c("Q3", "wTO")) {
      for (tv in taus) {
        a_10_10 <- df[abs(df$rho - h) < 1e-6 & df$B == B_FULL & df$B_het == B_HET_FULL & df$stat == st & abs(df$tau - tv) < 1e-6, ]
        a_10_2  <- df[abs(df$rho - h) < 1e-6 & df$B == B_FULL & df$B_het == B_HET_CKPT & df$stat == st & abs(df$tau - tv) < 1e-6, ]
        a_2_2   <- df[abs(df$rho - h) < 1e-6 & df$B == B_CKPT & df$B_het == B_HET_CKPT & df$stat == st & abs(df$tau - tv) < 1e-6, ]
        for (mt in c("recall", "fdr", "het_overall_gs", "het_fdr", "het_false_any")) {
          pc_s1 <- paired_ci(a_10_2, a_2_2, mt, sprintf("rho_%.2f_%s_tau%.2f", h, st, tv), "S1_B10000_minus_B2000_at_Bhet2000")
          pc_s1$B <- B_FULL; pc_s1$B_het <- B_HET_CKPT; pc_s1$q3_tau <- tv; pc_s1$wto_tau <- tv
          p_rows[[length(p_rows) + 1L]] <- pc_s1

          pc_s2 <- paired_ci(a_10_10, a_10_2, mt, sprintf("rho_%.2f_%s_tau%.2f", h, st, tv), "S2_Bhet10000_minus_Bhet2000_at_B10000")
          pc_s2$B <- B_FULL; pc_s2$B_het <- B_HET_FULL; pc_s2$q3_tau <- tv; pc_s2$wto_tau <- tv
          p_rows[[length(p_rows) + 1L]] <- pc_s2
        }
      }
    }

    # 2,000 internal random 50/50 replication splits at B=10,000 & B_het=10,000
    sub_r <- d10[abs(d10$rho - h) < 1e-6, ]
    mat_by_stat <- lapply(c("Q3", "wTO"), function(st) {
      z <- sub_r[sub_r$stat == st, ]
      z <- z[order(z$tau, z$rep), ]
      lapply(z[, c("fdr", "recall", "recall_cs", "recall_gs", "het_overall_gs", "het_fdr", "het_false_any")], matrix, nrow = R)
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
        Q3_recall_cs = q_res[["recall_cs"]], Q3_recall_gs = q_res[["recall_gs"]],
        Q3_het_gs = q_res[["het_overall_gs"]], Q3_het_fdr = q_res[["het_fdr"]],
        wTO_tau = w_res[["tau"]], wTO_fdr = w_res[["fdr"]], wTO_recall = w_res[["recall"]],
        wTO_recall_cs = w_res[["recall_cs"]], wTO_recall_gs = w_res[["recall_gs"]],
        wTO_het_gs = w_res[["het_overall_gs"]], wTO_het_fdr = w_res[["het_fdr"]]
      )
    })
    hs_df <- do.call(rbind, hs_l)
    hs_rows[[length(hs_rows) + 1L]] <- data.frame(
      rho = h, B = B_FULL, B_het = B_HET_FULL, n_splits = nrow(hs_df),
      Q3_recall_mean = mean(hs_df$Q3_recall), Q3_recall_cs_mean = mean(hs_df$Q3_recall_cs),
      Q3_recall_gs_mean = mean(hs_df$Q3_recall_gs), Q3_het_gs_mean = mean(hs_df$Q3_het_gs),
      Q3_het_fdr_mean = mean(hs_df$Q3_het_fdr),
      Q3_fdr_mean = mean(hs_df$Q3_fdr), Q3_fdr_exceed_03 = mean(hs_df$Q3_fdr > 0.03),
      Q3_tau_015_pct = mean(abs(hs_df$Q3_tau - 0.15) < 1e-9),
      Q3_tau_020_pct = mean(abs(hs_df$Q3_tau - 0.20) < 1e-9),
      wTO_recall_mean = mean(hs_df$wTO_recall), wTO_recall_cs_mean = mean(hs_df$wTO_recall_cs),
      wTO_recall_gs_mean = mean(hs_df$wTO_recall_gs), wTO_het_gs_mean = mean(hs_df$wTO_het_gs),
      wTO_het_fdr_mean = mean(hs_df$wTO_het_fdr),
      wTO_fdr_mean = mean(hs_df$wTO_fdr), wTO_fdr_exceed_03 = mean(hs_df$wTO_fdr > 0.03),
      wTO_tau_015_pct = mean(abs(hs_df$wTO_tau - 0.15) < 1e-9),
      wTO_tau_020_pct = mean(abs(hs_df$wTO_tau - 0.20) < 1e-9)
    )
  }

  # Exact row-level delta audit: (B=10k, B_het=2k) vs (B=10k, B_het=10k); and pre-threshold n_bh (B=2k vs 10k)
  a2  <- df[df$B == B_FULL & df$B_het == B_HET_CKPT, ]
  a10 <- df[df$B == B_FULL & df$B_het == B_HET_FULL, ]
  m_s2 <- merge(a2, a10, by = c("rep", "rho", "B", "stat", "tau"))
  stopifnot(nrow(m_s2) == 4800L)
  m_s2$d_het_gs  <- abs(m_s2$het_overall_gs.x - m_s2$het_overall_gs.y) > 1e-12
  m_s2$d_het_fdr <- abs(m_s2$het_fdr.x - m_s2$het_fdr.y) > 1e-12
  m_s2$d_het_any <- abs(as.numeric(m_s2$het_false_any.x) - as.numeric(m_s2$het_false_any.y)) > 1e-12
  m_s2$d_rec     <- abs(m_s2$recall.x - m_s2$recall.y) > 1e-12
  m_s2$d_fdr     <- abs(m_s2$fdr.x - m_s2$fdr.y) > 1e-12
  m_s2$d_any_het <- m_s2$d_het_gs | m_s2$d_het_fdr | m_s2$d_het_any
  da_tau <- aggregate(cbind(d_het_gs, d_het_fdr, d_het_any, d_rec, d_fdr, d_any_het) ~ tau, m_s2, sum)
  da_tau$n_datasets_changed <- vapply(da_tau$tau, function(tv) {
    sub <- m_s2[abs(m_s2$tau - tv) < 1e-6, ]
    length(unique(paste(sub$rep, sub$rho)[sub$d_any_het]))
  }, integer(1))
  b_s1_2  <- df[df$B == B_CKPT & df$B_het == B_HET_CKPT, ]
  b_s1_10 <- df[df$B == B_FULL & df$B_het == B_HET_CKPT, ]
  m_s1 <- merge(b_s1_2, b_s1_10, by = c("rep", "rho", "B_het", "stat", "tau"))
  m_s1$d_nbh <- abs(m_s1$n_bh.x - m_s1$n_bh.y) > 0
  nbh_by_tau <- aggregate(d_nbh ~ tau, m_s1, sum)
  da_tau <- merge(da_tau, nbh_by_tau, by = "tau")
  da_tau$overall_datasets_changed <- length(unique(paste(m_s2$rep, m_s2$rho)[m_s2$d_any_het]))
  write.csv(da_tau, file.path(SIM_OUT_DIR, "v46_studyD_B10000_delta_audit.csv"), row.names = FALSE)
  print(da_tau)

  p_df <- do.call(rbind, p_rows)
  write.csv(p_df[grepl("^Q3_tau", p_df$contrast), ], file.path(SIM_OUT_DIR, "v46_studyD_B10000_paired.csv"), row.names = FALSE)
  write.csv(p_df[grepl("^S[12]_", p_df$contrast), ], file.path(SIM_OUT_DIR, "v46_studyD_B10000_vs_B2000.csv"), row.names = FALSE)
  write.csv(do.call(rbind, hs_rows), file.path(SIM_OUT_DIR, "v46_studyD_B10000_halfsplit.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(SIM_OUT_DIR, "v46_studyD_B10000_session.txt"))
}
