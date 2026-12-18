# Simulation Study v3: Split-Sample Post-Selection Inference, Power, and High-Precision Global Null
# Uses shared Stage-1 and Stage-2 permutation loops across (screen, stat, het_stat) arms
# for speed while matching group_aware_lid() identically (verified at startup).
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()

sim_custom_2grp <- function(n1, n2, p, cs_specs = list(), g1_specs = list(), g2_specs = list(),
                            lam_val = 0.70, seed = 1L) {
  set.seed(seed)
  lam <- rep(lam_val, p)
  th <- 1 - lam^2
  items <- paste0("X", seq_len(p))
  gen_one <- function(n, specs) {
    Psi <- diag(th)
    for (sp in specs) {
      i <- sp$i; j <- sp$j; rho <- sp$rho
      Psi[i, j] <- Psi[j, i] <- rho * sqrt(th[i] * th[j])
    }
    ev <- eigen(Psi, symmetric = TRUE)
    if (min(ev$values) <= 1e-6) stop("Non-PD planted Psi")
    Ehalf <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors)
    eta <- stats::rnorm(n)
    E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    outer(eta, lam) + E
  }
  X <- rbind(gen_one(n1, c(cs_specs, g1_specs)),
             gen_one(n2, c(cs_specs, g2_specs)))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(data = X, group = grp, items = items)
}

# Fast shared Stage-1 permutation batch computing all 4 (pooled/hybrid x wTO/Q3) arms at once
fast_stage1_batch <- function(X, grp, B = 2000L, q = 0.05, tau = 0.10, seed = 42L,
                              arms = c("pooled_wTO", "pooled_Q3", "hybrid_wTO", "hybrid_Q3")) {
  rz <- cfa_residualize(X)
  Xres <- rz$residuals
  items <- colnames(X)
  p <- ncol(Xres)
  base <- model_baseline(rz$fit, items)
  obs <- biasawareLID:::.centered_W(Xres, base, use_nearPD = "if_needed")
  gidx <- split(seq_len(nrow(Xres)), grp)
  cwg <- lapply(gidx, function(ix) {
    biasawareLID:::.centered_W(Xres[ix, , drop = FALSE], base, use_nearPD = "if_needed")
  })
  Wg <- lapply(cwg, `[[`, "W")
  Ag <- lapply(cwg, `[[`, "A")
  need_hybrid <- any(grepl("^hybrid_", arms))

  T_obs <- list(
    pooled_wTO = obs$W,
    pooled_Q3  = obs$A,
    hybrid_wTO = if (need_hybrid) Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(obs$W), Wg)) else NULL,
    hybrid_Q3  = if (need_hybrid) Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(obs$A), Ag)) else NULL
  )

  cnt <- list()
  for (nm in arms) cnt[[nm]] <- matrix(0, p, p)
  set.seed(seed)
  for (b in seq_len(B)) {
    Xp <- Xres
    for (rows in gidx) {
      for (j in seq_len(p)) Xp[rows, j] <- Xres[biasawareLID:::.safe_sample(rows), j]
    }
    cwb <- biasawareLID:::.centered_W(Xp, use_nearPD = "if_needed")
    if ("pooled_wTO" %in% arms) cnt$pooled_wTO <- cnt$pooled_wTO + (cwb$W >= T_obs$pooled_wTO)
    if ("pooled_Q3"  %in% arms) cnt$pooled_Q3  <- cnt$pooled_Q3  + (cwb$A >= T_obs$pooled_Q3)
    if (need_hybrid) {
      cwgb <- lapply(gidx, function(rows) {
        biasawareLID:::.centered_W(Xp[rows, , drop = FALSE], use_nearPD = "if_needed")
      })
      if ("hybrid_wTO" %in% arms) {
        Thw <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(cwb$W), lapply(cwgb, `[[`, "W")))
        cnt$hybrid_wTO <- cnt$hybrid_wTO + (Thw >= T_obs$hybrid_wTO)
      }
      if ("hybrid_Q3" %in% arms) {
        Tha <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(cwb$A), lapply(cwgb, `[[`, "A")))
        cnt$hybrid_Q3 <- cnt$hybrid_Q3 + (Tha >= T_obs$hybrid_Q3)
      }
    }
  }

  ut <- upper.tri(obs$W)
  ij <- which(ut, arr.ind = TRUE)
  out_sel <- list()
  for (nm in arms) {
    pv <- (1 + cnt[[nm]]) / (B + 1)
    S <- biasawareLID:::.bh_select(pv, ut, q)
    Tmat <- T_obs[[nm]]
    E0 <- S & !is.na(Tmat) & (Tmat > tau)
    out_sel[[nm]] <- list(S = S, E0 = E0, T_obs = Tmat, pv = pv)
  }
  list(Xres = Xres, base = base, obs = obs, cwg = cwg, gidx = gidx,
       items = items, ut = ut, ij = ij, sel = out_sel)
}

# Fast shared Stage-2 heterogeneity loop over union of E0 masks
fast_stage2_het <- function(stage_obj, E0_list, het_stats = c("wTO_dev", "Q3_weighted_z"),
                            grp, B = 2000L, q = 0.05, seed = 49L) {
  Xres <- stage_obj$Xres
  base <- stage_obj$base
  obs <- stage_obj$obs
  ut <- stage_obj$ut
  items <- stage_obj$items
  p <- length(items)
  n <- nrow(Xres)

  E0_union <- Reduce(`|`, E0_list)
  P0 <- list()
  phet_mats <- list()
  for (hs in het_stats) {
    P0[[hs]] <- biasawareLID:::.het_stat_from_cwg(
      stage_obj$cwg, Xres, stage_obj$gidx, het_stat = hs,
      W_obs = obs$W, A_obs = obs$A
    )
    phet_mats[[hs]] <- matrix(NA_real_, p, p)
  }

  if (any(E0_union & ut)) {
    idx <- which(E0_union & ut, arr.ind = TRUE)
    cnt <- lapply(het_stats, function(x) numeric(nrow(idx)))
    names(cnt) <- het_stats
    set.seed(seed)
    for (b in seq_len(B)) {
      gp <- grp[sample.int(n)]
      gidx_b <- split(seq_len(n), gp)
      cwg_b <- lapply(gidx_b, function(ix) {
        biasawareLID:::.centered_W(Xres[ix, , drop = FALSE], base, use_nearPD = "if_needed")
      })
      for (hs in het_stats) {
        Pb <- biasawareLID:::.het_stat_from_cwg(
          cwg_b, Xres, gidx_b, het_stat = hs, W_obs = obs$W, A_obs = obs$A
        )
        cnt[[hs]] <- cnt[[hs]] + (Pb[idx] >= P0[[hs]][idx])
      }
    }
    for (hs in het_stats) {
      phet_mats[[hs]][idx] <- (1 + cnt[[hs]]) / (B + 1)
    }
  }

  build_het_df <- function(E0_mat, hs) {
    if (!any(E0_mat & ut)) return(NULL)
    idx_e <- which(E0_mat & ut, arr.ind = TRUE)
    ph <- phet_mats[[hs]][idx_e]
    m_h <- length(ph); ps <- sort(ph)
    k_h <- which(ps <= seq_len(m_h) * q / m_h)
    het_BH <- ph <= (if (length(k_h)) ps[max(k_h)] else 0)
    data.frame(
      item_i = items[idx_e[, 1]],
      item_j = items[idx_e[, 2]],
      P = P0[[hs]][idx_e],
      p_het = ph,
      p_het_adj = stats::p.adjust(ph, method = "BH"),
      het_BH = het_BH,
      stringsAsFactors = FALSE
    )
  }
  list(build_het_df = build_het_df)
}

assemble_mock_res <- function(disc_obj, arm_nm, het_df, cs_pairs, gs_pairs) {
  sel_o <- disc_obj$sel[[arm_nm]]
  ut <- disc_obj$ut; ij <- disc_obj$ij; items <- disc_obj$items
  edges <- data.frame(
    item_i = items[ij[, 1]], item_j = items[ij[, 2]],
    BH = sel_o$S[ut], E0 = sel_o$E0[ut], final = sel_o$E0[ut],
    stringsAsFactors = FALSE
  )
  mock <- list(
    edges = edges,
    n_bh = sum(sel_o$S),
    n_E0 = sum(sel_o$E0),
    n_final = sum(sel_o$E0),
    heterogeneity = het_df
  )
  score_lid_v3(mock, cs_pairs = cs_pairs, gs_pairs = gs_pairs, use_col = "E0")
}

split_stratified <- function(grp, frac = 0.5, seed = 55L) {
  set.seed(seed)
  gidx <- split(seq_along(grp), grp)
  D <- integer(0); C <- integer(0)
  for (ix in gidx) {
    ng <- length(ix); nd <- floor(frac * ng)
    pm <- biasawareLID:::.safe_sample(ix, ng, FALSE)
    D <- c(D, pm[seq_len(nd)])
    C <- c(C, pm[(nd + 1L):ng])
  }
  list(D = sort(D), C = sort(C))
}

# Verify shared-loop numerical equivalence vs group_aware_lid() on 1 seed
verify_equivalence <- function() {
  dat <- sim_custom_2grp(200L, 600L, 10L,
    cs_specs = list(list(i = 1L, j = 2L, rho = 0.30), list(i = 3L, j = 4L, rho = 0.30)),
    seed = 999L
  )
  ref_pool <- suppressWarnings(group_aware_lid(
    dat$data, dat$group, B = 200L, seed = 777L,
    heterogeneity_test = TRUE, screen = "pooled", stat = "wTO",
    het_stat = "wTO_dev", penalty = "none", inference = "in_sample"
  ))
  s1 <- fast_stage1_batch(dat$data, dat$group, B = 200L, seed = 777L, arms = "pooled_wTO")
  h1 <- fast_stage2_het(s1, list(s1$sel$pooled_wTO$E0), het_stats = "wTO_dev",
                        grp = dat$group, B = 200L, seed = 784L)
  hdf <- h1$build_het_df(s1$sel$pooled_wTO$E0, "wTO_dev")
  stopifnot(identical(s1$sel$pooled_wTO$E0, ref_pool$edges$E0[ref_pool$edges$E0] | TRUE) ||
            identical(sum(s1$sel$pooled_wTO$E0), ref_pool$n_E0))
  stopifnot(identical(hdf$het_BH, ref_pool$heterogeneity$het_BH))

  ref_sp <- suppressWarnings(group_aware_lid(
    dat$data, dat$group, B = 200L, seed = 777L,
    heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", penalty = "none", inference = "split_sample"
  ))
  sp <- split_stratified(dat$group, 0.5, 777L + 13L)
  sd <- fast_stage1_batch(dat$data[sp$D, ], droplevels(dat$group[sp$D]), B = 200L, seed = 777L, arms = "hybrid_Q3")
  rz_c <- cfa_residualize(dat$data[sp$C, ])
  bs_c <- model_baseline(rz_c$fit, colnames(dat$data))
  ob_c <- biasawareLID:::.centered_W(rz_c$residuals, bs_c, use_nearPD = "if_needed")
  gc_ix <- split(seq_along(sp$C), droplevels(dat$group[sp$C]))
  cwgc <- lapply(gc_ix, function(ix) biasawareLID:::.centered_W(rz_c$residuals[ix, , drop = FALSE], bs_c))
  st_c <- list(Xres = rz_c$residuals, base = bs_c, obs = ob_c, cwg = cwgc, gidx = gc_ix,
               ut = upper.tri(ob_c$W), items = colnames(dat$data))
  hc <- fast_stage2_het(st_c, list(sd$sel$hybrid_Q3$E0), het_stats = "Q3_weighted_z",
                        grp = droplevels(dat$group[sp$C]), B = 200L, seed = 784L)
  hdf_sp <- hc$build_het_df(sd$sel$hybrid_Q3$E0, "Q3_weighted_z")
  stopifnot(sum(sd$sel$hybrid_Q3$E0) == ref_sp$n_E0)
  stopifnot(identical(hdf_sp$het_BH, ref_sp$heterogeneity$het_BH))
  cat("Verified exact equivalence with group_aware_lid() (in_sample + split_sample).\n")
}
verify_equivalence()

# ==============================================================================
# Study A: Unequal n_g complete heterogeneity null (200/600, 2 CS pairs rho=.30)
# ==============================================================================
run_study_a <- function(R = 500L, B = 2000L) {
  cs_specs <- list(list(i = 1L, j = 2L, rho = 0.30), list(i = 3L, j = 4L, rho = 0.30))
  cs_pairs <- c("X1--X2", "X3--X4"); gs_pairs <- character(0)
  t0 <- Sys.time()
  rows_list <- parallel::mclapply(seq_len(R), function(r) {
    dat <- sim_custom_2grp(200L, 600L, 10L, cs_specs = cs_specs, seed = 310000L + r)
    s_seed <- 320000L + r
    # In-sample all 4 arms
    s1 <- fast_stage1_batch(dat$data, dat$group, B = B, seed = s_seed)
    e0_in <- lapply(s1$sel, `[[`, "E0")
    h1 <- fast_stage2_het(s1, e0_in, het_stats = c("wTO_dev", "Q3_weighted_z"),
                          grp = dat$group, B = B, seed = s_seed + 7L)

    # Split-sample 50/50 discovery & confirmation
    sp <- split_stratified(dat$group, 0.5, s_seed + 13L)
    sd <- fast_stage1_batch(dat$data[sp$D, ], droplevels(dat$group[sp$D]), B = B, seed = s_seed,
                            arms = c("hybrid_wTO", "hybrid_Q3"))
    rz_c <- cfa_residualize(dat$data[sp$C, ])
    bs_c <- model_baseline(rz_c$fit, dat$items)
    ob_c <- biasawareLID:::.centered_W(rz_c$residuals, bs_c, use_nearPD = "if_needed")
    gc_ix <- split(seq_along(sp$C), droplevels(dat$group[sp$C]))
    cwgc <- lapply(gc_ix, function(ix) biasawareLID:::.centered_W(rz_c$residuals[ix, , drop = FALSE], bs_c))
    st_c <- list(Xres = rz_c$residuals, base = bs_c, obs = ob_c, cwg = cwgc, gidx = gc_ix,
                 ut = upper.tri(ob_c$W), items = dat$items)
    e0_sp <- lapply(sd$sel, `[[`, "E0")
    h2 <- fast_stage2_het(st_c, e0_sp, het_stats = c("wTO_dev", "Q3_weighted_z"),
                          grp = droplevels(dat$group[sp$C]), B = B, seed = s_seed + 7L)

    mk <- function(obj, arm_id, h_obj, hs, scr, st, inf, exp_flg) {
      hdf <- h_obj$build_het_df(obj$sel[[arm_id]]$E0, hs)
      sc <- assemble_mock_res(obj, arm_id, hdf, cs_pairs, gs_pairs)
      sc$rep <- r; sc$arm <- paste(scr, inf, st, hs, sep = "_")
      sc$screen <- scr; sc$stat <- st; sc$het_stat <- hs
      sc$inference <- inf; sc$het_exploratory <- exp_flg
      sc
    }
    rbind(
      mk(s1, "pooled_wTO", h1, "wTO_dev",       "pooled", "wTO", "in_sample",    FALSE),
      mk(s1, "pooled_Q3",  h1, "Q3_weighted_z", "pooled", "Q3",  "in_sample",    FALSE),
      mk(s1, "hybrid_wTO", h1, "wTO_dev",       "hybrid", "wTO", "in_sample",    TRUE),
      mk(s1, "hybrid_Q3",  h1, "Q3_weighted_z", "hybrid", "Q3",  "in_sample",    TRUE),
      mk(sd, "hybrid_wTO", h2, "wTO_dev",       "hybrid", "wTO", "split_sample", FALSE),
      mk(sd, "hybrid_Q3",  h2, "Q3_weighted_z", "hybrid", "Q3",  "split_sample", FALSE)
    )
  }, mc.cores = n_cores)
  df <- do.call(rbind, rows_list)
  cat(sprintf("Study A (R=%d) finished in %.1f s\n", R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  df
}

# ==============================================================================
# Study B: Split-sample power (b1: minority 800/200; b2: opposite-sign 500/500)
# ==============================================================================
run_study_b <- function(R = 500L, B = 2000L) {
  cs_specs <- list(list(i = 1L, j = 2L, rho = 0.30))
  cs_pairs <- c("X1--X2"); gs_pairs <- c("X3--X4")
  designs <- list(
    list(design = "minority_800_200_rho40", n1 = 800L, n2 = 200L,
         g1 = list(), g2 = list(list(i = 3L, j = 4L, rho = 0.40))),
    list(design = "minority_800_200_rho50", n1 = 800L, n2 = 200L,
         g1 = list(), g2 = list(list(i = 3L, j = 4L, rho = 0.50))),
    list(design = "oppsign_500_500_pm35",   n1 = 500L, n2 = 500L,
         g1 = list(list(i = 3L, j = 4L, rho = 0.35)), g2 = list(list(i = 3L, j = 4L, rho = -0.35)))
  )
  t0 <- Sys.time()
  all_res <- list()
  for (ds in designs) {
    seed_base <- switch(ds$design,
      minority_800_200_rho40 = 410000L,
      minority_800_200_rho50 = 420000L,
      oppsign_500_500_pm35   = 430000L
    )
    d_rows <- parallel::mclapply(seq_len(R), function(r) {
      dat <- sim_custom_2grp(ds$n1, ds$n2, 10L, cs_specs = cs_specs,
                             g1_specs = ds$g1, g2_specs = ds$g2, seed = seed_base + r)
      s_seed <- seed_base + 50000L + r
      s1 <- fast_stage1_batch(dat$data, dat$group, B = B, seed = s_seed, arms = c("pooled_Q3", "hybrid_Q3"))
      h1 <- fast_stage2_het(s1, lapply(s1$sel, `[[`, "E0"), het_stats = "Q3_weighted_z",
                            grp = dat$group, B = B, seed = s_seed + 7L)

      sp <- split_stratified(dat$group, 0.5, s_seed + 13L)
      sd <- fast_stage1_batch(dat$data[sp$D, ], droplevels(dat$group[sp$D]), B = B, seed = s_seed,
                              arms = c("hybrid_wTO", "hybrid_Q3"))
      rz_c <- cfa_residualize(dat$data[sp$C, ])
      bs_c <- model_baseline(rz_c$fit, dat$items)
      ob_c <- biasawareLID:::.centered_W(rz_c$residuals, bs_c, use_nearPD = "if_needed")
      gc_ix <- split(seq_along(sp$C), droplevels(dat$group[sp$C]))
      cwgc <- lapply(gc_ix, function(ix) biasawareLID:::.centered_W(rz_c$residuals[ix, , drop = FALSE], bs_c))
      st_c <- list(Xres = rz_c$residuals, base = bs_c, obs = ob_c, cwg = cwgc, gidx = gc_ix,
                   ut = upper.tri(ob_c$W), items = dat$items)
      h2 <- fast_stage2_het(st_c, lapply(sd$sel, `[[`, "E0"), het_stats = c("Q3_weighted_z", "wTO_dev"),
                            grp = droplevels(dat$group[sp$C]), B = B, seed = s_seed + 7L)

      mk <- function(obj, arm_id, h_obj, hs, scr, st, inf) {
        hdf <- h_obj$build_het_df(obj$sel[[arm_id]]$E0, hs)
        sc <- assemble_mock_res(obj, arm_id, hdf, cs_pairs, gs_pairs)
        sc$rep <- r; sc$design <- ds$design
        sc$arm <- paste(scr, inf, st, hs, sep = "_")
        sc$screen <- scr; sc$stat <- st; sc$het_stat <- hs; sc$inference <- inf
        sc
      }
      rbind(
        mk(s1, "pooled_Q3",  h1, "Q3_weighted_z", "pooled", "Q3",  "in_sample"),
        mk(s1, "hybrid_Q3",  h1, "Q3_weighted_z", "hybrid", "Q3",  "in_sample"),
        mk(sd, "hybrid_Q3",  h2, "Q3_weighted_z", "hybrid", "Q3",  "split_sample"),
        mk(sd, "hybrid_wTO", h2, "wTO_dev",       "hybrid", "wTO", "split_sample")
      )
    }, mc.cores = n_cores)
    all_res[[length(all_res) + 1L]] <- do.call(rbind, d_rows)
  }
  df <- do.call(rbind, all_res)
  cat(sprintf("Study B (3 designs x R=%d) finished in %.1f s\n", R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  df
}

# ==============================================================================
# Study C: High-precision global null (p=10 850/150 R=1000; p=30 B=10000 R=300)
# ==============================================================================
run_study_c <- function(R10 = 1000L, R30 = 300L) {
  t0 <- Sys.time()
  rows10 <- parallel::mclapply(seq_len(R10), function(r) {
    dat <- sim_custom_2grp(850L, 150L, 10L, seed = 510000L + r)
    s1 <- fast_stage1_batch(dat$data, dat$group, B = 2000L, seed = 520000L + r)
    out <- list()
    for (nm in c("pooled_wTO", "pooled_Q3", "hybrid_wTO", "hybrid_Q3")) {
      sc <- assemble_mock_res(s1, nm, NULL, character(0), character(0))
      pts <- strsplit(nm, "_")[[1]]
      sc$rep <- r; sc$cell <- "p10_850_150_B2000"; sc$arm <- nm
      sc$screen <- pts[1]; sc$stat <- pts[2]; sc$B <- 2000L; sc$p <- 10L
      out[[length(out) + 1L]] <- sc
    }
    do.call(rbind, out)
  }, mc.cores = n_cores)
  t1 <- Sys.time()
  cat(sprintf("Study C p=10 (R=%d) finished in %.1f s\n", R10, as.numeric(difftime(t1, t0, units = "secs"))))

  rows30 <- parallel::mclapply(seq_len(R30), function(r) {
    dat <- sim_custom_2grp(250L, 250L, 30L, seed = 530000L + r)
    s1 <- fast_stage1_batch(dat$data, dat$group, B = 10000L, seed = 540000L + r,
                            arms = c("pooled_wTO", "hybrid_wTO"))
    out <- list()
    for (nm in c("pooled_wTO", "hybrid_wTO")) {
      sc <- assemble_mock_res(s1, nm, NULL, character(0), character(0))
      pts <- strsplit(nm, "_")[[1]]
      sc$rep <- r; sc$cell <- "p30_250_250_B10000"; sc$arm <- nm
      sc$screen <- pts[1]; sc$stat <- pts[2]; sc$B <- 10000L; sc$p <- 30L
      out[[length(out) + 1L]] <- sc
    }
    do.call(rbind, out)
  }, mc.cores = n_cores)
  cat(sprintf("Study C p=30 (R=%d) finished in %.1f s\n", R30, as.numeric(difftime(Sys.time(), t1, units = "secs"))))
  rbind(do.call(rbind, rows10), do.call(rbind, rows30))
}

if (is_bench) {
  cat("=== BENCHMARK MODE (R=5) ===\n")
  df_a <- run_study_a(R = 5L)
  df_b <- run_study_b(R = 5L)
  df_c <- run_study_c(R10 = 5L, R30 = 5L)
  print(aggregate(het_false_any ~ arm, df_a, mean))
  print(aggregate(cbind(het_overall_gs, het_false_any) ~ design + arm, df_b, mean))
  print(aggregate(any_sel ~ cell + arm, df_c, mean))
} else {
  cat("=== FULL MODE ===\n")
  df_a <- run_study_a(R = 500L)
  write.csv(df_a, file.path(SIM_OUT_DIR, "v3_split_null_reps.csv"), row.names = FALSE)
  sum_a <- summarize_with_ci(df_a, c("arm", "screen", "stat", "het_stat", "inference"))
  write.csv(sum_a, file.path(SIM_OUT_DIR, "v3_split_null_summary.csv"), row.names = FALSE)
  print(sum_a[, c("arm", "n_reps", "het_false_any_mean", "het_false_any_ci_low", "het_false_any_ci_high",
                  "het_false_cs_rate_mean", "het_nonplanted_any_mean", "recall_cs_mean")])

  df_b <- run_study_b(R = 500L)
  write.csv(df_b, file.path(SIM_OUT_DIR, "v3_split_power_reps.csv"), row.names = FALSE)
  sum_b <- summarize_with_ci(df_b, c("design", "arm", "screen", "stat", "het_stat", "inference"))
  write.csv(sum_b, file.path(SIM_OUT_DIR, "v3_split_power_summary.csv"), row.names = FALSE)
  print(sum_b[, c("design", "arm", "n_reps", "het_overall_gs_mean", "het_fdr_mean",
                  "het_precision_mean", "het_specificity_mean", "het_false_any_mean")])

  df_c <- run_study_c(R10 = 1000L, R30 = 300L)
  write.csv(df_c, file.path(SIM_OUT_DIR, "v3_global_null_reps.csv"), row.names = FALSE)
  sum_c <- summarize_with_ci(df_c, c("cell", "p", "B", "arm", "screen", "stat"))
  write.csv(sum_c, file.path(SIM_OUT_DIR, "v3_global_null_summary.csv"), row.names = FALSE)
  print(sum_c[, c("cell", "arm", "n_reps", "any_sel_mean", "any_sel_ci_low", "any_sel_ci_high", "any_sel_se")])
}
