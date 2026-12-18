# Version 4.3 Post Hoc Verification, 5-Arm Factorial Ablation, Exact Projections, and Study D/E Checks
# Preserves exact Study A/B seeds, sample splits, and permutation schedules from run_v3_split_sample.R.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()

source(file.path(script_dir, "sim_helpers_v4.R"))
suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp(file.path(script_dir, "direct_ablation_engine.cpp"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
checks_only <- any(grepl("^--checks-only$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()

# Replicate exact Study A/B data generator & helper structure without altering RNG order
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

# Stage-1 permutation screening preserving identical RNG sequence across pooled/hybrid Q3
run_stage1_q3 <- function(X, grp, B = 2000L, q = 0.05, tau = 0.10, seed = 42L) {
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
  Ag <- lapply(cwg, `[[`, "A")
  T_pooled <- obs$A
  T_hybrid <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(obs$A), Ag))

  cnt_pooled <- matrix(0, p, p)
  cnt_hybrid <- matrix(0, p, p)
  set.seed(seed)
  for (b in seq_len(B)) {
    Xp <- Xres
    for (rows in gidx) {
      for (j in seq_len(p)) Xp[rows, j] <- Xres[biasawareLID:::.safe_sample(rows), j]
    }
    cwb <- biasawareLID:::.centered_W(Xp, use_nearPD = "if_needed")
    cwgb <- lapply(gidx, function(rows) biasawareLID:::.centered_W(Xp[rows, , drop = FALSE], use_nearPD = "if_needed"))
    Tha <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(cwb$A), lapply(cwgb, `[[`, "A")))
    cnt_pooled <- cnt_pooled + (cwb$A >= T_pooled)
    cnt_hybrid <- cnt_hybrid + (Tha >= T_hybrid)
  }
  ut <- upper.tri(obs$A)
  ij <- which(ut, arr.ind = TRUE)
  mk <- function(cnt, Tmat) {
    pv <- (1 + cnt) / (B + 1)
    S <- biasawareLID:::.bh_select(pv, ut, q)
    E0 <- S & !is.na(Tmat) & (Tmat > tau)
    list(S = S, E0 = E0)
  }
  list(
    rz = rz, Xres = Xres, base = base, obs = obs, cwg = cwg, gidx = gidx,
    ut = ut, ij = ij, items = items,
    pooled_Q3 = mk(cnt_pooled, T_pooled),
    hybrid_Q3 = mk(cnt_hybrid, T_hybrid)
  )
}

# Build permutation matrix for two-group direct_het_two_group matching group_aware_lid() seed
build_perm_ix <- function(grp, B = 2000L, seed = 49L) {
  n <- length(grp)
  gi <- as.integer(grp)
  small_lvl <- which.min(table(grp))
  idx1 <- which(gi == small_lvl)
  set.seed(seed)
  perms <- vapply(seq_len(B), function(b) which(gi[sample.int(n)] == small_lvl), integer(length(idx1)))
  cbind(idx1, perms)
}

score_arm_metrics <- function(flagged, E0_mask, gs_mask, adj_mask) {
  n_E0 <- sum(E0_mask)
  gs_in_E0 <- sum(E0_mask & gs_mask)
  cs_false_s1 <- sum(E0_mask & !gs_mask)
  # Unconditional Stage-1 FDR relative to GS target vs full planted? Keep both clear:
  # NOTE: Stage-1 targets ALL planted dependencies (cs + gs), scored separately when needed.
  het_total <- sum(flagged)
  het_gs <- sum(flagged & gs_mask)
  het_fp <- sum(flagged & !gs_mask)
  adj_fp <- sum(flagged & adj_mask)
  nonadj_fp <- sum(flagged & !gs_mask & !adj_mask)
  data.frame(
    n_E0 = n_E0,
    gs_in_E0 = gs_in_E0,
    het_total = het_total,
    het_gs = het_gs,
    het_fp = het_fp,
    het_fdr = if (het_total > 0L) het_fp / het_total else 0.0,
    het_false_any = het_fp > 0L,
    adjacent_false = adj_fp,
    nonadjacent_false = nonadj_fp,
    cond_confirm_power = if (gs_in_E0 > 0L) het_gs / gs_in_E0 else NA_real_,
    stringsAsFactors = FALSE
  )
}

bh_on_subset <- function(raw_p, mask, q = 0.05) {
  out <- logical(length(raw_p))
  if (!any(mask)) return(out)
  ph <- raw_p[mask]
  m_h <- length(ph)
  ps <- sort(ph)
  k_h <- which(ps <= seq_len(m_h) * q / m_h)
  cut_h <- if (length(k_h)) ps[max(k_h)] else 0
  out[mask] <- (ph <= cut_h)
  out
}

designs <- list(
  list(design = "null",                  n1 = 200L, n2 = 600L,
       cs = list(list(i = 1L, j = 2L, rho = 0.30), list(i = 3L, j = 4L, rho = 0.30)),
       g1 = list(), g2 = list(),
       data_seed_base = 310000L, stage_seed_offset = 10000L,
       cs_pairs = c("X1--X2", "X3--X4"), gs_pairs = character(0)),
  list(design = "minority_800_200_rho40", n1 = 800L, n2 = 200L,
       cs = list(list(i = 1L, j = 2L, rho = 0.30)),
       g1 = list(), g2 = list(list(i = 3L, j = 4L, rho = 0.40)),
       data_seed_base = 410000L, stage_seed_offset = 50000L,
       cs_pairs = c("X1--X2"), gs_pairs = c("X3--X4")),
  list(design = "minority_800_200_rho50", n1 = 800L, n2 = 200L,
       cs = list(list(i = 1L, j = 2L, rho = 0.30)),
       g1 = list(), g2 = list(list(i = 3L, j = 4L, rho = 0.50)),
       data_seed_base = 420000L, stage_seed_offset = 50000L,
       cs_pairs = c("X1--X2"), gs_pairs = c("X3--X4")),
  list(design = "oppsign_500_500_pm35",   n1 = 500L, n2 = 500L,
       cs = list(list(i = 1L, j = 2L, rho = 0.30)),
       g1 = list(list(i = 3L, j = 4L, rho = 0.35)), g2 = list(list(i = 3L, j = 4L, rho = -0.35)),
       data_seed_base = 430000L, stage_seed_offset = 50000L,
       cs_pairs = c("X1--X2"), gs_pairs = c("X3--X4"))
)

# ==============================================================================
# CHECK 1: Multi-replication C++ vs package equivalence (r = 1..5 across all 4 designs)
# ==============================================================================
p <- 10L
ut <- upper.tri(diag(p))
ij <- which(ut, arr.ind = TRUE)
items <- paste0("X", seq_len(p))
pkeys <- canon(items[ij[, 1]], items[ij[, 2]])
B <- 2000L

paired_contrast <- function(sub_a, sub_b, col_nm, design_nm, label) {
  sub_a <- sub_a[order(sub_a$rep), ]; sub_b <- sub_b[order(sub_b$rep), ]
  stopifnot(identical(sub_a$rep, sub_b$rep))
  d <- as.numeric(sub_a[[col_nm]]) - as.numeric(sub_b[[col_nm]])
  n_r <- length(d); m <- mean(d); se <- stats::sd(d) / sqrt(n_r)
  tcrit <- if (se > 0) stats::qt(0.975, n_r - 1L) else 0
  data.frame(
    design = design_nm, contrast = label, metric = col_nm, R = n_r,
    arm_a_mean = mean(as.numeric(sub_a[[col_nm]])),
    arm_b_mean = mean(as.numeric(sub_b[[col_nm]])),
    diff = m, mcse = se, ci_low = m - tcrit * se, ci_high = m + tcrit * se,
    stringsAsFactors = FALSE
  )
}

if (!checks_only) {
cat("=== CHECK 1: C++ direct_het_two_group vs biasawareLID (20 datasets x 45 pairs) ===\n")

cpp_rows <- list()
for (ds in designs) {
  for (r in 1:5) {
    d_seed <- ds$data_seed_base + r
    s_seed <- d_seed + ds$stage_seed_offset
    h_seed <- s_seed + 7L
    dat <- sim_custom_2grp(ds$n1, ds$n2, p, ds$cs, ds$g1, ds$g2, seed = d_seed)
    rz <- cfa_residualize(dat$data)
    stopifnot(lavaan::lavInspect(rz$fit, "converged"), lavaan::lavInspect(rz$fit, "post.check"))
    ix <- build_perm_ix(dat$group, B = B, seed = h_seed)
    ymat <- direct_het_two_group(rz$residuals, ix)
    p_cpp <- (1 + rowSums(ymat[, -1L, drop = FALSE] >= ymat[, 1L])) / (B + 1)
    padj_cpp <- stats::p.adjust(p_cpp, method = "BH")

    ref <- biasawareLID:::.heterogeneity_pvalues(
      rz$residuals, dat$group, S_obs = diag(p), E0 = ut,
      baseline = NULL, B = B, seed = h_seed, stat = "Q3", het_stat = "Q3_weighted_z"
    )
    max_stat_diff <- max(abs(ref$P - ymat[, 1L]))
    max_p_diff    <- max(abs(ref$p_het - p_cpp))
    max_padj_diff <- max(abs(ref$p_het_adj - padj_cpp))
    stopifnot(max_stat_diff < 1e-10, max_p_diff == 0, max_padj_diff < 1e-15)
    cpp_rows[[length(cpp_rows) + 1L]] <- data.frame(
      design = ds$design, rep = r, n_pairs = 45L,
      max_stat_diff = max_stat_diff, max_p_diff = max_p_diff, max_padj_diff = max_padj_diff
    )
  }
}
cpp_df <- do.call(rbind, cpp_rows)
write.csv(cpp_df, file.path(SIM_OUT_DIR, "v43_cpp_validation.csv"), row.names = FALSE)
cat(sprintf("C++ validation passed across all 20 datasets (900 pair tests); global max |stat diff| = %.3e\n",
            max(cpp_df$max_stat_diff)))

# ==============================================================================
# CHECK 2: 5-Arm Factorial Ablation on all 2,000 Study A/B datasets
# ==============================================================================
R_run <- if (is_bench) 5L else 500L
cat(sprintf("\n=== CHECK 2: 5-Arm Factorial Ablation across 4 designs x R=%d ===\n", R_run))
t0 <- Sys.time()

run_one_design <- function(ds) {
  gs_mask <- pkeys %in% ds$gs_pairs
  all_true_mask <- pkeys %in% c(ds$cs_pairs, ds$gs_pairs)
  # Touch X3 or X4 (not (X3, X4) itself): applicable in Study B; 0 for Study A null
  adj_mask <- if (length(ds$gs_pairs) > 0L) (ij[, 1] %in% 3:4 | ij[, 2] %in% 3:4) & !gs_mask else rep(FALSE, length(pkeys))

  rows_list <- parallel::mclapply(seq_len(R_run), function(r) {
    d_seed <- ds$data_seed_base + r
    s_seed <- d_seed + ds$stage_seed_offset
    h_seed <- s_seed + 7L
    dat <- sim_custom_2grp(ds$n1, ds$n2, p, ds$cs, ds$g1, ds$g2, seed = d_seed)

    # Full-sample Stage 1 + residualization (for Arm 1 and Arm 5)
    s1_full <- run_stage1_q3(dat$data, dat$group, B = B, seed = s_seed)
    ix_full <- build_perm_ix(dat$group, B = B, seed = h_seed)
    y_full <- direct_het_two_group(s1_full$Xres, ix_full)
    p_full <- (1 + rowSums(y_full[, -1L, drop = FALSE] >= y_full[, 1L])) / (B + 1)

    # Split-sample discovery & confirmation (exact split_stratified)
    sp <- split_stratified(dat$group, 0.5, s_seed + 13L)
    s1_disc <- run_stage1_q3(dat$data[sp$D, , drop = FALSE], droplevels(dat$group[sp$D]), B = B, seed = s_seed)
    rz_conf <- cfa_residualize(dat$data[sp$C, , drop = FALSE])
    grp_conf <- droplevels(dat$group[sp$C])
    ix_conf <- build_perm_ix(grp_conf, B = B, seed = h_seed)
    y_conf <- direct_het_two_group(rz_conf$residuals, ix_conf)
    p_conf <- (1 + rowSums(y_conf[, -1L, drop = FALSE] >= y_conf[, 1L])) / (B + 1)

    e0_all45 <- rep(TRUE, length(pkeys))
    e0_pool_d <- s1_disc$pooled_Q3$E0[ut]
    e0_hyb_d  <- s1_disc$hybrid_Q3$E0[ut]
    e0_hyb_f  <- s1_full$hybrid_Q3$E0[ut]

    f_arm1 <- bh_on_subset(p_full, e0_all45)
    f_arm2 <- bh_on_subset(p_conf, e0_all45)
    f_arm3 <- bh_on_subset(p_conf, e0_pool_d)
    f_arm4 <- bh_on_subset(p_conf, e0_hyb_d)
    f_arm5 <- bh_on_subset(p_full, e0_hyb_f)

    wrap_arm <- function(arm_nm, flg, e0m) {
      sc <- score_arm_metrics(flg, e0m, gs_mask, adj_mask)
      sc$stage1_recall_all <- sum(e0m & all_true_mask) / length(c(ds$cs_pairs, ds$gs_pairs))
      sc$stage1_recall_gs  <- if (length(ds$gs_pairs) > 0L) sum(e0m & gs_mask) / length(ds$gs_pairs) else NA_real_
      sc$stage1_fdr_all    <- if (sum(e0m) > 0L) sum(e0m & !all_true_mask) / sum(e0m) else 0.0
      sc$design <- ds$design
      sc$rep <- r
      sc$arm <- arm_nm
      sc$cfa_full_conv <- lavaan::lavInspect(s1_full$rz$fit, "converged")
      sc$cfa_full_adm  <- lavaan::lavInspect(s1_full$rz$fit, "post.check")
      sc$cfa_conf_conv <- lavaan::lavInspect(rz_conf$fit, "converged")
      sc$cfa_conf_adm  <- lavaan::lavInspect(rz_conf$fit, "post.check")
      sc
    }

    rbind(
      wrap_arm("all45_full",        f_arm1, e0_all45),
      wrap_arm("all45_confirm_half", f_arm2, e0_all45),
      wrap_arm("pooled_split_Q3",   f_arm3, e0_pool_d),
      wrap_arm("hybrid_split_Q3",   f_arm4, e0_hyb_d),
      wrap_arm("hybrid_insample_Q3", f_arm5, e0_hyb_f)
    )
  }, mc.cores = n_cores)
  do.call(rbind, rows_list)
}

ab_reps <- do.call(rbind, lapply(designs, run_one_design))
cat(sprintf("5-arm ablation finished in %.1f s (%d rows)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), nrow(ab_reps)))

if (!is_bench) {
  # Verify exact identity of Arm 4 & Arm 5 with archived v3 CSVs!
  arch_null <- read.csv(file.path(SIM_OUT_DIR, "v3_split_null_reps.csv")); arch_null$design <- "null"
  arch_pow  <- read.csv(file.path(SIM_OUT_DIR, "v3_split_power_reps.csv"))
  common_c  <- intersect(names(arch_null), names(arch_pow))
  arch_all  <- rbind(arch_null[, common_c], arch_pow[, common_c])

  check_match <- function(new_arm, old_arm) {
    sub_n <- subset(ab_reps, arm == new_arm)
    sub_o <- subset(arch_all, arm == old_arm)
    mrg <- merge(sub_n, sub_o, by = c("design", "rep"))
    stopifnot(nrow(mrg) == 2000L)
    stopifnot(all(mrg$n_E0.x == mrg$n_E0.y),
              all(mrg$gs_in_E0.x == mrg$gs_in_E0.y),
              all(mrg$het_gs.x == mrg$het_gs.y),
              all(mrg$het_false_any.x == mrg$het_false_any.y),
              max(abs(mrg$het_fdr.x - mrg$het_fdr.y)) < 1e-12)
  }
  check_match("hybrid_split_Q3",    "hybrid_split_sample_Q3_Q3_weighted_z")
  check_match("hybrid_insample_Q3", "hybrid_in_sample_Q3_Q3_weighted_z")
  cat("Verified bit-for-bit match of Arm 4 (hybrid_split_Q3) & Arm 5 (hybrid_insample_Q3) across all 2,000 datasets!\n")
}

write.csv(ab_reps, file.path(SIM_OUT_DIR, "v43_ablation_reps.csv"), row.names = FALSE)

# Summarize each (design, arm)
sum_list <- list()
for (ds_nm in unique(ab_reps$design)) {
  for (arm_nm in unique(ab_reps$arm)) {
    sub <- ab_reps[ab_reps$design == ds_nm & ab_reps$arm == arm_nm, ]
    R_n <- nrow(sub)
    n_any <- sum(sub$het_false_any)
    wc <- wilson_ci(n_any, R_n)
    n_gs_e0 <- sum(sub$gs_in_E0)
    sum_list[[length(sum_list) + 1L]] <- data.frame(
      design = ds_nm, arm = arm_nm, R = R_n,
      gs_power = mean(sub$het_gs),
      gs_in_E0_rate = mean(sub$gs_in_E0),
      cond_confirm_power_agg = if (n_gs_e0 > 0L) sum(sub$het_gs) / n_gs_e0 else NA_real_,
      stage1_fdr_all = mean(sub$stage1_fdr_all),
      stage1_recall_all = mean(sub$stage1_recall_all),
      het_fdr_mean = mean(sub$het_fdr),
      het_false_any = mean(sub$het_false_any),
      het_false_any_ci_low = wc[["lower"]],
      het_false_any_ci_high = wc[["upper"]],
      total_false_flags = sum(sub$het_fp),
      total_adj_false = sum(sub$adjacent_false),
      adj_share_of_false = if (sum(sub$het_fp) > 0L) sum(sub$adjacent_false) / sum(sub$het_fp) else NA_real_,
      mean_E0 = mean(sub$n_E0),
      stringsAsFactors = FALSE
    )
  }
}
ab_sum <- do.call(rbind, sum_list)
write.csv(ab_sum, file.path(SIM_OUT_DIR, "v43_ablation_summary.csv"), row.names = FALSE)

contrast_defs <- list(
  c("all45_full",        "hybrid_split_Q3",   "all45_full_minus_hybrid_split"),
  c("all45_full",        "all45_confirm_half","all45_full_minus_all45_confirm"),
  c("all45_confirm_half","hybrid_split_Q3",   "all45_confirm_minus_hybrid_split"),
  c("hybrid_split_Q3",   "pooled_split_Q3",   "hybrid_split_minus_pooled_split"),
  c("hybrid_insample_Q3","hybrid_split_Q3",   "hybrid_insample_minus_hybrid_split")
)
pc_rows <- list()
for (ds in designs) {
  for (cd in contrast_defs) {
    sa <- ab_reps[ab_reps$design == ds$design & ab_reps$arm == cd[1], ]
    sb <- ab_reps[ab_reps$design == ds$design & ab_reps$arm == cd[2], ]
    mets <- if (ds$design == "null") c("het_fdr", "het_false_any") else c("het_gs", "het_fdr", "het_false_any")
    for (mt in mets) pc_rows[[length(pc_rows) + 1L]] <- paired_contrast(sa, sb, mt, ds$design, cd[3])
  }
}
pc_df <- do.call(rbind, pc_rows)
write.csv(pc_df, file.path(SIM_OUT_DIR, "v43_ablation_paired_contrasts.csv"), row.names = FALSE)
} else {
  cat("=== checks_only: loading archived Check 1/2 outputs ===\n")
  ab_sum <- read.csv(file.path(SIM_OUT_DIR, "v43_ablation_summary.csv"))
}

# ==============================================================================
# CHECK 3: Exact Population Projection Propagation across ALL Study B designs
# ==============================================================================
cat("\n=== CHECK 3: Exact Population Projection Propagation (Study B x 3 designs) ===\n")
set.seed(20261217L)
exact_cov_sample <- function(S, n = 500L) {
  p_k <- ncol(S)
  Z0 <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * p_k), n, p_k))))[, -1L] * sqrt(n)
  Z <- Z0 %*% chol(S)
  stopifnot(max(abs(crossprod(Z) / n - S)) < 1e-8)
  Z
}

proj_list <- list()
for (ds in designs[2:4]) {
  make_S <- function(specs, rho_add = list()) {
    Th <- diag(1 - 0.70^2, p)
    for (sp in c(specs, rho_add)) {
      Th[sp$i, sp$j] <- Th[sp$j, sp$i] <- sp$rho * sqrt(Th[sp$i, sp$i] * Th[sp$j, sp$j])
    }
    outer(rep(0.70, p), rep(0.70, p)) + Th
  }
  S1 <- make_S(ds$cs, ds$g1); S2 <- make_S(ds$cs, ds$g2)
  w1 <- ds$n1 / (ds$n1 + ds$n2); w2 <- 1 - w1
  S_pool <- w1 * S1 + w2 * S2
  dimnames(S_pool) <- list(items, items)
  fit_pop <- lavaan::cfa(paste0("F =~ ", paste(items, collapse = " + ")),
                         sample.cov = S_pool, sample.nobs = ds$n1 + ds$n2,
                         sample.cov.rescale = FALSE, std.lv = TRUE, estimator = "ML")
  stopifnot(lavaan::lavInspect(fit_pop, "converged"), lavaan::lavInspect(fit_pop, "post.check"))
  est <- lavaan::lavInspect(fit_pop, "est")
  L <- est$lambda; Tinv <- solve(est$theta)
  W <- solve(t(L) %*% Tinv %*% L) %*% t(L) %*% Tinv
  beta <- S_pool %*% t(W) / as.numeric(W %*% S_pool %*% t(W))
  A <- diag(p) - beta %*% W
  stopifnot(max(abs(A %*% S_pool %*% t(W))) < 1e-8)
  R1 <- stats::cov2cor(A %*% S1 %*% t(A))
  R2 <- stats::cov2cor(A %*% S2 %*% t(A))

  # Empirical check against biasawareLID::cfa_residualize
  Y_w <- rbind(exact_cov_sample(S1, ds$n1), exact_cov_sample(S2, ds$n2))
  colnames(Y_w) <- items
  res_emp <- biasawareLID::cfa_residualize(Y_w)$residuals
  max_pkg_diff <- max(abs(stats::cor(res_emp[seq_len(ds$n1), ]) - R1),
                      abs(stats::cor(res_emp[(ds$n1 + 1L):(ds$n1 + ds$n2), ]) - R2))
  stopifnot(max_pkg_diff < 1e-4)

  r1_vec <- R1[ut]; r2_vec <- R2[ut]
  # Structural Theta difference before scoring
  Th1 <- S1 - outer(rep(0.70, p), rep(0.70, p))
  Th2 <- S2 - outer(rep(0.70, p), rep(0.70, p))
  th_diff <- (Th1 - Th2)[ut]
  pair_type <- ifelse(th_diff != 0, "GS", ifelse(ij[, 1] %in% 3:4 | ij[, 2] %in% 3:4, "adjacent", "other"))
  proj_list[[length(proj_list) + 1L]] <- data.frame(
    design = ds$design, item_i = items[ij[, 1]], item_j = items[ij[, 2]],
    pair_type = pair_type, theta_diff = th_diff,
    r1_proj = r1_vec, r2_proj = r2_vec, delta_proj = r1_vec - r2_vec,
    max_pkg_diff = max_pkg_diff, stringsAsFactors = FALSE
  )
  cat(sprintf("  %s: GS |delta|=%.4f; adj [%.4f, %.4f]; other [%.4f, %.4f]; max|pkg-pop|=%.2e\n",
              ds$design,
              abs((r1_vec - r2_vec)[pair_type == "GS"]),
              min(abs((r1_vec - r2_vec)[pair_type == "adjacent"])),
              max(abs((r1_vec - r2_vec)[pair_type == "adjacent"])),
              min(abs((r1_vec - r2_vec)[pair_type == "other"])),
              max(abs((r1_vec - r2_vec)[pair_type == "other"])),
              max_pkg_diff))
}
proj_df <- do.call(rbind, proj_list)
write.csv(proj_df, file.path(SIM_OUT_DIR, "v43_projection_propagation.csv"), row.names = FALSE)

# ==============================================================================
# CHECK 4: Study D Fixed-Grid, Study D 2,000 Half-Splits, & Study E Paired Intervals
# ==============================================================================
cat("\n=== CHECK 4: Study D & Study E Paired Intervals & Half-Split Calibration ===\n")
D_reps <- read.csv(file.path(SIM_OUT_DIR, "v3_matched_fdr_reps.csv"))
d_fixed_list <- list(); d_split_list <- list()
set.seed(124567L)
for (h in c(0.30, 0.40)) {
  sub <- D_reps[abs(D_reps$rho - h) < 1e-9, ]
  t_q3 <- 0.20
  t_wto <- if (h == 0.30) 0.15 else 0.20
  a <- sub[sub$stat == "Q3" & abs(sub$tau - t_q3) < 1e-9, ]
  b <- sub[sub$stat == "wTO" & abs(sub$tau - t_wto) < 1e-9, ]
  for (mt in c("recall", "recall_cs", "recall_gs", "fdr", "het_overall_gs", "het_fdr")) {
    pc <- paired_contrast(a, b, mt, paste0("rho_", h), "Q3_minus_wTO")
    pc$rho <- h; pc$q3_tau <- t_q3; pc$wto_tau <- t_wto
    d_fixed_list[[length(d_fixed_list) + 1L]] <- pc
  }
  mat_by_stat <- lapply(c("Q3", "wTO"), function(st) {
    z <- sub[sub$stat == st, ]
    z <- z[order(z$tau, z$rep), ]
    stopifnot(nrow(z) == 1200L, all(z$rep == rep(1:200, 6)))
    lapply(z[, c("fdr", "recall", "recall_cs", "recall_gs", "het_overall_gs")], matrix, nrow = 200L)
  })
  th <- sort(unique(sub$tau))
  hs_rows <- lapply(1:2000, function(sp_i) {
    tr <- sample.int(200L, 100L)
    pick_one <- function(mm) {
      j <- which(colMeans(mm$fdr[tr, ]) <= 0.03)[1]
      c(tau = th[j], vapply(mm, function(m) mean(m[-tr, j]), numeric(1)))
    }
    q_res <- pick_one(mat_by_stat[[1L]])
    w_res <- pick_one(mat_by_stat[[2L]])
    data.frame(
      rho = h, split = sp_i,
      Q3_tau = q_res[["tau"]], Q3_fdr = q_res[["fdr"]], Q3_recall = q_res[["recall"]],
      Q3_recall_cs = q_res[["recall_cs"]], Q3_recall_gs = q_res[["recall_gs"]], Q3_het_overall_gs = q_res[["het_overall_gs"]],
      wTO_tau = w_res[["tau"]], wTO_fdr = w_res[["fdr"]], wTO_recall = w_res[["recall"]],
      wTO_recall_cs = w_res[["recall_cs"]], wTO_recall_gs = w_res[["recall_gs"]], wTO_het_overall_gs = w_res[["het_overall_gs"]]
    )
  })
  d_split_list[[as.character(h)]] <- do.call(rbind, hs_rows)
}
d_fixed_df <- do.call(rbind, d_fixed_list)
d_split_all <- do.call(rbind, d_split_list)
write.csv(d_fixed_df, file.path(SIM_OUT_DIR, "v43_studyD_fixed_paired.csv"), row.names = FALSE)

# Summarize Study D 2,000 half splits + threshold selection counts
hs_sum <- do.call(rbind, lapply(split(d_split_all, d_split_all$rho), function(df_r) {
  data.frame(
    rho = df_r$rho[1], n_splits = nrow(df_r),
    Q3_recall_mean = mean(df_r$Q3_recall), Q3_recall_cs_mean = mean(df_r$Q3_recall_cs),
    Q3_recall_gs_mean = mean(df_r$Q3_recall_gs), Q3_het_gs_mean = mean(df_r$Q3_het_overall_gs),
    Q3_fdr_mean = mean(df_r$Q3_fdr), Q3_fdr_exceed_03 = mean(df_r$Q3_fdr > 0.03),
    Q3_tau_020_pct = mean(abs(df_r$Q3_tau - 0.20) < 1e-9),
    wTO_recall_mean = mean(df_r$wTO_recall), wTO_recall_cs_mean = mean(df_r$wTO_recall_cs),
    wTO_recall_gs_mean = mean(df_r$wTO_recall_gs), wTO_het_gs_mean = mean(df_r$wTO_het_overall_gs),
    wTO_fdr_mean = mean(df_r$wTO_fdr), wTO_fdr_exceed_03 = mean(df_r$wTO_fdr > 0.03),
    wTO_tau_015_pct = mean(abs(df_r$wTO_tau - 0.15) < 1e-9),
    wTO_tau_020_pct = mean(abs(df_r$wTO_tau - 0.20) < 1e-9)
  )
}))
write.csv(hs_sum, file.path(SIM_OUT_DIR, "v43_studyD_halfsplit_summary.csv"), row.names = FALSE)

# Study E paired intervals
E_reps <- read.csv(file.path(SIM_OUT_DIR, "v3_mgcfa_benchmark_reps.csv"))
e_list <- list()
for (est_k in c("mlr", "wlsmv")) {
  for (dt in unique(E_reps$dtype)) {
    sub <- E_reps[E_reps$dtype == dt, ]
    m_q3 <- if (est_k == "mlr") "mlr_hybrid_split_Q3_wz" else "wlsmv_poly_hybrid_split_Q3_wz"
    m_mg <- paste0("mgcfa_", est_k, "_matchedE0_split_lrt_bh")
    if (m_mg %in% sub$method && m_q3 %in% sub$method) {
      sa <- sub[sub$method == m_q3, ]; sb <- sub[sub$method == m_mg, ]
      for (mt in c("het_overall_gs", "het_fdr", "het_false_any")) {
        pc <- paired_contrast(sa, sb, mt, paste(dt, est_k, sep = "_"), "splitQ3_minus_matchedMGCFA")
        pc$dtype <- dt; pc$est <- est_k
        e_list[[length(e_list) + 1L]] <- pc
      }
    }
  }
}
e_paired_df <- do.call(rbind, e_list)
write.csv(e_paired_df, file.path(SIM_OUT_DIR, "v43_studyE_paired.csv"), row.names = FALSE)

print(ab_sum[, c("design", "arm", "gs_power", "het_fdr_mean", "het_false_any", "total_adj_false", "adj_share_of_false")], digits = 4)
print(hs_sum, digits = 4)
print(e_paired_df[, c("dtype", "est", "metric", "arm_a_mean", "arm_b_mean", "diff", "ci_low", "ci_high")], digits = 4)
cat("Done.\n")
