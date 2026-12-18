#!/usr/bin/env Rscript
# Phase 1: Stage-1 Reference-Distribution Calibration Simulation (biasawareLID >= 0.4.2)
# Compares:
#   (1) Shuffled-column permutation reference (off-diagonal sample-mean centered)
#   (2) Parametric reference (refit = FALSE, model-implied C0 / correlated Theta)
#   (3) Parametric reference (refit = TRUE, targeted factorial subset)
# Usage:
#   Rscript --vanilla run_v45_stage1_calibration.R [--bench] [--block=all|1AC|1B]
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
block_arg <- grep("^--block=", cli_args, value = TRUE)
run_block <- if (length(block_arg)) sub("^--block=", "", block_arg[1]) else "all"
n_cores <- analysis_workers()

CKPT_DIR <- file.path(SIM_OUT_DIR, "checkpoints_v45_stage1")
dir.create(CKPT_DIR, showWarnings = FALSE, recursive = TRUE)

# Helper: extract factor matrices for cpp_stage1_param_batch
extract_param_mats <- function(fit, items, allow_correlated_theta = FALSE) {
  est <- lavaan::lavInspect(fit, "est")
  L <- as.matrix(est$lambda)
  biasawareLID:::.check_order(items, rownames(L))
  ix <- match(items, rownames(L))
  L <- L[ix, , drop = FALSE]
  Th_raw <- as.matrix(est$theta)
  if (isTRUE(allow_correlated_theta)) {
    Th <- 0.5 * (Th_raw + t(Th_raw))
    dimnames(Th) <- dimnames(Th_raw)
    Th <- Th[ix, ix, drop = FALSE]
    ev_th <- eigen(Th, symmetric = TRUE)
    if (any(!is.finite(ev_th$values)) || min(ev_th$values) <= 1e-8) {
      stop("Non-PD theta in extract_param_mats")
    }
    Th_half <- ev_th$vectors %*% diag(sqrt(ev_th$values), nrow = nrow(Th), ncol = ncol(Th)) %*% t(ev_th$vectors)
  } else {
    th_diag <- pmax(diag(Th_raw), 1e-8)
    Th <- diag(th_diag, nrow = length(th_diag), ncol = length(th_diag))
    dimnames(Th) <- list(rownames(Th_raw), rownames(Th_raw))
    Th <- Th[ix, ix, drop = FALSE]
    Th_half <- diag(sqrt(diag(Th)), nrow = nrow(Th), ncol = nrow(Th))
  }
  Ph <- as.matrix(est$psi)
  Phalf <- t(biasawareLID:::.safe_chol(Ph))
  Wb <- solve(t(L) %*% solve(Th) %*% L) %*% t(L) %*% solve(Th)
  nu <- if (is.null(est$nu)) rep(0, nrow(L)) else as.numeric(est$nu)[ix]
  list(tPhalf = t(Phalf), tL = t(L), Th_half = Th_half, tWb = t(Wb), nu = nu)
}

# Exact refit=TRUE helper matching biasawareLID:::.parametric_pvalues(..., refit = TRUE)
# Uses ML point estimation (se="none", test="none") for complete synthetic data (verified 1e-15 identical to MLR+FIML).
run_param_refit_batch <- function(fit, model_syn, n, items, gidx_list,
                                  obs_pooled_W, obs_pooled_A, obs_hybrid_W, obs_hybrid_A,
                                  B, seed, allow_correlated_theta = FALSE) {
  pm <- extract_param_mats(fit, items, allow_correlated_theta = allow_correlated_theta)
  p <- length(items)
  m <- ncol(pm$tL) # wait: tL is m x p
  m_fac <- nrow(pm$tL)
  cnt_pw <- matrix(0L, p, p); cnt_pq <- matrix(0L, p, p)
  cnt_hw <- matrix(0L, p, p); cnt_hq <- matrix(0L, p, p)
  bl_obs <- model_baseline(fit, items, allow_correlated_theta = allow_correlated_theta)
  tWb <- pm$tWb
  tPhalf <- pm$tPhalf; tL <- pm$tL; Th_half <- pm$Th_half; nu <- pm$nu
  n_conv <- 0L; n_adm <- 0L
  set.seed(seed)
  for (b in seq_len(B)) {
    eta <- matrix(stats::rnorm(n * m_fac), n, m_fac) %*% tPhalf
    err <- matrix(stats::rnorm(n * p), n, p) %*% Th_half
    Xb <- sweep(eta %*% tL + err, 2, nu, `+`)
    colnames(Xb) <- items
    fb <- tryCatch(
      suppressWarnings(lavaan::cfa(model_syn, data = as.data.frame(Xb),
                                   estimator = "ML", se = "none", test = "none",
                                   baseline = FALSE, h1 = FALSE)),
      error = function(e) NULL
    )
    cv <- !is.null(fb) && isTRUE(tryCatch(lavaan::lavInspect(fb, "converged"), error = function(e) FALSE))
    if (cv) {
      n_conv <- n_conv + 1L
      adm <- isTRUE(tryCatch(lavaan::lavInspect(fb, "post.check"), error = function(e) FALSE))
      if (adm) n_adm <- n_adm + 1L
      fs <- lavaan::lavPredict(fb, method = "Bartlett")
      bl <- model_baseline(fb, items, allow_correlated_theta = allow_correlated_theta)
    } else {
      fs <- Xb %*% tWb
      bl <- bl_obs
    }
    qrobj <- qr(cbind(1, fs))
    Qmat <- qr.Q(qrobj)[, seq_len(qrobj$rank), drop = FALSE]
    E <- Xb - Qmat %*% crossprod(Qmat, Xb)
    colnames(E) <- items
    cw <- cpp_centered_W_parity(E, bl)
    hw <- cw$W; ha <- cw$A
    for (gr in gidx_list) {
      cwg <- cpp_centered_W_parity(E[gr, , drop = FALSE], bl)
      hw <- pmax(hw, cwg$W)
      ha <- pmax(ha, cwg$A)
    }
    cnt_pw <- cnt_pw + (cw$W >= obs_pooled_W)
    cnt_pq <- cnt_pq + (cw$A >= obs_pooled_A)
    cnt_hw <- cnt_hw + (hw   >= obs_hybrid_W)
    cnt_hq <- cnt_hq + (ha   >= obs_hybrid_A)
  }
  to_pv <- function(cnt) (1 + cnt) / (B + 1)
  list(
    pv_pooled_wTO = to_pv(cnt_pw), pv_pooled_Q3 = to_pv(cnt_pq),
    pv_hybrid_wTO = to_pv(cnt_hw), pv_hybrid_Q3 = to_pv(cnt_hq),
    refit_conv_rate = n_conv / B, refit_adm_rate = n_adm / B
  )
}

# Data generators
gen_1f_2grp <- function(n1, n2, p, loadings_type = "equal", cs_specs = list(), g2_specs = list(), seed = 1L) {
  set.seed(seed)
  lam <- if (loadings_type == "equal") rep(0.70, p) else seq(0.40, 0.85, length.out = p)
  th <- 1 - lam^2
  items <- paste0("X", seq_len(p))
  gen_one <- function(n, specs) {
    Psi <- diag(th)
    for (sp in specs) {
      Psi[sp$i, sp$j] <- Psi[sp$j, sp$i] <- sp$rho * sqrt(th[sp$i] * th[sp$j])
    }
    ev <- eigen(Psi, symmetric = TRUE)
    stopifnot(min(ev$values) > 1e-6)
    Ehalf <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors)
    eta <- stats::rnorm(n)
    E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    outer(eta, lam) + E
  }
  X <- rbind(gen_one(n1, cs_specs), gen_one(n2, c(cs_specs, g2_specs)))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(data = X, group = grp, items = items, model = paste0("F1 =~ ", paste(items, collapse = " + ")))
}

gen_bifactor_p8 <- function(n1 = 250L, n2 = 250L, seed = 1L) {
  set.seed(seed)
  p <- 8L; items <- paste0("X", seq_len(p))
  lam_g <- seq(0.35, 0.75, length.out = p)
  lam_n <- rep(0, p); lam_n[c(4L, 8L)] <- 0.50
  th <- 1 - lam_g^2 - lam_n^2
  stopifnot(all(th > 0.05))
  n <- n1 + n2
  fg <- stats::rnorm(n); fn <- stats::rnorm(n)
  E <- sweep(matrix(stats::rnorm(n * p), n, p), 2, sqrt(th), `*`)
  X <- outer(fg, lam_g) + outer(fn, lam_n) + E
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  mod <- paste0(
    "Gen =~ ", paste(items, collapse = " + "), "\n",
    "Neg =~ w*X4 + w*X8\n",
    "Gen ~~ 0*Neg"
  )
  list(data = X, group = grp, items = items, model = mod)
}

# Score one Stage-1 arm given pv matrix, T_obs matrix, planted masks, and ut
score_stage1_arm <- function(pv, T_obs, ut, planted_ut, cs_ut, gs_ut, q = 0.05, tau = 0.10) {
  S <- biasawareLID:::.bh_select(pv, ut, q)
  E0 <- S & !is.na(T_obs) & (T_obs > tau)
  bh_ut <- S[ut]
  e0_ut <- E0[ut]
  pv_ut <- pv[ut]

  n_bh <- sum(bh_ut)
  n_e0 <- sum(e0_ut)
  tp <- sum(e0_ut & planted_ut)
  fp <- sum(e0_ut & !planted_ut)
  n_planted <- sum(planted_ut)
  n_cs <- sum(cs_ut)
  n_gs <- sum(gs_ut)

  ks_val <- if (sum(!planted_ut) > 0L) {
    suppressWarnings(as.numeric(stats::ks.test(pv_ut[!planted_ut], "punif")$statistic))
  } else NA_real_

  list(
    metrics = data.frame(
      n_bh = n_bh, n_E0 = n_e0,
      any_bh = (n_bh > 0L), any_E0 = (n_e0 > 0L),
      recall = if (n_planted > 0L) tp / n_planted else NA_real_,
      recall_cs = if (n_cs > 0L) sum(e0_ut & cs_ut) / n_cs else NA_real_,
      recall_gs = if (n_gs > 0L) sum(e0_ut & gs_ut) / n_gs else NA_real_,
      fdr = if (n_e0 > 0L) fp / n_e0 else 0.0,
      mean_p = mean(pv_ut), sd_p = stats::sd(pv_ut),
      frac_p_lt01 = mean(pv_ut <= 0.01),
      frac_p_lt05 = mean(pv_ut <= 0.05),
      frac_p_lt10 = mean(pv_ut <= 0.10),
      ks_unif = ks_val,
      stringsAsFactors = FALSE
    ),
    bh_ut = as.integer(bh_ut),
    e0_ut = as.integer(e0_ut)
  )
}

# Execute a single cell with checkpointing
run_cell <- function(cell_spec) {
  ckpt_file <- file.path(CKPT_DIR, paste0(cell_spec$cell_id, ".rds"))
  if (file.exists(ckpt_file)) {
    cat(sprintf("[SKIP cached] %s\n", cell_spec$cell_id))
    return(readRDS(ckpt_file))
  }
  R <- cell_spec$R
  B <- cell_spec$B
  p <- cell_spec$p
  ut <- upper.tri(diag(p))
  ij <- which(ut, arr.ind = TRUE)
  m_pairs <- nrow(ij)
  items <- paste0("X", seq_len(p))
  pkeys <- canon(items[ij[, 1]], items[ij[, 2]])
  planted_ut <- pkeys %in% c(cell_spec$cs_pairs, cell_spec$gs_pairs)
  cs_ut <- pkeys %in% cell_spec$cs_pairs
  gs_ut <- pkeys %in% cell_spec$gs_pairs

  t0 <- Sys.time()
  rep_out <- parallel::mclapply(seq_len(R), function(r) {
    d_seed <- cell_spec$seed_base + r
    s_seed <- cell_spec$seed_base + 500000L + r
    if (cell_spec$dgp == "1f") {
      dat <- gen_1f_2grp(cell_spec$n1, cell_spec$n2, p, cell_spec$loadings,
                         cs_specs = cell_spec$cs_specs, g2_specs = cell_spec$g2_specs, seed = d_seed)
    } else if (cell_spec$dgp == "bifactor_p8") {
      dat <- gen_bifactor_p8(cell_spec$n1, cell_spec$n2, seed = d_seed)
    } else stop("Unknown dgp")

    t_fit0 <- proc.time()[3]
    rz <- suppressWarnings(cfa_residualize(dat$data, dat$model))
    fit <- rz$fit
    cfa_conv <- isTRUE(tryCatch(lavaan::lavInspect(fit, "converged"), error = function(e) FALSE))
    cfa_adm  <- cfa_conv && isTRUE(tryCatch(lavaan::lavInspect(fit, "post.check"), error = function(e) FALSE))
    Xres <- rz$residuals
    gidx <- split(seq_len(nrow(Xres)), dat$group)

    arm_names <- c("pooled_Q3", "hybrid_Q3", "pooled_wTO", "hybrid_wTO")
    rep_rows <- list()
    pair_bh <- list(); pair_e0 <- list(); c0_mat <- matrix(0, m_pairs, 1)

    # Evaluate each baseline_cu option (for CU cell we test allow_correlated_theta = TRUE and FALSE)
    cu_opts <- cell_spec$allow_cu_list
    for (cu_flag in cu_opts) {
      bl <- model_baseline(fit, items, allow_correlated_theta = cu_flag)
      c0_ut <- bl[ut]
      obs <- cpp_centered_W_parity(Xres, bl)
      obs_g <- lapply(gidx, function(ix) cpp_centered_W_parity(Xres[ix, , drop = FALSE], bl))
      T_obs <- list(
        pooled_wTO = obs$W,
        pooled_Q3  = obs$A,
        hybrid_wTO = Reduce(pmax, c(list(obs$W), lapply(obs_g, `[[`, "W"))),
        hybrid_Q3  = Reduce(pmax, c(list(obs$A), lapply(obs_g, `[[`, "A")))
      )

      for (ref_m in cell_spec$ref_methods) {
        if (ref_m == "param_li_legacy" && cu_flag) next
        if (ref_m == "param_cu" && !cu_flag) next
        if (ref_m == "shuffled" && length(cu_opts) > 1L && !cu_flag) next

        t_r0 <- proc.time()[3]
        conv_rate <- 1.0; adm_rate <- 1.0
        if (ref_m == "shuffled") {
          res_mc <- cpp_stage1_perm_batch(Xres, gidx, T_obs$pooled_wTO, T_obs$pooled_Q3,
                                          T_obs$hybrid_wTO, T_obs$hybrid_Q3, B, 0L, s_seed)
        } else if (ref_m %in% c("param_norefit", "param_cu", "param_li_legacy")) {
          use_cu_sim <- identical(ref_m, "param_cu") || (identical(ref_m, "param_norefit") && isTRUE(cu_flag))
          pm <- extract_param_mats(fit, items, allow_correlated_theta = use_cu_sim)
          res_mc <- cpp_stage1_param_batch(nrow(Xres), pm$tPhalf, pm$tL, pm$Th_half, pm$tWb,
                                           pm$nu, bl, gidx,
                                           T_obs$pooled_wTO, T_obs$pooled_Q3,
                                           T_obs$hybrid_wTO, T_obs$hybrid_Q3,
                                           TRUE, B, 0L, s_seed)
        } else if (ref_m == "param_refit") {
          res_mc <- run_param_refit_batch(fit, dat$model, nrow(Xres), items, gidx,
                                          T_obs$pooled_wTO, T_obs$pooled_Q3,
                                          T_obs$hybrid_wTO, T_obs$hybrid_Q3,
                                          B, s_seed, allow_correlated_theta = cu_flag)
          conv_rate <- res_mc$refit_conv_rate
          adm_rate <- res_mc$refit_adm_rate
        }
        el_sec <- proc.time()[3] - t_r0

        for (an in arm_names) {
          pv <- res_mc[[paste0("pv_", an)]]
          sc <- score_stage1_arm(pv, T_obs[[an]], ut, planted_ut, cs_ut, gs_ut)
          row_df <- sc$metrics
          row_df$cell_id <- cell_spec$cell_id
          row_df$block <- cell_spec$block
          row_df$dgp <- cell_spec$dgp
          row_df$p <- p
          row_df$n1 <- cell_spec$n1; row_df$n2 <- cell_spec$n2
          row_df$loadings <- cell_spec$loadings
          row_df$rho_alt <- cell_spec$rho_alt
          row_df$B <- B
          row_df$rep <- r
          row_df$ref_method <- ref_m
          row_df$allow_cu <- cu_flag
          row_df$arm <- an
          row_df$cfa_conv <- as.integer(cfa_conv)
          row_df$cfa_adm <- as.integer(cfa_adm)
          row_df$refit_conv_rate <- conv_rate
          row_df$refit_adm_rate <- adm_rate
          row_df$runtime_sec <- el_sec
          rep_rows[[length(rep_rows) + 1L]] <- row_df

          key <- paste(ref_m, cu_flag, an, sep = "||")
          pair_bh[[key]] <- sc$bh_ut
          pair_e0[[key]] <- sc$e0_ut
        }
      }
      if (identical(cu_flag, cu_opts[1L])) c0_mat[, 1L] <- c0_ut
    }
    list(rows = do.call(rbind, rep_rows), pair_bh = pair_bh, pair_e0 = pair_e0, c0_ut = c0_mat[, 1L])
  }, mc.cores = n_cores)

  reps_df <- do.call(rbind, lapply(rep_out, `[[`, "rows"))
  c0_mean <- rowMeans(do.call(cbind, lapply(rep_out, `[[`, "c0_ut")))

  # Aggregate pair-level rates across R replications
  keys <- names(rep_out[[1L]]$pair_bh)
  pair_rows <- lapply(keys, function(k) {
    pts <- strsplit(k, "\\|\\|")[[1]]
    bh_m <- rowMeans(do.call(cbind, lapply(rep_out, function(z) z$pair_bh[[k]])))
    e0_m <- rowMeans(do.call(cbind, lapply(rep_out, function(z) z$pair_e0[[k]])))
    data.frame(
      cell_id = cell_spec$cell_id, block = cell_spec$block, p = p,
      n1 = cell_spec$n1, n2 = cell_spec$n2, loadings = cell_spec$loadings,
      rho_alt = cell_spec$rho_alt, B = B, R = R,
      ref_method = pts[1], allow_cu = as.logical(pts[2]), arm = pts[3],
      pair = pkeys, planted = planted_ut, cs = cs_ut, gs = gs_ut,
      mean_C0 = c0_mean, abs_mean_C0 = abs(c0_mean),
      bh_rate = bh_m, e0_rate = e0_m,
      stringsAsFactors = FALSE
    )
  })
  pair_df <- do.call(rbind, pair_rows)

  el_tot <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("[DONE] %s (R=%d, B=%d) in %.1f s\n", cell_spec$cell_id, R, B, el_tot))
  out <- list(reps = reps_df, pairs = pair_df)
  saveRDS(out, ckpt_file)
  out
}

# Build pre-registered specification list
R_main <- if (is_bench) 5L else 500L
R_refit_null <- if (is_bench) 5L else 200L
R_refit_alt  <- if (is_bench) 5L else 200L

cells <- list()

# Block 1A: 12 core complete-null cells (p in {6,10,20} x {250/250, 400/100} x {equal, spread})
if (run_block %in% c("all", "1AC")) {
  cid <- 0L
  for (pv in c(6L, 10L, 20L)) {
    Bv <- if (is_bench) 200L else if (pv == 6L) 1000L else if (pv == 10L) 2000L else 5000L
    for (bal in list(c(250L, 250L), c(400L, 100L))) {
      for (lt in c("equal", "spread")) {
        cid <- cid + 1L
        cells[[length(cells) + 1L]] <- list(
          cell_id = sprintf("1A_p%d_%d_%d_%s", pv, bal[1], bal[2], lt),
          block = "1A_null", dgp = "1f", p = pv, n1 = bal[1], n2 = bal[2],
          loadings = lt, rho_alt = 0, B = Bv, R = R_main,
          cs_specs = list(), g2_specs = list(),
          cs_pairs = character(0), gs_pairs = character(0),
          ref_methods = c("shuffled", "param_norefit"),
          allow_cu_list = FALSE, seed_base = 1100000L + cid * 10000L
        )
      }
    }
  }
}

# Block 1B: refit = TRUE targeted subset (4 null cells + 1 alternative cell, shared seeds with Block 1A)
if (run_block %in% c("all", "1B")) {
  for (pv in c(6L, 10L)) {
    for (lt in c("equal", "spread")) {
      # Match Block 1A seed_base exactly for balanced 250/250!
      cid_match <- if (pv == 6L && lt == "equal") 1L else if (pv == 6L && lt == "spread") 2L else if (pv == 10L && lt == "equal") 5L else 6L
      cells[[length(cells) + 1L]] <- list(
        cell_id = sprintf("1B_refit_null_p%d_250_250_%s", pv, lt),
        block = "1B_refit_null", dgp = "1f", p = pv, n1 = 250L, n2 = 250L,
        loadings = lt, rho_alt = 0, B = if (is_bench) 200L else 1000L, R = R_refit_null,
        cs_specs = list(), g2_specs = list(),
        cs_pairs = character(0), gs_pairs = character(0),
        ref_methods = c("shuffled", "param_norefit", "param_refit"),
        allow_cu_list = FALSE, seed_base = 1100000L + cid_match * 10000L
      )
    }
  }
  cells[[length(cells) + 1L]] <- list(
    cell_id = "1B_refit_alt_p10_250_250_equal_r30",
    block = "1B_refit_alt", dgp = "1f", p = 10L, n1 = 250L, n2 = 250L,
    loadings = "equal", rho_alt = 0.30, B = if (is_bench) 200L else 1000L, R = R_refit_alt,
    cs_specs = list(list(i = 1L, j = 2L, rho = 0.30)),
    g2_specs = list(list(i = 3L, j = 4L, rho = 0.30)),
    cs_pairs = "X1--X2", gs_pairs = "X3--X4",
    ref_methods = c("shuffled", "param_norefit", "param_refit"),
    allow_cu_list = FALSE, seed_base = 1200000L
  )
}

# Block 1C: Structural stress nulls (2-indicator bifactor + CU) & dependence alternatives
if (run_block %in% c("all", "1AC")) {
  cells[[length(cells) + 1L]] <- list(
    cell_id = "1C_bifactor_p8_250_250",
    block = "1C_stress_null", dgp = "bifactor_p8", p = 8L, n1 = 250L, n2 = 250L,
    loadings = "spread", rho_alt = 0, B = if (is_bench) 200L else 1000L, R = R_main,
    cs_specs = list(), g2_specs = list(),
    cs_pairs = character(0), gs_pairs = character(0),
    ref_methods = c("shuffled", "param_norefit"),
    allow_cu_list = FALSE, seed_base = 1310000L
  )
  cells[[length(cells) + 1L]] <- list(
    cell_id = "1C_cu_p10_250_250",
    block = "1C_cu_null", dgp = "1f", p = 10L, n1 = 250L, n2 = 250L,
    loadings = "equal", rho_alt = 0, B = if (is_bench) 200L else 2000L, R = R_main,
    cs_specs = list(list(i = 1L, j = 2L, rho = 0.35)), g2_specs = list(),
    cs_pairs = "X1--X2", gs_pairs = character(0),
    ref_methods = c("shuffled", "param_cu", "param_li_legacy"),
    allow_cu_list = c(TRUE, FALSE), seed_base = 1320000L
  )
  # Note: for CU cell, dat$model must include X1 ~~ X2; override below via custom wrapper or add to cell
  alt_id <- 0L
  for (bal in list(c(250L, 250L), c(400L, 100L))) {
    for (lt in c("equal", "spread")) {
      for (rh in c(0.30, 0.40)) {
        alt_id <- alt_id + 1L
        cells[[length(cells) + 1L]] <- list(
          cell_id = sprintf("1C_alt_p10_%d_%d_%s_r%d", bal[1], bal[2], lt, round(rh * 100)),
          block = "1C_alt", dgp = "1f", p = 10L, n1 = bal[1], n2 = bal[2],
          loadings = lt, rho_alt = rh, B = if (is_bench) 200L else 2000L, R = R_main,
          cs_specs = list(list(i = 1L, j = 2L, rho = rh)),
          g2_specs = list(list(i = 3L, j = 4L, rho = rh)),
          cs_pairs = "X1--X2", gs_pairs = "X3--X4",
          ref_methods = c("shuffled", "param_norefit"),
          allow_cu_list = FALSE, seed_base = 1400000L + alt_id * 10000L
        )
      }
    }
  }
}

# Patch CU model syntax cleanly in gen_1f_2grp when cell_id == "1C_cu_p10_250_250"
orig_gen_1f <- gen_1f_2grp
gen_1f_2grp <- function(n1, n2, p, loadings_type = "equal", cs_specs = list(), g2_specs = list(), seed = 1L) {
  out <- orig_gen_1f(n1, n2, p, loadings_type, cs_specs, g2_specs, seed)
  if (length(cs_specs) == 1L && cs_specs[[1]]$i == 1L && cs_specs[[1]]$j == 2L && abs(cs_specs[[1]]$rho - 0.35) < 1e-9) {
    out$model <- paste0(out$model, "\nX1 ~~ X2")
  }
  out
}

cat(sprintf("=== Phase 1 Calibration (%s, %d cells, workers=%d, bench=%s) ===\n",
            run_block, length(cells), n_cores, as.character(is_bench)))
t_all <- Sys.time()
results <- lapply(cells, run_cell)

if (!is_bench && run_block == "all") {
  all_reps  <- do.call(rbind, lapply(results, `[[`, "reps"))
  all_pairs <- do.call(rbind, lapply(results, `[[`, "pairs"))
  write.csv(all_reps,  file.path(SIM_OUT_DIR, "v45_stage1_cal_reps.csv"), row.names = FALSE)
  write.csv(all_pairs, file.path(SIM_OUT_DIR, "v45_stage1_cal_pair_rates.csv"), row.names = FALSE)

  # Summary with Wilson CIs & MCSEs
  sum_df <- summarize_with_ci(all_reps, c("cell_id", "block", "dgp", "p", "n1", "n2", "loadings", "rho_alt", "B", "ref_method", "allow_cu", "arm"))
  # Add max/mean pair rejection rate from pair_rates
  pair_agg <- aggregate(cbind(bh_rate, e0_rate) ~ cell_id + ref_method + allow_cu + arm, all_pairs,
                        function(x) c(mean = mean(x), max = max(x)))
  pair_flat <- data.frame(
    cell_id = pair_agg$cell_id, ref_method = pair_agg$ref_method,
    allow_cu = pair_agg$allow_cu, arm = pair_agg$arm,
    pair_bh_mean = pair_agg$bh_rate[, "mean"], pair_bh_max = pair_agg$bh_rate[, "max"],
    pair_e0_mean = pair_agg$e0_rate[, "mean"], pair_e0_max = pair_agg$e0_rate[, "max"],
    stringsAsFactors = FALSE
  )
  sum_df <- merge(sum_df, pair_flat, by = c("cell_id", "ref_method", "allow_cu", "arm"), sort = FALSE)
  write.csv(sum_df, file.path(SIM_OUT_DIR, "v45_stage1_cal_summary.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(SIM_OUT_DIR, "v45_stage1_cal_session.txt"))
  cat(sprintf("Saved v45_stage1_cal_* outputs in %.1f s total.\n", as.numeric(difftime(Sys.time(), t_all, units = "secs"))))
} else if (!is_bench) {
  # Partial block save
  part_reps  <- do.call(rbind, lapply(results, `[[`, "reps"))
  part_pairs <- do.call(rbind, lapply(results, `[[`, "pairs"))
  write.csv(part_reps,  file.path(SIM_OUT_DIR, sprintf("v45_stage1_cal_%s_reps.csv", run_block)), row.names = FALSE)
  write.csv(part_pairs, file.path(SIM_OUT_DIR, sprintf("v45_stage1_cal_%s_pair_rates.csv", run_block)), row.names = FALSE)
  cat(sprintf("Saved partial block %s in %.1f s.\n", run_block, as.numeric(difftime(Sys.time(), t_all, units = "secs"))))
} else {
  part_reps <- do.call(rbind, lapply(results, `[[`, "reps"))
  print(aggregate(cbind(any_bh, any_E0, recall, fdr, runtime_sec) ~ block + ref_method + arm, part_reps, mean, na.action = na.pass))
  # Clean bench checkpoints so full mode never reads bench results!
  unlink(CKPT_DIR, recursive = TRUE)
}
