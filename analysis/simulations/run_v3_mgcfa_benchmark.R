# Simulation Study v3 (Ext 4 Overhaul): Genuine MG-CFA Residual-Covariance Equality Benchmark
# Compares pooled, in-sample hybrid, and split-sample hybrid group_aware_lid (MLR and WLSMV/polychoric)
# against genuine MG-CFA H0: theta_{ij}^(1) = theta_{ij}^(2) = theta_{ij}^(3) tests (Wald across all 45
# pairs, plus exact Satorra-Bentler / scaled LRT and Wald on matched E0 and split-sample E0^(D) families).
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp(file.path(script_dir, "fast_polychoric.cpp"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
n_cores <- analysis_workers()

generate_benchmark_dgp <- function(dtype = c("continuous", "polytomous", "dichotomous"), seed = 1L) {
  dtype <- match.arg(dtype)
  set.seed(seed)
  p <- 10L; G <- 3L; sizes <- rep(300L, 3L)
  items <- paste0("X", seq_len(p))
  affected <- sample.int(G, 1L)
  lam <- rep(0.70, p); th <- 1 - lam^2
  cs_pairs_idx <- list(c(1L, 2L), c(3L, 4L))
  gs_pairs_idx <- list(c(5L, 6L), c(7L, 8L))
  dfl <- vector("list", G)
  for (g in seq_len(G)) {
    Psi <- diag(th)
    for (pr in cs_pairs_idx) Psi[pr[1], pr[2]] <- Psi[pr[2], pr[1]] <- 0.30 * th[pr[1]]
    if (g == affected) for (pr in gs_pairs_idx) Psi[pr[1], pr[2]] <- Psi[pr[2], pr[1]] <- 0.40 * th[pr[1]]
    ev <- eigen(Psi, symmetric = TRUE); stopifnot(min(ev$values) > 0)
    Ehalf <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors)
    E <- matrix(stats::rnorm(sizes[g] * p), sizes[g], p) %*% Ehalf
    Y <- as.data.frame(outer(stats::rnorm(sizes[g]), lam) + E)
    names(Y) <- items
    Y$group <- factor(paste0("G", g), levels = paste0("G", seq_len(G)))
    dfl[[g]] <- Y
  }
  dat <- do.call(rbind, dfl); rownames(dat) <- NULL
  if (dtype == "polytomous") for (it in items) dat[[it]] <- to_polytomous5(dat[[it]])
  if (dtype == "dichotomous") for (it in items) dat[[it]] <- to_dichotomous(dat[[it]])
  list(
    data = dat, items = items,
    cs_pairs = canon(items[c(1L, 3L)], items[c(2L, 4L)]),
    gs_pairs = canon(items[c(5L, 7L)], items[c(6L, 8L)])
  )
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

# Shared-loop MLR group_aware_lid runner
run_mlr_lid_arms <- function(X, grp, B = 2000L, q = 0.05, tau = 0.10, seed = 1L) {
  items <- colnames(X); p <- ncol(X)
  ut <- upper.tri(matrix(0, p, p)); ij <- which(ut, arr.ind = TRUE)
  pkeys <- canon(items[ij[, 1]], items[ij[, 2]])

  one_pass <- function(X_sub, g_sub, s_val, arms) {
    rz <- cfa_residualize(X_sub)
    Xres <- rz$residuals; base <- model_baseline(rz$fit, items)
    obs <- biasawareLID:::.centered_W(Xres, base)
    gidx <- split(seq_len(nrow(Xres)), g_sub)
    cwg <- lapply(gidx, function(ix) biasawareLID:::.centered_W(Xres[ix, , drop = FALSE], base))
    T_obs <- list(
      pooled_wTO = obs$W,
      pooled_Q3  = obs$A,
      hybrid_Q3  = Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(obs$A), lapply(cwg, `[[`, "A")))
    )
    cnt <- lapply(arms, function(z) matrix(0, p, p)); names(cnt) <- arms
    set.seed(s_val)
    for (b in seq_len(B)) {
      Xp <- Xres
      for (rows in gidx) for (j in seq_len(p)) Xp[rows, j] <- Xres[biasawareLID:::.safe_sample(rows), j]
      cwb <- biasawareLID:::.centered_W(Xp)
      if ("pooled_wTO" %in% arms) cnt$pooled_wTO <- cnt$pooled_wTO + (cwb$W >= T_obs$pooled_wTO)
      if ("pooled_Q3"  %in% arms) cnt$pooled_Q3  <- cnt$pooled_Q3  + (cwb$A >= T_obs$pooled_Q3)
      if ("hybrid_Q3" %in% arms) {
        Agb <- lapply(gidx, function(rows) biasawareLID:::.centered_W(Xp[rows, , drop = FALSE])$A)
        Tha <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(cwb$A), Agb))
        cnt$hybrid_Q3 <- cnt$hybrid_Q3 + (Tha >= T_obs$hybrid_Q3)
      }
    }
    sel <- list()
    for (nm in arms) {
      pv <- (1 + cnt[[nm]]) / (B + 1)
      S <- biasawareLID:::.bh_select(pv, ut, q)
      E0 <- S & !is.na(T_obs[[nm]]) & (T_obs[[nm]] > tau)
      sel[[nm]] <- list(S = S, E0 = E0)
    }
    list(Xres = Xres, base = base, obs = obs, cwg = cwg, gidx = gidx, grp = g_sub, sel = sel,
         conv = isTRUE(lavInspect(rz$fit, "converged")), adm = isTRUE(lavInspect(rz$fit, "post.check")))
  }

  het_pass <- function(st, E0_list, het_stats, s_val) {
    E0_u <- Reduce(`|`, E0_list)
    P0 <- list(); pm <- list()
    for (hs in het_stats) {
      P0[[hs]] <- biasawareLID:::.het_stat_from_cwg(st$cwg, st$Xres, st$gidx, het_stat = hs,
                                                     W_obs = st$obs$W, A_obs = st$obs$A)
      pm[[hs]] <- matrix(NA_real_, p, p)
    }
    if (any(E0_u & ut)) {
      idx <- which(E0_u & ut, arr.ind = TRUE)
      cnt <- lapply(het_stats, function(x) numeric(nrow(idx))); names(cnt) <- het_stats
      n <- nrow(st$Xres); set.seed(s_val)
      for (b in seq_len(B)) {
        gp <- st$grp[sample.int(n)]
        gb <- split(seq_len(n), gp)
        cwgb <- lapply(gb, function(ix) biasawareLID:::.centered_W(st$Xres[ix, , drop = FALSE], st$base))
        for (hs in het_stats) {
          Pb <- biasawareLID:::.het_stat_from_cwg(cwgb, st$Xres, gb, het_stat = hs,
                                                  W_obs = st$obs$W, A_obs = st$obs$A)
          cnt[[hs]] <- cnt[[hs]] + (Pb[idx] >= P0[[hs]][idx])
        }
      }
      for (hs in het_stats) pm[[hs]][idx] <- (1 + cnt[[hs]]) / (B + 1)
    }
    pm
  }

  s_in <- one_pass(X, grp, seed, c("pooled_wTO", "pooled_Q3", "hybrid_Q3"))
  h_in <- het_pass(s_in, lapply(s_in$sel, `[[`, "E0"), c("wTO_dev", "Q3_weighted_z"), seed + 7L)

  sp <- split_stratified(grp, 0.5, seed + 13L)
  s_disc <- one_pass(X[sp$D, , drop = FALSE], droplevels(grp[sp$D]), seed, "hybrid_Q3")
  rz_c <- cfa_residualize(X[sp$C, , drop = FALSE])
  ob_c <- biasawareLID:::.centered_W(rz_c$residuals, model_baseline(rz_c$fit, items))
  gc_ix <- split(seq_along(sp$C), droplevels(grp[sp$C]))
  cwgc <- lapply(gc_ix, function(ix) biasawareLID:::.centered_W(rz_c$residuals[ix, , drop = FALSE], model_baseline(rz_c$fit, items)))
  s_conf <- list(Xres = rz_c$residuals, base = model_baseline(rz_c$fit, items), obs = ob_c,
                 cwg = cwgc, gidx = gc_ix, grp = droplevels(grp[sp$C]),
                 conv = isTRUE(lavInspect(rz_c$fit, "converged")), adm = isTRUE(lavInspect(rz_c$fit, "post.check")))
  h_sp <- het_pass(s_conf, list(s_disc$sel$hybrid_Q3$E0), "Q3_weighted_z", seed + 7L)

  list(in_sample = s_in, het_in = h_in, sp = sp, s_disc = s_disc, s_conf = s_conf, het_sp = h_sp,
       items = items, ut = ut, ij = ij, pkeys = pkeys)
}

# Categorical WLSMV/polychoric runner (pooled in-sample + hybrid split-sample)
run_wlsmv_poly_lid_arms <- function(X_int, grp, K, sp, B = 2000L, q = 0.05, tau = 0.10, seed = 1L) {
  X_int <- as.matrix(X_int); storage.mode(X_int) <- "integer"
  if (min(X_int) == 0L) X_int <- X_int + 1L
  items <- colnames(X_int); p <- ncol(X_int)
  ut <- upper.tri(matrix(0, p, p)); ij <- which(ut, arr.ind = TRUE)
  pkeys <- canon(items[ij[, 1]], items[ij[, 2]])
  mod <- paste0("F1 =~ ", paste(items, collapse = " + "))

  prep_sample <- function(Xs, gs) {
    n <- nrow(Xs); gs <- droplevels(gs); gidx <- split(seq_len(n), gs)
    fit_w <- suppressWarnings(cfa(mod, data = as.data.frame(Xs), ordered = items, estimator = "WLSMV", std.lv = TRUE))
    est <- lavInspect(fit_w, "est"); L <- as.matrix(est$lambda)
    th_diag <- pmax(diag(as.matrix(est$theta)), 1e-8); Th <- diag(th_diag, p)
    Wb <- solve(t(L) %*% solve(Th) %*% L) %*% t(L) %*% solve(Th)
    M <- diag(p) - L %*% Wb; tM <- t(M)
    C0 <- stats::cov2cor(Th - L %*% solve(t(L) %*% solve(Th) %*% L) %*% t(L)); diag(C0) <- 0
    thr_list <- lapply(seq_len(p), function(j) {
      cp <- cumsum(tabulate(Xs[, j], nbins = K)[-K]) / n
      stats::qnorm(pmin(pmax(cp, 1e-6), 1 - 1e-6))
    })
    stat_R <- function(Rp) {
      Cv <- M %*% Rp %*% tM; Cv <- 0.5 * (Cv + t(Cv))
      d <- diag(Cv)
      if (any(!is.finite(d) | d <= 1e-10)) { Cv <- as.matrix(Matrix::nearPD(Cv, corr = FALSE)$mat); d <- diag(Cv) }
      inv_sd <- 1 / sqrt(d)
      Cr <- Cv * outer(inv_sd, inv_sd); diag(Cr) <- 1
      Q <- Cr - C0; diag(Q) <- 0; A <- abs(Q); diag(A) <- 0
      list(A = A, Q = Q, C = Cr)
    }
    obs <- stat_R(fast_polychoric(Xs, K))
    cwg <- lapply(gidx, function(ix) stat_R(fast_polychoric(Xs[ix, , drop = FALSE], K)))
    list(Xs = Xs, gs = gs, gidx = gidx, n = n, L = L, th_diag = th_diag, thr_list = thr_list,
         stat_R = stat_R, obs = obs, cwg = cwg,
         conv = isTRUE(lavInspect(fit_w, "converged")), adm = isTRUE(lavInspect(fit_w, "post.check")))
  }

  weighted_z_mat <- function(cwg, n_vec) {
    G <- length(cwg)
    z_l <- lapply(seq_len(G), function(g) atanh(pmin(pmax(cwg[[g]]$C, -0.9999), 0.9999)))
    w_l <- lapply(n_vec, function(nn) max(1, nn - 3))
    w_sum <- sum(unlist(w_l))
    z_bar <- Reduce(`+`, Map(`*`, w_l, z_l)) / w_sum
    devs <- lapply(seq_len(G), function(g) {
      vd <- max((1 / w_l[[g]]) - (1 / w_sum), 1e-8)
      abs(z_l[[g]] - z_bar) / sqrt(vd)
    })
    P <- Reduce(pmax, devs); diag(P) <- 0; P
  }

  # Pooled in-sample on full Xs
  st_full <- prep_sample(X_int, grp)
  set.seed(seed)
  cnt_p <- matrix(0, p, p); Xb <- matrix(1L, st_full$n, p)
  lam_v <- as.numeric(st_full$L); th_h <- sqrt(st_full$th_diag)
  for (b in seq_len(B)) {
    Yb <- outer(stats::rnorm(st_full$n), lam_v) + sweep(matrix(stats::rnorm(st_full$n * p), st_full$n, p), 2, th_h, `*`)
    for (j in seq_len(p)) Xb[, j] <- findInterval(Yb[, j], st_full$thr_list[[j]]) + 1L
    cnt_p <- cnt_p + (st_full$stat_R(fast_polychoric(Xb, K))$A >= st_full$obs$A)
  }
  pv_p <- (1 + cnt_p) / (B + 1)
  E0_pool <- biasawareLID:::.bh_select(pv_p, ut, q) & (st_full$obs$A > tau)
  phet_pool <- matrix(NA_real_, p, p)
  if (any(E0_pool & ut)) {
    idx <- which(E0_pool & ut, arr.ind = TRUE)
    P0 <- weighted_z_mat(st_full$cwg, vapply(st_full$gidx, length, integer(1)))
    cnt_h <- numeric(nrow(idx)); set.seed(seed + 7L)
    for (b in seq_len(B)) {
      gb <- split(seq_len(st_full$n), st_full$gs[sample.int(st_full$n)])
      cwgb <- lapply(gb, function(ix) st_full$stat_R(fast_polychoric(st_full$Xs[ix, , drop = FALSE], K)))
      Pb <- weighted_z_mat(cwgb, vapply(gb, length, integer(1)))
      cnt_h <- cnt_h + (Pb[idx] >= P0[idx])
    }
    phet_pool[idx] <- (1 + cnt_h) / (B + 1)
  }

  # Hybrid split-sample: Discovery on D, Confirmation on C
  st_D <- prep_sample(X_int[sp$D, , drop = FALSE], grp[sp$D])
  T_hyb_D <- Reduce(pmax, c(list(st_D$obs$A), lapply(st_D$cwg, `[[`, "A")))
  set.seed(seed)
  cnt_d <- matrix(0, p, p); Xbd <- matrix(1L, st_D$n, p)
  lam_d <- as.numeric(st_D$L); th_hd <- sqrt(st_D$th_diag)
  for (b in seq_len(B)) {
    Yb <- outer(stats::rnorm(st_D$n), lam_d) + sweep(matrix(stats::rnorm(st_D$n * p), st_D$n, p), 2, th_hd, `*`)
    for (j in seq_len(p)) Xbd[, j] <- findInterval(Yb[, j], st_D$thr_list[[j]]) + 1L
    cwb <- st_D$stat_R(fast_polychoric(Xbd, K))
    cwgb <- lapply(st_D$gidx, function(ix) st_D$stat_R(fast_polychoric(Xbd[ix, , drop = FALSE], K)))
    Th <- Reduce(pmax, c(list(cwb$A), lapply(cwgb, `[[`, "A")))
    cnt_d <- cnt_d + (Th >= T_hyb_D)
  }
  pv_d <- (1 + cnt_d) / (B + 1)
  E0_D <- biasawareLID:::.bh_select(pv_d, ut, q) & (T_hyb_D > tau)

  st_C <- prep_sample(X_int[sp$C, , drop = FALSE], grp[sp$C])
  phet_sp <- matrix(NA_real_, p, p)
  if (any(E0_D & ut)) {
    idx <- which(E0_D & ut, arr.ind = TRUE)
    P0c <- weighted_z_mat(st_C$cwg, vapply(st_C$gidx, length, integer(1)))
    cnt_hc <- numeric(nrow(idx)); set.seed(seed + 7L)
    for (b in seq_len(B)) {
      gb <- split(seq_len(st_C$n), st_C$gs[sample.int(st_C$n)])
      cwgb <- lapply(gb, function(ix) st_C$stat_R(fast_polychoric(st_C$Xs[ix, , drop = FALSE], K)))
      Pb <- weighted_z_mat(cwgb, vapply(gb, length, integer(1)))
      cnt_hc <- cnt_hc + (Pb[idx] >= P0c[idx])
    }
    phet_sp[idx] <- (1 + cnt_hc) / (B + 1)
  }

  list(E0_pool = E0_pool, phet_pool = phet_pool, conv_full = st_full$conv, adm_full = st_full$adm,
       E0_D = E0_D, phet_sp = phet_sp, conv_sp = st_D$conv && st_C$conv, adm_sp = st_D$adm && st_C$adm)
}

# Genuine MG-CFA H0: theta_{ij}^(1) = theta_{ij}^(2) = theta_{ij}^(3) comparator
run_genuine_mgcfa <- function(dat, items, ord = FALSE, slot_reuse = TRUE,
                              e0_in_mask = NULL, sp = NULL, e0_disc_mask = NULL,
                              check_all45_lrt = FALSE) {
  p <- length(items)
  ut <- upper.tri(matrix(0, p, p)); ij <- which(ut, arr.ind = TRUE)
  m_pairs <- nrow(ij)
  f_mod <- paste0("F1 =~ ", paste(items, collapse = " + "))

  fit_pair <- function(dat_use, fit_base, i1, i2, do_lrt = FALSE) {
    m1 <- paste0(f_mod, "\n", i1, " ~~ c(e1,e2,e3)*", i2)
    m0 <- paste0(m1, "\ne1 == e2\ne2 == e3")
    if (!ord) {
      f1 <- tryCatch(suppressWarnings(
        cfa(m1, slotData = fit_base@Data, slotSampleStats = fit_base@SampleStats,
            group.equal = "loadings", estimator = "MLR", std.lv = TRUE,
            baseline = FALSE, h1 = FALSE, test = if (do_lrt) "satorra.bentler" else "none")
      ), error = function(e) NULL)
    } else {
      f1 <- tryCatch(suppressWarnings(
        cfa(m1, data = dat_use, group = "group", ordered = items,
            group.equal = c("thresholds", "loadings"), estimator = "WLSMV",
            parameterization = "theta", std.lv = TRUE, baseline = FALSE, h1 = FALSE)
      ), error = function(e) NULL)
    }
    conv1 <- !is.null(f1) && isTRUE(lavInspect(f1, "converged"))
    adm1  <- conv1 && isTRUE(tryCatch(lavInspect(f1, "post.check"), error = function(e) FALSE))
    pw <- if (conv1) tryCatch(lavTestWald(f1, constraints = "e1 == e2\ne2 == e3")$p.value, error = function(e) NA_real_) else NA_real_
    pl <- NA_real_
    if (do_lrt) {
      if (!ord) {
        f0 <- tryCatch(suppressWarnings(
          cfa(m0, slotData = fit_base@Data, slotSampleStats = fit_base@SampleStats,
              group.equal = "loadings", estimator = "MLR", std.lv = TRUE,
              baseline = FALSE, h1 = FALSE, test = "satorra.bentler")
        ), error = function(e) NULL)
      } else {
        f0 <- tryCatch(suppressWarnings(
          cfa(m0, data = dat_use, group = "group", ordered = items,
              group.equal = c("thresholds", "loadings"), estimator = "WLSMV",
              parameterization = "theta", std.lv = TRUE, baseline = FALSE, h1 = FALSE)
        ), error = function(e) NULL)
      }
      conv0 <- !is.null(f0) && isTRUE(lavInspect(f0, "converged"))
      if (conv0 && conv1) {
        pl <- tryCatch(suppressWarnings(lavTestLRT(f0, f1)[2, "Pr(>Chisq)"]), error = function(e) NA_real_)
      }
    }
    list(p_wald = pw, p_lrt = pl, conv = conv1, adm = adm1)
  }

  fit_base <- if (!ord) {
    suppressWarnings(cfa(f_mod, data = dat, group = "group", group.equal = "loadings",
                         estimator = "MLR", std.lv = TRUE, baseline = FALSE, h1 = FALSE))
  } else NULL

  e0_in_ut <- if (!is.null(e0_in_mask)) e0_in_mask[ut] else rep(FALSE, m_pairs)
  pw_all <- rep(NA_real_, m_pairs); pl_in <- rep(NA_real_, m_pairs); pl_all <- rep(NA_real_, m_pairs)
  conv_v <- logical(m_pairs); adm_v <- logical(m_pairs)
  for (k in seq_len(m_pairs)) {
    i1 <- items[ij[k, 1]]; i2 <- items[ij[k, 2]]
    want_lrt <- check_all45_lrt || e0_in_ut[k]
    r <- fit_pair(dat, fit_base, i1, i2, do_lrt = want_lrt)
    pw_all[k] <- r$p_wald; pl_in[k] <- r$p_lrt; pl_all[k] <- r$p_lrt
    conv_v[k] <- r$conv; adm_v[k] <- r$adm
  }

  # Split-sample confirmation MG-CFA on C across E0_disc
  pl_sp <- rep(NA_real_, m_pairs); pw_sp <- rep(NA_real_, m_pairs)
  conv_sp <- NA; adm_sp <- NA
  if (!is.null(sp) && !is.null(e0_disc_mask)) {
    e0d_ut <- e0_disc_mask[ut]
    if (any(e0d_ut)) {
      datC <- dat[sp$C, , drop = FALSE]; rownames(datC) <- NULL
      fb_C <- if (!ord) {
        suppressWarnings(cfa(f_mod, data = datC, group = "group", group.equal = "loadings",
                             estimator = "MLR", std.lv = TRUE, baseline = FALSE, h1 = FALSE))
      } else NULL
      cv <- logical(0); av <- logical(0)
      for (k in which(e0d_ut)) {
        i1 <- items[ij[k, 1]]; i2 <- items[ij[k, 2]]
        r <- fit_pair(datC, fb_C, i1, i2, do_lrt = TRUE)
        pw_sp[k] <- r$p_wald; pl_sp[k] <- r$p_lrt
        cv <- c(cv, r$conv); av <- c(av, r$adm)
      }
      conv_sp <- all(cv); adm_sp <- all(av)
    } else { conv_sp <- TRUE; adm_sp <- TRUE }
  }

  list(pw_all = pw_all, pl_in = pl_in, pl_all = pl_all,
       conv_all_rate = mean(conv_v), adm_all_rate = mean(adm_v),
       pw_sp = pw_sp, pl_sp = pl_sp, conv_sp = conv_sp, adm_sp = adm_sp)
}

score_het_vector <- function(flag_vec, pkeys, cs_pairs, gs_pairs, conv_rate = 1, adm_rate = 1,
                             method_label, dtype, rep_id) {
  true_pairs <- c(cs_pairs, gs_pairs)
  m_pairs <- length(pkeys)
  n_non_gs <- m_pairs - length(gs_pairs)
  flag_vec[is.na(flag_vec)] <- FALSE
  tp_gs <- sum(flag_vec & (pkeys %in% gs_pairs))
  fp_cs <- sum(flag_vec & (pkeys %in% cs_pairs))
  fp_np <- sum(flag_vec & !(pkeys %in% true_pairs))
  fp_tot <- fp_cs + fp_np
  tot <- tp_gs + fp_tot
  data.frame(
    rep = rep_id, dtype = dtype, method = method_label,
    het_overall_gs = tp_gs / length(gs_pairs),
    het_specificity = 1 - (fp_tot / n_non_gs),
    het_fdr = if (tot > 0L) fp_tot / tot else 0,
    het_false_any = fp_tot > 0L,
    het_precision = if (tot > 0L) tp_gs / tot else NA_real_,
    het_false_cs_rate = fp_cs / length(cs_pairs),
    conv_rate = conv_rate,
    adm_rate = adm_rate,
    stringsAsFactors = FALSE
  )
}

bh_flag <- function(pvec, mask = NULL, q = 0.05) {
  out <- rep(FALSE, length(pvec))
  idx <- if (is.null(mask)) which(!is.na(pvec)) else which(mask & !is.na(pvec))
  if (!length(idx)) return(out)
  pv <- pvec[idx]; ps <- sort(pv); m <- length(ps)
  k <- which(ps <= seq_len(m) * q / m)
  cut <- if (length(k)) ps[max(k)] else 0
  out[idx] <- pv <= cut
  out
}

run_one_rep <- function(dtype, r, B = 2000L) {
  s_base <- switch(dtype, continuous = 810000L, polytomous = 820000L, dichotomous = 830000L)
  d <- generate_benchmark_dgp(dtype, seed = s_base + r)
  mlr <- run_mlr_lid_arms(d$data[, d$items], d$data$group, B = B, seed = s_base + 50000L + r)
  ut <- mlr$ut; pk <- mlr$pkeys; cs <- d$cs_pairs; gs <- d$gs_pairs
  rows <- list()

  add_lid <- function(lbl, e0_mat, pmat, cv, ad) {
    ph <- rep(NA_real_, sum(ut))
    e0_ut <- e0_mat[ut]
    if (any(e0_ut)) ph[e0_ut] <- pmat[ut][e0_ut]
    rows[[length(rows) + 1L]] <<- score_het_vector(
      bh_flag(ph, e0_ut), pk, cs, gs, as.numeric(cv), as.numeric(ad), lbl, dtype, r
    )
  }
  add_lid("mlr_pooled_Q3_wz",          mlr$in_sample$sel$pooled_Q3$E0,  mlr$het_in$Q3_weighted_z,
          mlr$in_sample$conv, mlr$in_sample$adm)
  add_lid("mlr_pooled_wTO_wTOdev",     mlr$in_sample$sel$pooled_wTO$E0, mlr$het_in$wTO_dev,
          mlr$in_sample$conv, mlr$in_sample$adm)
  add_lid("mlr_hybrid_insample_Q3_wz", mlr$in_sample$sel$hybrid_Q3$E0,  mlr$het_in$Q3_weighted_z,
          mlr$in_sample$conv, mlr$in_sample$adm)
  add_lid("mlr_hybrid_split_Q3_wz",    mlr$s_disc$sel$hybrid_Q3$E0,     mlr$het_sp$Q3_weighted_z,
          mlr$s_disc$conv && mlr$s_conf$conv, mlr$s_disc$adm && mlr$s_conf$adm)

  check_lrt_all <- (r <= 20L) && (dtype %in% c("continuous", "dichotomous"))

  if (dtype %in% c("continuous", "polytomous")) {
    mg_mlr <- run_genuine_mgcfa(
      d$data, d$items, ord = FALSE,
      e0_in_mask = mlr$in_sample$sel$hybrid_Q3$E0,
      sp = mlr$sp, e0_disc_mask = mlr$s_disc$sel$hybrid_Q3$E0,
      check_all45_lrt = check_lrt_all
    )
    rows[[length(rows) + 1L]] <- score_het_vector(
      bh_flag(mg_mlr$pw_all), pk, cs, gs, mg_mlr$conv_all_rate, mg_mlr$adm_all_rate,
      "mgcfa_mlr_all45_wald_bh", dtype, r
    )
    rows[[length(rows) + 1L]] <- score_het_vector(
      bh_flag(mg_mlr$pw_all, mlr$in_sample$sel$hybrid_Q3$E0[ut]), pk, cs, gs,
      mg_mlr$conv_all_rate, mg_mlr$adm_all_rate, "mgcfa_mlr_matchedE0_in_wald_bh", dtype, r
    )
    rows[[length(rows) + 1L]] <- score_het_vector(
      bh_flag(mg_mlr$pl_in, mlr$in_sample$sel$hybrid_Q3$E0[ut]), pk, cs, gs,
      mg_mlr$conv_all_rate, mg_mlr$adm_all_rate, "mgcfa_mlr_matchedE0_in_lrt_bh", dtype, r
    )
    rows[[length(rows) + 1L]] <- score_het_vector(
      bh_flag(mg_mlr$pl_sp, mlr$s_disc$sel$hybrid_Q3$E0[ut]), pk, cs, gs,
      as.numeric(mg_mlr$conv_sp), as.numeric(mg_mlr$adm_sp), "mgcfa_mlr_matchedE0_split_lrt_bh", dtype, r
    )
  }

  lrt_chk_df <- NULL
  if (check_lrt_all && dtype == "continuous") {
    lrt_chk_df <- data.frame(rep = r, dtype = dtype, pair = pk, p_wald = mg_mlr$pw_all, p_lrt = mg_mlr$pl_all)
  }

  if (dtype %in% c("polytomous", "dichotomous")) {
    K <- if (dtype == "polytomous") 5L else 2L
    wl <- run_wlsmv_poly_lid_arms(d$data[, d$items], d$data$group, K = K, sp = mlr$sp, B = B, seed = s_base + 50000L + r)
    add_lid("wlsmv_poly_pooled_Q3_wz",       wl$E0_pool, wl$phet_pool, wl$conv_full, wl$adm_full)
    add_lid("wlsmv_poly_hybrid_split_Q3_wz", wl$E0_D,    wl$phet_sp,   wl$conv_sp,   wl$adm_sp)

    mg_w <- run_genuine_mgcfa(
      d$data, d$items, ord = TRUE,
      e0_in_mask = wl$E0_pool, sp = mlr$sp, e0_disc_mask = wl$E0_D,
      check_all45_lrt = check_lrt_all
    )
    rows[[length(rows) + 1L]] <- score_het_vector(
      bh_flag(mg_w$pw_all), pk, cs, gs, mg_w$conv_all_rate, mg_w$adm_all_rate,
      "mgcfa_wlsmv_all45_wald_bh", dtype, r
    )
    rows[[length(rows) + 1L]] <- score_het_vector(
      bh_flag(mg_w$pl_sp, wl$E0_D[ut]), pk, cs, gs,
      as.numeric(mg_w$conv_sp), as.numeric(mg_w$adm_sp),
      "mgcfa_wlsmv_matchedE0_split_lrt_bh", dtype, r
    )
    if (check_lrt_all && dtype == "dichotomous") {
      lrt_chk_df <- data.frame(rep = r, dtype = dtype, pair = pk, p_wald = mg_w$pw_all, p_lrt = mg_w$pl_all)
    }
  }
  list(res = do.call(rbind, rows), lrt_chk = lrt_chk_df)
}

run_suite <- function(R_cont = 300L, R_poly = 200L, R_dich = 200L) {
  specs <- list(
    list(dtype = "continuous", R = R_cont),
    list(dtype = "polytomous", R = R_poly),
    list(dtype = "dichotomous", R = R_dich)
  )
  all_res <- list(); all_chk <- list()
  for (sp in specs) {
    t0 <- Sys.time()
    out_l <- parallel::mclapply(seq_len(sp$R), function(r) run_one_rep(sp$dtype, r), mc.cores = n_cores)
    el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    cat(sprintf("MG-CFA Ext4 [%s] R=%d finished in %.1f s\n", sp$dtype, sp$R, el))
    all_res[[sp$dtype]] <- do.call(rbind, lapply(out_l, `[[`, "res"))
    chks <- Filter(Negate(is.null), lapply(out_l, `[[`, "lrt_chk"))
    if (length(chks)) all_chk[[sp$dtype]] <- do.call(rbind, chks)
  }
  list(res = do.call(rbind, all_res), chk = do.call(rbind, all_chk))
}

if (is_bench) {
  cat("=== BENCHMARK MODE (R=5) ===\n")
  out <- run_suite(R_cont = 5L, R_poly = 5L, R_dich = 5L)
  print(aggregate(cbind(het_overall_gs, het_specificity, het_fdr, het_false_any, conv_rate) ~ dtype + method,
                  out$res, mean))
} else {
  cat("=== FULL MODE (R=300 cont, R=200 poly, R=200 dich) ===\n")
  out <- run_suite(R_cont = 300L, R_poly = 200L, R_dich = 200L)
  write.csv(out$res, file.path(SIM_OUT_DIR, "v3_mgcfa_benchmark_reps.csv"), row.names = FALSE)
  summ <- summarize_with_ci(out$res, c("dtype", "method"))
  write.csv(summ, file.path(SIM_OUT_DIR, "v3_mgcfa_benchmark_summary.csv"), row.names = FALSE)
  if (!is.null(out$chk) && nrow(out$chk) > 0L) {
    write.csv(out$chk, file.path(SIM_OUT_DIR, "v3_mgcfa_lrt_vs_wald_check.csv"), row.names = FALSE)
  }
  print(summ[, c("dtype", "method", "n_reps", "het_overall_gs_mean", "het_specificity_mean",
                 "het_fdr_mean", "het_false_any_mean", "het_precision_mean", "conv_rate_mean")])
}
