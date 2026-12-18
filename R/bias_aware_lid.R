#' Group-aware screening of local item dependence
#'
#' Centered group-aware pipeline for detecting local item dependence (LID) in
#' factor-model residual networks. Supports model-implied or mean centering,
#' within-group permutation or parametric reference distributions, pooled or
#' hybrid subgroup-max screening, matched \code{wTO} or \code{|Q3*|} screening
#' statistics, permutation heterogeneity testing (\code{wTO_dev}, \code{Q3_dev},
#' \code{Q3_signed_range}, or \code{Q3_weighted_z}), independent split-sample
#' confirmation (\code{inference = "split_sample"}) to eliminate post-selection
#' heterogeneity inflation, and partitioned edge reporting (\code{"unselected"},
#' \code{"qualified"}, \code{"het_not_detected"}, \code{"heterogeneous"}).
#'
#' @inheritParams cfa_residualize
#' @param group factor (or vector coercible to factor) of group memberships.
#' @param B number of permutation or parametric Monte Carlo replicates.
#' @param q Benjamini-Hochberg false discovery rate level.
#' @param tau minimum screening magnitude floor for qualification into \code{E0}.
#' @param floor retention proportion for the optional retention penalty.
#' @param seed RNG seed.
#' @param centering \code{"model"} (default) or \code{"mean"}.
#' @param null \code{"permutation"} (default) or \code{"parametric"}. Under
#'   \code{"parametric"}, \code{allow_correlated_theta = FALSE} simulates from
#'   a global local-independence null using diagonal uniquenesses, whereas
#'   \code{allow_correlated_theta = TRUE} simulates from a baseline-relative
#'   correlated-uniqueness null retaining the fitted off-diagonal residual
#'   covariances in \code{est$theta}.
#' @param heterogeneity_test logical; test each qualified pair in \code{E0} for
#'   between-group heterogeneity via group-label permutation with BH adjustment.
#' @param refit logical; re-estimate the measurement model in every parametric
#'   replicate.
#' @param direct_test logical; with \code{null = "parametric"}, test each final
#'   pair's direct residual correlation \code{|Q3*|} against the model-based
#'   reference with BH adjustment.
#' @param screen \code{"pooled"} (default) or \code{"hybrid"} (subgroup-max
#'   screening statistic \code{max(S_pooled, max_g S^(g))}).
#' @param stat \code{"wTO"} (default) or \code{"Q3"} (direct \code{|Q3*|}).
#' @param het_stat between-group heterogeneity contrast: \code{"wTO_dev"}
#'   (max subgroup wTO deviation from pooled wTO; default), \code{"Q3_dev"}
#'   (max subgroup \code{|Q3*|} deviation from pooled \code{|Q3*|}),
#'   \code{"Q3_signed_range"} (\code{max_g Q3* - min_g Q3*}), or
#'   \code{"Q3_weighted_z"} (inverse-variance weighted Fisher-z contrast on
#'   raw subgroup residual correlations; \code{"Q3_studentized"} is retained as
#'   a deprecated alias).
#' @param penalty \code{"none"} (default for \code{group_aware_lid}) or
#'   \code{"retention"} (default for \code{bias_aware_lid}).
#' @param use_nearPD \code{"if_needed"} (default; bypasses \code{Matrix::nearPD}
#'   on complete-data PSD matrices), \code{"always"}, or \code{"never"}.
#' @param inference \code{"in_sample"} (default; Stage-1 and Stage-2 on the same
#'   data, exploratory when \code{screen = "hybrid"}) or \code{"split_sample"}
#'   (stratified within-group split into discovery and independent confirmation
#'   samples for valid confirmatory post-selection heterogeneity inference).
#' @param split_frac proportion of each group assigned to the Stage-1 discovery
#'   sample when \code{inference = "split_sample"} (default \code{0.5}).
#' @param split_seed RNG seed for stratified sample splitting (default \code{seed + 13L}).
#' @param allow_correlated_theta logical; if \code{TRUE}, retain full symmetric
#'   \code{est$theta} (including prespecified error covariances) both in
#'   \code{\link{model_baseline}} and in parametric Stage-1 simulation
#'   (\code{null = "parametric"}), yielding a baseline-relative
#'   correlated-uniqueness null rather than a global local-independence null
#'   (default \code{FALSE}).
#' @param split_indices optional named list \code{list(discovery = ..., confirmation = ...)}
#'   of disjoint row indices to reuse an exact precomputed split when
#'   \code{inference = "split_sample"} (default \code{NULL}, which draws a new
#'   within-group stratified 50/50 split).
#' @return object of class \code{biasaware_lid}.
#' @export
group_aware_lid <- function(data, group, model = NULL, B = 1000, q = .05,
                            tau = .10, floor = .90, seed = 42,
                            centering = c("model", "mean"),
                            null = c("permutation", "parametric"),
                            heterogeneity_test = FALSE, refit = FALSE,
                            direct_test = FALSE,
                            screen = c("pooled", "hybrid"),
                            stat = c("wTO", "Q3"),
                            het_stat = c("wTO_dev", "Q3_dev", "Q3_signed_range",
                                         "Q3_weighted_z", "Q3_studentized"),
                            penalty = c("none", "retention"),
                            use_nearPD = c("if_needed", "always", "never"),
                            inference = c("in_sample", "split_sample"),
                            split_frac = 0.5,
                            split_seed = seed + 13L,
                            allow_correlated_theta = FALSE,
                            split_indices = NULL) {
  centering <- match.arg(centering)
  null <- match.arg(null)
  screen <- match.arg(screen)
  stat <- match.arg(stat)
  het_stat <- match.arg(het_stat)
  if (identical(het_stat, "Q3_studentized")) het_stat <- "Q3_weighted_z"
  penalty <- match.arg(penalty)
  use_nearPD <- match.arg(use_nearPD)
  inference <- match.arg(inference)

  X <- as.matrix(data)
  items <- colnames(X)
  group <- factor(group)
  .check_order(items, items)
  stopifnot(!anyNA(group), length(group) == nrow(X), nlevels(group) >= 2)

  p <- ncol(X)
  m_pairs <- p * (p - 1L) / 2L
  if (m_pairs > 0L && (1 / (B + 1)) > (q / m_pairs)) {
    warning(sprintf(
      "Insufficient Monte Carlo/permutation resolution for BH rank-1 threshold: 1/(B+1) = %.5f > q/m = %.5f (p = %d, m = %d, B = %d, q = %.3f). Increase B to at least %d.",
      1 / (B + 1), q / m_pairs, p, m_pairs, B, q, ceiling(m_pairs / q)
    ))
  }

  gidx_full <- split(seq_len(nrow(X)), group)
  if (identical(inference, "split_sample")) {
    if (!is.null(split_indices)) {
      if (!is.list(split_indices) || is.null(split_indices$discovery) || is.null(split_indices$confirmation)) {
        stop("'split_indices' must be a list with 'discovery' and 'confirmation' integer vectors")
      }
      D_idx <- sort(as.integer(split_indices$discovery))
      C_idx <- sort(as.integer(split_indices$confirmation))
      if (anyNA(D_idx) || anyNA(C_idx) ||
          length(intersect(D_idx, C_idx)) > 0L ||
          any(c(D_idx, C_idx) < 1L) || any(c(D_idx, C_idx) > nrow(X))) {
        stop("'split_indices$discovery' and '$confirmation' must be valid disjoint row indices")
      }
      if (nlevels(droplevels(group[D_idx])) < 2L || nlevels(droplevels(group[C_idx])) < 2L) {
        stop("Both 'discovery' and 'confirmation' splits must contain at least 2 groups")
      }
      split_indices <- list(discovery = D_idx, confirmation = C_idx)
    } else {
      if (!is.numeric(split_frac) || length(split_frac) != 1L ||
          split_frac <= 0.1 || split_frac >= 0.9) {
        stop("'split_frac' must be strictly between 0.1 and 0.9")
      }
      set.seed(split_seed)
      D_idx <- integer(0)
      C_idx <- integer(0)
      for (ix in gidx_full) {
        ng <- length(ix)
        nd <- floor(split_frac * ng)
        nc <- ng - nd
        if (nd < 15L || nc < 15L) {
          stop(sprintf(
            "Group size (%d) is too small for split_sample with split_frac = %.2f (requires >= 15 per split).",
            ng, split_frac
          ))
        }
        perm_ix <- .safe_sample(ix, ng, replace = FALSE)
        D_idx <- c(D_idx, perm_ix[seq_len(nd)])
        C_idx <- c(C_idx, perm_ix[(nd + 1L):ng])
      }
      D_idx <- sort(D_idx)
      C_idx <- sort(C_idx)
      split_indices <- list(discovery = D_idx, confirmation = C_idx)
    }
    X_disc <- X[D_idx, , drop = FALSE]
    g_disc <- droplevels(group[D_idx])
    X_conf <- X[C_idx, , drop = FALSE]
    g_conf <- droplevels(group[C_idx])
  } else {
    split_indices <- NULL
    X_disc <- X
    g_disc <- group
    X_conf <- NULL
    g_conf <- NULL
  }

  # Stage 1: Discovery / Screening
  rz <- cfa_residualize(X_disc, model)
  Xres <- rz$residuals
  base <- if (centering == "model") {
    model_baseline(rz$fit, items, allow_correlated_theta = allow_correlated_theta)
  } else NULL
  obs <- .centered_W(Xres, base, use_nearPD = use_nearPD)
  S_obs <- if (stat == "wTO") obs$W else obs$A

  gidx <- split(seq_len(nrow(X_disc)), g_disc)
  cwg <- lapply(gidx, function(ix) {
    .centered_W(Xres[ix, , drop = FALSE], base, use_nearPD = use_nearPD)
  })
  Sg <- lapply(cwg, `[[`, if (stat == "wTO") "W" else "A")
  Qg <- lapply(cwg, `[[`, "Q")

  T_obs <- if (screen == "hybrid") {
    Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(S_obs), Sg))
  } else {
    S_obs
  }

  pQ <- NULL
  if (null == "permutation") {
    pv <- .permute_pvalues(Xres, g_disc, T_obs, B, seed,
                           screen = screen, stat = stat, use_nearPD = use_nearPD)
  } else {
    pr <- .parametric_pvalues(
      rz$fit, nrow(X_disc), T_obs, B, seed, base, refit = refit,
      model = if (is.null(model)) paste0("F1 =~ ", paste(items, collapse = " + ")) else model,
      Q_obs = if (direct_test) obs$Q else NULL,
      items = items, groups = g_disc,
      screen = screen, stat = stat, use_nearPD = use_nearPD,
      allow_correlated_theta = allow_correlated_theta
    )
    pv <- pr$pW
    pQ <- pr$pQ
  }

  ut <- upper.tri(T_obs)
  p_adj_vec <- rep(NA_real_, sum(ut))
  valid_ut <- !is.na(pv[ut])
  if (any(valid_ut)) {
    p_adj_vec[valid_ut] <- stats::p.adjust(pv[ut][valid_ut], method = "BH")
  }
  S <- .bh_select(pv, ut, q)
  E0 <- S & !is.na(T_obs) & (T_obs > tau)
  n_E0 <- sum(E0)

  P_disc <- .het_stat_from_cwg(cwg, Xres, gidx, S_obs, stat = stat, het_stat = het_stat,
                               W_obs = obs$W, A_obs = obs$A)

  if (penalty == "retention") {
    if (n_E0 > 0L && n_E0 < 10L) {
      warning(sprintf(
        "Retention penalty with small qualified set (|E0| = %d < 10): ceiling(floor * |E0|) leaves limited slack; consider penalty = 'none' with heterogeneity_test = TRUE.",
        n_E0
      ))
    }
    sel <- .beta_select(T_obs, P_disc, E0, tau, floor)
    final <- sel$final
    beta_star <- sel$beta
  } else {
    beta_star <- 0
    final <- E0
  }

  # Stage 2: Between-group heterogeneity inference (on confirmation split if split_sample)
  confirm_fit <- NULL
  if (identical(inference, "split_sample")) {
    rz_C <- cfa_residualize(X_conf, model)
    confirm_fit <- rz_C$fit
    Xres_C <- rz_C$residuals
    base_C <- if (centering == "model") {
      model_baseline(rz_C$fit, items, allow_correlated_theta = allow_correlated_theta)
    } else NULL
    obs_C <- .centered_W(Xres_C, base_C, use_nearPD = use_nearPD)
    S_obs_C <- if (stat == "wTO") obs_C$W else obs_C$A
    gidx_C <- split(seq_len(nrow(X_conf)), g_conf)
    cwg_C <- lapply(gidx_C, function(ix) {
      .centered_W(Xres_C[ix, , drop = FALSE], base_C, use_nearPD = use_nearPD)
    })
    Qg_het <- lapply(cwg_C, `[[`, "Q")
    P_het <- .het_stat_from_cwg(cwg_C, Xres_C, gidx_C, S_obs_C,
                                stat = stat, het_stat = het_stat,
                                W_obs = obs_C$W, A_obs = obs_C$A)
    Xres_stage2 <- Xres_C
    grp_stage2 <- g_conf
    base_stage2 <- base_C
    S_obs_stage2 <- S_obs_C
    W_obs_stage2 <- obs_C$W
    A_obs_stage2 <- obs_C$A
  } else {
    Qg_het <- Qg
    P_het <- P_disc
    Xres_stage2 <- Xres
    grp_stage2 <- g_disc
    base_stage2 <- base
    S_obs_stage2 <- S_obs
    W_obs_stage2 <- obs$W
    A_obs_stage2 <- obs$A
  }

  qmin <- Reduce(function(a, b) pmin(a, b, na.rm = TRUE), Qg_het)
  qmax <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), Qg_het)
  rev_ <- !is.na(qmin) & !is.na(qmax) & (qmin < 0) & (qmax > 0)

  het <- NULL
  het_mat <- matrix(FALSE, p, p)
  if (heterogeneity_test && n_E0 > 0L) {
    h <- .heterogeneity_pvalues(
      Xres_stage2, grp_stage2, S_obs_stage2, E0, base_stage2, B, seed + 7L,
      P0 = P_het, stat = stat, het_stat = het_stat,
      use_nearPD = use_nearPD, W_obs = W_obs_stage2, A_obs = A_obs_stage2
    )
    m <- nrow(h)
    ps <- sort(h$p_het)
    k <- which(ps <= seq_len(m) * q / m)
    h$het_BH <- h$p_het <= (if (length(k)) ps[max(k)] else 0)
    het_mat[cbind(h$i, h$j)] <- h$het_BH
    h$item_i <- items[h$i]
    h$item_j <- items[h$j]
    het <- h[, c("item_i", "item_j", "P", "p_het", "p_het_adj", "het_BH")]
  }

  partition <- rep("unselected", sum(ut))
  e0_ut <- E0[ut]
  if (any(e0_ut)) {
    if (heterogeneity_test) {
      partition[e0_ut] <- ifelse(het_mat[ut][e0_ut], "heterogeneous", "het_not_detected")
    } else {
      partition[e0_ut] <- "qualified"
    }
  }

  direct <- rep(NA, sum(ut))
  pdirect <- rep(NA_real_, sum(ut))
  if (direct_test && !is.null(pQ)) {
    pdirect <- pQ[ut]
    if (sum(final) > 0L) {
      f <- final[ut]
      pf <- pdirect[f]
      mf <- length(pf)
      ps_ <- sort(pf)
      k <- which(ps_ <= seq_len(mf) * q / mf)
      cut <- if (length(k)) ps_[max(k)] else 0
      direct <- f & (pdirect <= cut)
    } else {
      direct <- rep(FALSE, sum(ut))
    }
  }

  ij <- which(ut, arr.ind = TRUE)
  edges <- data.frame(
    item_i = items[ij[, 1]],
    item_j = items[ij[, 2]],
    wTO = obs$W[ij],
    Q3_star_signed = obs$Q[ij],
    screen_stat = T_obs[ij],
    p_value = pv[ij],
    p_adj = p_adj_vec,
    group_disparity = P_het[ij],
    BH = S[ut],
    E0 = E0[ut],
    final = final[ut],
    partition = partition,
    sign_reversal = rev_[ut],
    p_direct = pdirect,
    direct_BH = direct,
    stringsAsFactors = FALSE
  )

  het_exploratory <- isTRUE(heterogeneity_test && identical(inference, "in_sample") &&
                              identical(screen, "hybrid"))

  structure(list(
    edges = edges,
    beta_star = beta_star,
    n_bh = sum(S),
    n_E0 = n_E0,
    n_final = sum(final),
    removed = edges[edges$E0 & !edges$final, c("item_i", "item_j")],
    reversals_E0 = sum(rev_ & E0),
    reversals_final = sum(rev_ & final),
    heterogeneity = het,
    het_exploratory = het_exploratory,
    W = S_obs,
    P = P_het,
    W_groups = Sg,
    Q_pooled = obs$Q,
    Q_groups = Qg,
    T_screen = T_obs,
    wTO_pooled = obs$W,
    nearpd_used = obs$nearpd_used,
    nearpd_frob = obs$nearpd_frob,
    fit = rz$fit,
    confirm_fit = confirm_fit,
    split_indices = split_indices,
    settings = list(
      B = B, q = q, tau = tau, floor = floor, seed = seed,
      centering = centering, null = null,
      heterogeneity_test = heterogeneity_test,
      refit = refit, direct_test = direct_test,
      screen = screen, stat = stat, het_stat = het_stat,
      penalty = penalty, use_nearPD = use_nearPD,
      inference = inference, split_frac = split_frac, split_seed = split_seed,
      allow_correlated_theta = allow_correlated_theta,
      groups = table(group)
    )
  ), class = "biasaware_lid")
}

#' Bias-aware detection of group-specific local item dependence
#'
#' Backward-compatible wrapper around \code{\link{group_aware_lid}} that
#' defaults to \code{penalty = "retention"} to preserve legacy behavior.
#'
#' @inheritParams group_aware_lid
#' @return object of class \code{biasaware_lid}.
#' @export
bias_aware_lid <- function(data, group, model = NULL, B = 1000, q = .05,
                           tau = .10, floor = .90, seed = 42,
                           centering = c("model", "mean"),
                           null = c("permutation", "parametric"),
                           heterogeneity_test = FALSE, refit = FALSE,
                           direct_test = FALSE,
                           screen = c("pooled", "hybrid"),
                           stat = c("wTO", "Q3"),
                           het_stat = c("wTO_dev", "Q3_dev", "Q3_signed_range",
                                        "Q3_weighted_z", "Q3_studentized"),
                           penalty = c("retention", "none"),
                           use_nearPD = c("if_needed", "always", "never"),
                           inference = c("in_sample", "split_sample"),
                           split_frac = 0.5,
                           split_seed = seed + 13L,
                           allow_correlated_theta = FALSE,
                           split_indices = NULL) {
  penalty <- match.arg(penalty)
  group_aware_lid(
    data = data, group = group, model = model, B = B, q = q,
    tau = tau, floor = floor, seed = seed, centering = centering,
    null = null, heterogeneity_test = heterogeneity_test, refit = refit,
    direct_test = direct_test, screen = screen, stat = stat,
    het_stat = het_stat, penalty = penalty, use_nearPD = use_nearPD,
    inference = inference, split_frac = split_frac, split_seed = split_seed,
    allow_correlated_theta = allow_correlated_theta,
    split_indices = split_indices
  )
}
