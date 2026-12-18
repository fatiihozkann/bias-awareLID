#' @keywords internal
.safe_sample <- function(x, size = length(x), replace = FALSE) {
  if (length(x) <= 1L) {
    if (length(x) == 0L) {
      if (size == 0L) return(x)
      stop("Cannot sample from an empty vector with positive size")
    }
    if (!replace && size > 1L) {
      stop("Cannot take a sample larger than the population when 'replace = FALSE'")
    }
    return(rep(x, size))
  }
  sample(x, size = size, replace = replace)
}

#' @keywords internal
.safe_chol <- function(M) {
  tryCatch(chol(M), error = function(e) {
    warning("Latent covariance matrix is not positive definite; flooring eigenvalues to 1e-8.")
    Ms <- 0.5 * (M + t(M))
    ev <- eigen(Ms, symmetric = TRUE)
    vals <- pmax(ev$values, 1e-8)
    sqrt(vals) * t(ev$vectors)
  })
}

#' @keywords internal
.centered_W <- function(M, baseline = NULL,
                        use_nearPD = c("if_needed", "always", "never")) {
  use_nearPD <- match.arg(use_nearPD)
  has_na <- anyNA(M)
  C <- if (has_na) {
    suppressWarnings(stats::cor(M, use = "pairwise.complete.obs"))
  } else {
    suppressWarnings(stats::cor(M))
  }
  nearpd_used <- FALSE
  nearpd_frob <- 0

  if (anyNA(C)) {
    if (use_nearPD == "always") {
      warning("Correlation matrix contains NA values; skipping Matrix::nearPD.")
    }
    if (is.null(baseline)) {
      cb <- mean(C[upper.tri(C)], na.rm = TRUE)
      if (is.nan(cb)) cb <- NA_real_
      Q <- C
      Q[upper.tri(Q)] <- Q[upper.tri(Q)] - cb
      Q[lower.tri(Q)] <- t(Q)[lower.tri(Q)]
    } else {
      .check_order(colnames(C), rownames(baseline))
      if (!identical(rownames(baseline), colnames(baseline))) {
        stop("Inconsistent baseline axes")
      }
      Q <- C - baseline[colnames(C), colnames(C), drop = FALSE]
    }
    diag(Q) <- 0
    A <- abs(Q)
    diag(A) <- 0
    if (all(is.na(A[upper.tri(A)]))) {
      W <- A
      diag(W) <- 0
      return(list(W = W, A = A, Q = Q, C = C,
                  nearpd_used = nearpd_used, nearpd_frob = nearpd_frob))
    }
    A0 <- A
    na_mask <- is.na(A0)
    A0[na_mask] <- 0
    k <- rowSums(A0)
    L <- A0 %*% A0
    W <- (L + A0) / (outer(k, k, pmin) + 1 - A0)
    W[na_mask] <- NA_real_
    diag(W) <- 0
    return(list(W = W, A = A, Q = Q, C = C,
                nearpd_used = nearpd_used, nearpd_frob = nearpd_frob))
  }

  do_npd <- switch(use_nearPD,
    always = TRUE,
    never = FALSE,
    if_needed = has_na
  )
  if (do_npd) {
    C_npd <- as.matrix(Matrix::nearPD(C, corr = TRUE)$mat)
    nearpd_used <- TRUE
    nearpd_frob <- sqrt(sum((C_npd - C)^2))
    C <- C_npd
  }

  if (is.null(baseline)) {
    cb <- mean(C[upper.tri(C)])
    Q <- C
    Q[upper.tri(Q)] <- Q[upper.tri(Q)] - cb
    Q[lower.tri(Q)] <- t(Q)[lower.tri(Q)]
  } else {
    .check_order(colnames(C), rownames(baseline))
    if (!identical(rownames(baseline), colnames(baseline))) {
      stop("Inconsistent baseline axes")
    }
    Q <- C - baseline[colnames(C), colnames(C), drop = FALSE]
  }
  diag(Q) <- 0
  A <- abs(Q)
  diag(A) <- 0
  k <- rowSums(A)
  L <- A %*% A
  W <- (L + A) / (outer(k, k, pmin) + 1 - A)
  diag(W) <- 0
  list(W = W, A = A, Q = Q, C = C,
       nearpd_used = nearpd_used, nearpd_frob = nearpd_frob)
}

#' Model-implied null baseline of residual correlations
#'
#' Analytically derived population correlation matrix of Bartlett-score residuals
#' under the fitted CFA model:
#' \code{cov2cor(Theta - Lambda (Lambda' Theta^-1 Lambda)^-1 Lambda')}.
#' By default (\code{allow_correlated_theta = FALSE}), diagonal uniquenesses
#' \code{diag(diag(Theta))} are used. Setting \code{allow_correlated_theta = TRUE}
#' retains off-diagonal residual covariances in \code{Theta} for correlated-uniqueness
#' sensitivity models.
#'
#' @param fit a fitted lavaan object.
#' @param items optional character vector of item names to align rows/columns.
#' @param allow_correlated_theta logical; if \code{TRUE}, retain full symmetric
#'   \code{est$theta} rather than taking only its diagonal.
#' @return \code{p x p} matrix with zero diagonal.
#' @export
model_baseline <- function(fit, items = NULL, allow_correlated_theta = FALSE) {
  est <- lavaan::lavInspect(fit, "est")
  L <- as.matrix(est$lambda)
  Th_raw <- as.matrix(est$theta)
  Th <- if (isTRUE(allow_correlated_theta)) {
    0.5 * (Th_raw + t(Th_raw))
  } else {
    diag(diag(Th_raw), nrow = nrow(Th_raw), ncol = ncol(Th_raw))
  }
  dimnames(Th) <- dimnames(Th_raw)
  Ti <- solve(Th)
  cov0 <- Th - L %*% solve(t(L) %*% Ti %*% L) %*% t(L)
  cov0 <- 0.5 * (cov0 + t(cov0))
  C0 <- stats::cov2cor(cov0)
  diag(C0) <- 0
  if (is.null(items)) return(C0)
  .check_order(items, rownames(C0))
  C0[items, items, drop = FALSE]
}

#' @keywords internal
.permute_pvalues <- function(Xres, groups, T_obs, B, seed,
                             screen = "pooled", stat = "wTO",
                             use_nearPD = "if_needed") {
  set.seed(seed)
  p <- ncol(Xres)
  cnt <- matrix(0, p, p)
  gidx <- split(seq_len(nrow(Xres)), groups)
  use_hybrid <- identical(screen, "hybrid")
  use_wto <- identical(stat, "wTO")
  for (b in seq_len(B)) {
    Xp <- Xres
    for (rows in gidx) {
      for (j in seq_len(p)) Xp[rows, j] <- Xres[.safe_sample(rows), j]
    }
    cwb <- .centered_W(Xp, use_nearPD = use_nearPD)
    Sb <- if (use_wto) cwb$W else cwb$A
    if (use_hybrid) {
      Sgb <- lapply(gidx, function(rows) {
        cwg <- .centered_W(Xp[rows, , drop = FALSE], use_nearPD = use_nearPD)
        if (use_wto) cwg$W else cwg$A
      })
      Tb <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(Sb), Sgb))
    } else {
      Tb <- Sb
    }
    cnt <- cnt + (Tb >= T_obs)
  }
  (1 + cnt) / (B + 1)
}

#' @keywords internal
.parametric_pvalues <- function(fit, n, T_obs, B, seed, baseline, refit = FALSE,
                                model = NULL, Q_obs = NULL, items = NULL,
                                groups = NULL, screen = "pooled", stat = "wTO",
                                use_nearPD = "if_needed",
                                allow_correlated_theta = FALSE) {
  set.seed(seed)
  est <- lavaan::lavInspect(fit, "est")
  L <- as.matrix(est$lambda)
  if (is.null(items)) items <- rownames(L)
  .check_order(items, rownames(L))
  ix <- match(items, rownames(L))
  L <- L[ix, , drop = FALSE]
  Th_raw <- as.matrix(est$theta)
  if (isTRUE(allow_correlated_theta)) {
    Th <- 0.5 * (Th_raw + t(Th_raw))
    dimnames(Th) <- dimnames(Th_raw)
    Th <- Th[ix, ix, drop = FALSE]
    ev_th <- eigen(Th, symmetric = TRUE)
    if (any(!is.finite(ev_th$values)) || min(ev_th$values) <= 1e-8) {
      stop("Residual covariance matrix 'theta' is not strictly positive definite for parametric correlated-uniqueness simulation.")
    }
    Th_half <- ev_th$vectors %*% diag(sqrt(ev_th$values), nrow = nrow(Th), ncol = ncol(Th)) %*% t(ev_th$vectors)
    Thalf_rep <- NULL
  } else {
    th_diag <- diag(Th_raw)
    if (any(!is.finite(th_diag) | th_diag <= 0)) {
      warning("Non-positive residual variance in theta; flooring to 1e-8.")
      th_diag <- pmax(th_diag, 1e-8)
    }
    Th <- diag(th_diag, nrow = length(th_diag), ncol = length(th_diag))
    dimnames(Th) <- list(rownames(Th_raw), rownames(Th_raw))
    Th <- Th[ix, ix, drop = FALSE]
    Thalf <- sqrt(diag(Th))
    Thalf_rep <- rep(Thalf, each = n)
    Th_half <- NULL
  }
  Ph <- as.matrix(est$psi)
  p <- nrow(L)
  m <- ncol(L)
  cntW <- matrix(0, p, p)
  cntQ <- matrix(0, p, p)
  Wb <- solve(t(L) %*% solve(Th) %*% L) %*% t(L) %*% solve(Th)
  Phalf <- t(.safe_chol(Ph))
  tPhalf <- t(Phalf)
  tL <- t(L)
  tWb <- t(Wb)
  nu <- if (is.null(est$nu)) rep(0, p) else as.numeric(est$nu)[ix]
  nu_rep <- rep(nu, each = n)
  use_hybrid <- identical(screen, "hybrid")
  use_wto <- identical(stat, "wTO")
  gidx <- if (use_hybrid) {
    if (is.null(groups)) stop("'groups' is required when screen = 'hybrid'")
    split(seq_len(n), groups)
  } else NULL

  for (b in seq_len(B)) {
    eta <- matrix(stats::rnorm(n * m), n, m) %*% tPhalf
    err <- if (isTRUE(allow_correlated_theta)) {
      matrix(stats::rnorm(n * p), n, p) %*% Th_half
    } else {
      matrix(stats::rnorm(n * p), n, p) * Thalf_rep
    }
    X <- eta %*% tL + err + nu_rep
    colnames(X) <- items
    if (refit) {
      fb <- tryCatch(
        lavaan::cfa(model, data = as.data.frame(X), estimator = "MLR", missing = "fiml"),
        error = function(e) NULL
      )
      if (is.null(fb) || !lavaan::lavInspect(fb, "converged")) {
        fs <- X %*% tWb
        bl <- baseline
      } else {
        fs <- lavaan::lavPredict(fb, method = "Bartlett")
        bl <- if (is.null(baseline)) NULL else model_baseline(fb, items, allow_correlated_theta = allow_correlated_theta)
      }
    } else {
      fs <- X %*% tWb
      bl <- baseline
    }
    qrobj <- qr(cbind(1, fs))
    Qmat <- qr.Q(qrobj)[, seq_len(qrobj$rank), drop = FALSE]
    E <- X - Qmat %*% crossprod(Qmat, X)
    colnames(E) <- items
    cw <- .centered_W(E, bl, use_nearPD = use_nearPD)
    Sb <- if (use_wto) cw$W else cw$A
    if (use_hybrid) {
      Sgb <- lapply(gidx, function(rows) {
        cwg <- .centered_W(E[rows, , drop = FALSE], bl, use_nearPD = use_nearPD)
        if (use_wto) cwg$W else cwg$A
      })
      Tb <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(Sb), Sgb))
    } else {
      Tb <- Sb
    }
    cntW <- cntW + (Tb >= T_obs)
    if (!is.null(Q_obs)) cntQ <- cntQ + (abs(cw$Q) >= abs(Q_obs))
  }
  list(pW = (1 + cntW) / (B + 1),
       pQ = if (is.null(Q_obs)) NULL else (1 + cntQ) / (B + 1))
}

#' @keywords internal
.bh_select <- function(pv, ut, q) {
  valid <- ut & !is.na(pv)
  pu <- pv[valid]
  m <- length(pu)
  if (m == 0L) return(matrix(FALSE, nrow(pv), ncol(pv)))
  ps <- sort(pu)
  crit <- seq_len(m) * q / m
  k <- which(ps <= crit)
  bh <- if (length(k)) ps[max(k)] else 0
  valid & (pv <= bh)
}

#' @keywords internal
.beta_select <- function(W, P, E0, tau, floor,
                         grid = c(0, .1, .25, .5, .75, 1, 1.25, 1.5, 2, 3, 5)) {
  nE0 <- sum(E0)
  if (nE0 == 0) return(list(beta = 0, final = E0))
  ret <- vapply(grid, function(b) sum(E0 & (pmax(0, W - b * P) > tau)), 0L)
  ok <- grid[ret >= ceiling(floor * nE0)]
  beta <- if (length(ok)) max(ok) else 0
  list(beta = beta, final = E0 & (pmax(0, W - beta * P) > tau))
}

#' @keywords internal
.het_stat_from_cwg <- function(cwg, Xres, gidx, S_obs = NULL,
                               stat = "wTO", het_stat = "wTO_dev",
                               W_obs = NULL, A_obs = NULL) {
  if (identical(het_stat, "wTO_dev")) {
    ref <- if (!is.null(W_obs)) W_obs else S_obs
    Sg <- lapply(cwg, `[[`, "W")
    P <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE),
                lapply(Sg, function(s) abs(s - ref)))
    diag(P) <- 0
    return(P)
  }
  if (identical(het_stat, "Q3_dev")) {
    ref <- if (!is.null(A_obs)) A_obs else S_obs
    Sg <- lapply(cwg, `[[`, "A")
    P <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE),
                lapply(Sg, function(s) abs(s - ref)))
    diag(P) <- 0
    return(P)
  }
  if (identical(het_stat, "Q3_signed_range")) {
    Qg <- lapply(cwg, `[[`, "Q")
    Qmax <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), Qg)
    Qmin <- Reduce(function(a, b) pmin(a, b, na.rm = TRUE), Qg)
    P <- Qmax - Qmin
    diag(P) <- 0
    return(P)
  }
  if (het_stat %in% c("Q3_weighted_z", "Q3_studentized")) {
    Cg <- lapply(cwg, `[[`, "C")
    ng_groups <- length(Cg)
    z_list <- vector("list", ng_groups)
    w_list <- vector("list", ng_groups)
    for (g in seq_len(ng_groups)) {
      cg <- Cg[[g]]
      c_clip <- pmin(pmax(cg, -0.9999), 0.9999)
      zg <- atanh(c_clip)
      obs_mat <- !is.na(Xres[gidx[[g]], , drop = FALSE])
      ng <- crossprod(obs_mat)
      wg <- pmax(1, ng - 3)
      wg[is.na(zg)] <- 0
      z_list[[g]] <- zg
      w_list[[g]] <- wg
    }
    w_sum <- Reduce(`+`, w_list)
    wz_sum <- Reduce(`+`, Map(function(w, z) {
      zz <- z
      zz[is.na(zz)] <- 0
      w * zz
    }, w_list, z_list))
    z_bar <- wz_sum / w_sum
    z_bar[w_sum == 0] <- NA_real_
    devs <- lapply(seq_len(ng_groups), function(g) {
      wg <- w_list[[g]]
      var_diff <- (1 / wg) - (1 / w_sum)
      var_diff[is.na(z_list[[g]]) | (wg <= 0) | (w_sum <= wg)] <- NA_real_
      var_diff <- pmax(var_diff, 1e-8)
      abs(z_list[[g]] - z_bar) / sqrt(var_diff)
    })
    P <- Reduce(function(a, b) pmax(a, b, na.rm = TRUE), devs)
    diag(P) <- 0
    return(P)
  }
  stop(sprintf("Unknown het_stat: %s", het_stat))
}

#' @keywords internal
.heterogeneity_pvalues <- function(Xres, groups, S_obs = NULL, E0, baseline, B, seed,
                                   P0 = NULL, stat = "wTO", het_stat = "wTO_dev",
                                   use_nearPD = "if_needed",
                                   W_obs = NULL, A_obs = NULL) {
  set.seed(seed)
  ref_mat <- if (!is.null(W_obs)) W_obs else S_obs
  ut <- upper.tri(ref_mat)
  idx <- which(E0 & ut, arr.ind = TRUE)
  if (!nrow(idx)) return(NULL)
  n <- nrow(Xres)
  obsP <- function(g) {
    gidx <- split(seq_len(n), g)
    cwg <- lapply(gidx, function(ix) {
      .centered_W(Xres[ix, , drop = FALSE], baseline, use_nearPD = use_nearPD)
    })
    .het_stat_from_cwg(cwg, Xres, gidx, S_obs, stat = stat, het_stat = het_stat,
                       W_obs = W_obs, A_obs = A_obs)
  }
  if (is.null(P0)) P0 <- obsP(groups)
  cnt <- numeric(nrow(idx))
  for (b in seq_len(B)) {
    Pb <- obsP(groups[sample.int(n)])
    cnt <- cnt + (Pb[idx] >= P0[idx])
  }
  p_het <- (1 + cnt) / (B + 1)
  data.frame(
    i = idx[, 1],
    j = idx[, 2],
    P = P0[idx],
    p_het = p_het,
    p_het_adj = stats::p.adjust(p_het, method = "BH"),
    stringsAsFactors = FALSE
  )
}

#' @keywords internal
.check_order <- function(items, fitted) {
  if (is.null(items) || is.null(fitted) || anyNA(items) || anyNA(fitted) ||
      any(!nzchar(items)) || anyDuplicated(items) || anyDuplicated(fitted) ||
      !setequal(items, fitted)) {
    stop("Expected unique matching data and model item names")
  }
  invisible(TRUE)
}
