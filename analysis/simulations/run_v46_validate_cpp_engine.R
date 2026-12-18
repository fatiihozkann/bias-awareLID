#!/usr/bin/env Rscript
# Runnable Stage-1 C++ Engine Parity Driver (v4.6)
# Validates v45_stage1_engine.cpp against biasawareLID 0.4.2 using identical permutation/normal draws
# across p in {6, 10, 20, 30}, unbalanced groups (275/100), allow_correlated_theta in {FALSE, TRUE},
# both null = "permutation" and null = "parametric" (refit = FALSE), and all 4 arms.
# Note: Production C++ batches and R use distinct RNG streams, so parity feeds identical per-draw arrays
# to cpp_perm_one_draw_parity() / cpp_param_one_draw_parity() and biasawareLID:::.centered_W() / group_aware_lid().

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "sim_helpers_v4.R"))

suppressPackageStartupMessages(library(Rcpp))
Rcpp::sourceCpp(file.path(script_dir, "v45_stage1_engine.cpp"))

is_bench <- any(grepl("^--bench$", commandArgs(trailingOnly = TRUE)))
p_grid <- if (is_bench) c(6L, 10L) else c(6L, 10L, 20L, 30L)
B_val  <- if (is_bench) 30L else 137L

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
    stopifnot(all(is.finite(ev_th$values)), min(ev_th$values) > 1e-8)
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

rows <- list()
for (pv in p_grid) {
  for (cu in c(FALSE, TRUE)) {
    set.seed(11222L + pv)
    n <- 375L
    grp <- factor(rep(1:2, c(275L, 100L)))
    e <- matrix(stats::rnorm(n * pv), n, pv)
    e[, 2L] <- e[, 1L] * 0.45 + sqrt(1 - 0.45^2) * e[, 2L]
    e[, 4L] <- e[, 3L] * 0.60 + 0.80 * e[, 4L]
    X <- e + outer(stats::rnorm(n), seq(0.55, 1.10, length.out = pv))
    items <- paste0("X", seq_len(pv))
    colnames(X) <- items
    mod <- paste0("f =~ ", paste(items, collapse = " + "), if (cu) "\nX1 ~~ X2" else "")
    s <- 31827L + pv
    rz <- suppressWarnings(cfa_residualize(X, mod))
    bl <- model_baseline(rz$fit, items, allow_correlated_theta = cu)
    E <- rz$residuals
    gidx <- split(seq_len(n), grp)
    cw <- cpp_centered_W_parity(E, bl)
    sg <- lapply(gidx, function(ii) cpp_centered_W_parity(E[ii, , drop = FALSE], bl))
    tt <- list(
      pooled_wTO = cw$W,
      pooled_Q3  = cw$A,
      hybrid_wTO = Reduce(pmax, c(list(cw$W), lapply(sg, `[[`, "W"))),
      hybrid_Q3  = Reduce(pmax, c(list(cw$A), lapply(sg, `[[`, "A")))
    )
    pm <- extract_param_mats(rz$fit, items, allow_correlated_theta = cu)
    for (nu in c("permutation", "parametric")) {
      counts <- lapply(tt, function(x) x * 0)
      max_stat_diff <- 0
      set.seed(s)
      for (b in seq_len(B_val)) {
        if (nu == "permutation") {
          Xp <- E
          for (ii in gidx) for (j in seq_len(pv)) Xp[ii, j] <- E[sample(ii), j]
          val <- cpp_perm_one_draw_parity(Xp, gidx)
          base <- NULL
        } else {
          u <- matrix(stats::rnorm(n), n, 1L) %*% pm$tPhalf
          eps <- matrix(stats::rnorm(n * pv), n, pv) %*% pm$Th_half
          val <- cpp_param_one_draw_parity(u, eps, pm$tL, pm$tWb, pm$nu, bl, gidx)
          Y <- sweep(u %*% pm$tL + eps, 2, pm$nu, "+")
          qq <- qr.Q(qr(cbind(1, Y %*% pm$tWb)))
          Xp <- Y - qq %*% crossprod(qq, Y)
          base <- bl
        }
        r0 <- biasawareLID:::.centered_W(Xp, base)
        rg <- lapply(gidx, function(ii) biasawareLID:::.centered_W(Xp[ii, , drop = FALSE], base))
        ref <- list(
          r0$W, r0$A,
          Reduce(pmax, c(list(r0$W), lapply(rg, `[[`, "W"))),
          Reduce(pmax, c(list(r0$A), lapply(rg, `[[`, "A")))
        )
        for (k in 1:4) {
          max_stat_diff <- max(max_stat_diff, max(abs(ref[[k]] - val[[k]])))
          counts[[k]] <- counts[[k]] + (val[[k]] >= tt[[k]])
        }
      }
      for (arm_nm in names(tt)) {
        sp <- strsplit(arm_nm, "_", fixed = TRUE)[[1L]]
        r_pkg <- suppressWarnings(group_aware_lid(
          X, grp, model = mod, stat = sp[2L], screen = sp[1L], null = nu,
          allow_correlated_theta = cu, B = B_val, seed = s
        ))
        j_mat <- cbind(match(r_pkg$edges$item_i, items), match(r_pkg$edges$item_j, items))
        pv_cpp <- (1 + counts[[arm_nm]][j_mat]) / (B_val + 1)
        e0_cpp <- (stats::p.adjust(pv_cpp, "BH") <= 0.05) & (tt[[arm_nm]][j_mat] > 0.10)
        rows[[length(rows) + 1L]] <- data.frame(
          p = pv, allow_cu = cu, null = nu, arm = arm_nm,
          n_pairs = length(pv_cpp), B = B_val,
          max_stat_diff = max_stat_diff,
          max_p_diff = max(abs(pv_cpp - r_pkg$edges$p_value)),
          e0_mismatches = sum(e0_cpp != r_pkg$edges$E0),
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

out_df <- do.call(rbind, rows)
cat(sprintf("Validated %d engine configurations (%d total pair comparisons): max_stat_diff=%.3e, max_p_diff=%.3e, e0_mismatches=%d\n",
            nrow(out_df), sum(out_df$n_pairs), max(out_df$max_stat_diff), max(out_df$max_p_diff), sum(out_df$e0_mismatches)))
stopifnot(max(out_df$max_stat_diff) <= 1e-12, max(out_df$max_p_diff) == 0, sum(out_df$e0_mismatches) == 0L)
if (!is_bench) {
  write.csv(out_df, file.path(SIM_OUT_DIR, "v46_cpp_stage1_validation.csv"), row.names = FALSE)
}
