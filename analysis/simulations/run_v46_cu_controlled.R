#!/usr/bin/env Rscript
# Phase 1 (v4.6): Unconfounded Controlled Correlated-Uniqueness (CU) Benchmark
# Fixes v4.5 confounding where param_li_legacy toggled both observed baseline (allow_correlated_theta)
# and simulation Theta diagonal. Separately logs:
#   - known_pair_bh (X1--X2 planted CU pair, rho = .35)
#   - any_other_bh (any of the 44 non-CU pairs)
#   - any_bh (any of 45 pairs)
# Conditions evaluated across R = 500 seeds (1320001..1320500, s_seed = 1820001..1820500, B = 2,000):
#   1. param_cu            : allow_cu_obs = TRUE,  allow_cu_sim = TRUE  (0.4.2 coherent CU null)
#   2. param_diag_mismatch : allow_cu_obs = TRUE,  allow_cu_sim = FALSE (0.4.1 diag-draw mismatch w/ fixed CU C0)
#   3. shuffled_cu         : allow_cu_obs = TRUE,  within-group column permutations
#   4. li_baseline_omitted : allow_cu_obs = FALSE, allow_cu_sim = FALSE (global LI baseline omitting X1~~X2)
# Also runs Part A (native 0.4.1 vs 0.4.2 subprocess on seeds 1320001..1320020) when a 0.4.1 library is available.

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
old_arg <- grep("^--old-lib=", cli_args, value = TRUE)
old_lib <- if (length(old_arg)) {
  sub("^--old-lib=", "", old_arg[1])
} else {
  cand <- Sys.getenv("BIASAWARE_OLD041_LIB", unset = "/tmp/v46_oldlib_041")
  if (dir.exists(cand)) cand else ""
}

n_cores <- analysis_workers()
R <- if (is_bench) 5L else 500L
B <- if (is_bench) 200L else 2000L
p <- 10L
items <- paste0("X", seq_len(p))
ut <- upper.tri(diag(p))
ij <- which(ut, arr.ind = TRUE)
pkeys <- canon(items[ij[, 1]], items[ij[, 2]])
known_idx <- which(pkeys == "X1--X2")
stopifnot(length(known_idx) == 1L)

gen_cu_1f <- function(n1 = 250L, n2 = 250L, rho_cu = 0.35, seed = 1L) {
  set.seed(seed)
  lam <- rep(0.70, p)
  th <- 1 - lam^2
  gen_one <- function(n) {
    Psi <- diag(th)
    Psi[1L, 2L] <- Psi[2L, 1L] <- rho_cu * sqrt(th[1L] * th[2L])
    ev <- eigen(Psi, symmetric = TRUE)
    Ehalf <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors)
    eta <- stats::rnorm(n)
    E <- matrix(stats::rnorm(n * p), n, p) %*% Ehalf
    outer(eta, lam) + E
  }
  X <- rbind(gen_one(n1), gen_one(n2))
  colnames(X) <- items
  grp <- factor(c(rep("G1", n1), rep("G2", n2)), levels = c("G1", "G2"))
  list(
    data = X,
    group = grp,
    model_cu = paste0("F1 =~ ", paste(items, collapse = " + "), "\nX1 ~~ X2"),
    model_li = paste0("F1 =~ ", paste(items, collapse = " + "))
  )
}

extract_param_mats <- function(fit, items_vec, allow_cu_sim = FALSE) {
  est <- lavaan::lavInspect(fit, "est")
  L <- as.matrix(est$lambda)
  biasawareLID:::.check_order(items_vec, rownames(L))
  ix <- match(items_vec, rownames(L))
  L <- L[ix, , drop = FALSE]
  Th_raw <- as.matrix(est$theta)
  if (isTRUE(allow_cu_sim)) {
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

# Part A: Native 0.4.1 vs 0.4.2 20-seed verification (when old 0.4.1 lib is installed)
if (!is_bench && nzchar(old_lib) && dir.exists(file.path(old_lib, "biasawareLID"))) {
  cat("=== Part A: Native 0.4.1 vs 0.4.2 CU Verification (20 seeds, pooled Q3, B=2000) ===\n")
  run_native_sub <- function(lib_path, pkg_label, R_sub = 20L) {
    tf <- tempfile(fileext = ".R")
    out_csv <- tempfile(fileext = ".csv")
    code <- c(
      sprintf('.libPaths(c("%s", .libPaths()))', normalizePath(lib_path, winslash = "/")),
      'suppressPackageStartupMessages({library(biasawareLID); library(lavaan)})',
      'p <- 10L; items <- paste0("X", seq_len(p))',
      'gen_cu <- function(seed) {',
      '  set.seed(seed); lam <- rep(0.70, p); th <- 1 - lam^2',
      '  g1 <- function(n) { Psi <- diag(th); Psi[1,2] <- Psi[2,1] <- 0.35*sqrt(th[1]*th[2]); ev <- eigen(Psi, TRUE); Eh <- ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors); outer(rnorm(n), lam) + matrix(rnorm(n*p), n, p) %*% Eh }',
      '  X <- rbind(g1(250L), g1(250L)); colnames(X) <- items',
      '  list(data = X, group = factor(c(rep("G1", 250L), rep("G2", 250L))), model = paste0("F1 =~ ", paste(items, collapse = " + "), "\\nX1 ~~ X2"))',
      '}',
      sprintf('rows <- lapply(1:%d, function(r) {', R_sub),
      '  d <- gen_cu(1320000L + r)',
      '  do.call(rbind, lapply(c(TRUE, FALSE), function(a) {',
      '    f <- suppressWarnings(group_aware_lid(d$data, d$group, model = d$model, B = 2000L, screen = "pooled", stat = "Q3", seed = 1820000L + r, null = "parametric", allow_correlated_theta = a))',
      '    e <- f$edges',
      '    ix12 <- which((e$item_i == "X1" & e$item_j == "X2") | (e$item_i == "X2" & e$item_j == "X1"))',
      '    data.frame(pkg_version = as.character(packageVersion("biasawareLID")), rep = r, allow_correlated_theta = a, n_bh = sum(e$BH), known_pair_bh = as.logical(e$BH[ix12]), any_other_bh = any(e$BH[-ix12]), p_known_pair = e$p_value[ix12], any_bh = any(e$BH), stringsAsFactors = FALSE)',
      '  }))',
      '})',
      sprintf('write.csv(do.call(rbind, rows), "%s", row.names = FALSE)', out_csv)
    )
    writeLines(code, tf)
    st <- system2("Rscript", c("--vanilla", tf))
    stopifnot(st == 0L)
    read.csv(out_csv)
  }
  df_041 <- run_native_sub(old_lib, "0.4.1", 20L)
  df_042 <- run_native_sub(RLIB_DIR, "0.4.2", 20L)
  native_df <- rbind(df_041, df_042)
  write.csv(native_df, file.path(SIM_OUT_DIR, "v46_cu_native041_20reps.csv"), row.names = FALSE)
  print(aggregate(cbind(any_bh, known_pair_bh, any_other_bh, p_known_pair) ~ pkg_version + allow_correlated_theta, native_df, mean))
} else {
  cat("Note: skipping native 0.4.1 subprocess check (--old-lib not supplied or --bench).\n")
}

# Part B: Controlled 500-seed 4-arm benchmark
cat(sprintf("=== Part B: Controlled 4-Condition CU Benchmark (R=%d, B=%d, workers=%d) ===\n", R, B, n_cores))
t0 <- Sys.time()
arm_names <- c("pooled_Q3", "hybrid_Q3", "pooled_wTO", "hybrid_wTO")

run_rep <- function(r) {
  d_seed <- 1320000L + r
  s_seed <- 1820000L + r
  dat <- gen_cu_1f(250L, 250L, rho_cu = 0.35, seed = d_seed)
  rz <- suppressWarnings(cfa_residualize(dat$data, dat$model_cu))
  fit <- rz$fit
  conv <- isTRUE(tryCatch(lavaan::lavInspect(fit, "converged"), error = function(e) FALSE))
  adm  <- conv && isTRUE(tryCatch(lavaan::lavInspect(fit, "post.check"), error = function(e) FALSE))
  Xres <- rz$residuals
  gidx <- split(seq_len(nrow(Xres)), dat$group)

  bl_cu <- model_baseline(fit, items, allow_correlated_theta = TRUE)
  bl_li <- model_baseline(fit, items, allow_correlated_theta = FALSE)

  make_obs <- function(bl) {
    c0 <- cpp_centered_W_parity(Xres, bl)
    og <- lapply(gidx, function(ix) cpp_centered_W_parity(Xres[ix, , drop = FALSE], bl))
    list(
      bl = bl,
      pooled_wTO = c0$W, pooled_Q3 = c0$A,
      hybrid_wTO = Reduce(pmax, c(list(c0$W), lapply(og, `[[`, "W"))),
      hybrid_Q3  = Reduce(pmax, c(list(c0$A), lapply(og, `[[`, "A")))
    )
  }
  obs_cu <- make_obs(bl_cu)
  obs_li <- make_obs(bl_li)

  pm_cu   <- extract_param_mats(fit, items, allow_cu_sim = TRUE)
  pm_diag <- extract_param_mats(fit, items, allow_cu_sim = FALSE)

  mc_cu   <- cpp_stage1_param_batch(nrow(Xres), pm_cu$tPhalf, pm_cu$tL, pm_cu$Th_half, pm_cu$tWb,
                                    pm_cu$nu, bl_cu, gidx, obs_cu$pooled_wTO, obs_cu$pooled_Q3,
                                    obs_cu$hybrid_wTO, obs_cu$hybrid_Q3, TRUE, B, 0L, s_seed)
  mc_diag <- cpp_stage1_param_batch(nrow(Xres), pm_diag$tPhalf, pm_diag$tL, pm_diag$Th_half, pm_diag$tWb,
                                    pm_diag$nu, bl_cu, gidx, obs_cu$pooled_wTO, obs_cu$pooled_Q3,
                                    obs_cu$hybrid_wTO, obs_cu$hybrid_Q3, TRUE, B, 0L, s_seed)
  mc_shuf <- cpp_stage1_perm_batch(Xres, gidx, obs_cu$pooled_wTO, obs_cu$pooled_Q3,
                                   obs_cu$hybrid_wTO, obs_cu$hybrid_Q3, B, 0L, s_seed)
  mc_li   <- cpp_stage1_param_batch(nrow(Xres), pm_diag$tPhalf, pm_diag$tL, pm_diag$Th_half, pm_diag$tWb,
                                    pm_diag$nu, bl_li, gidx, obs_li$pooled_wTO, obs_li$pooled_Q3,
                                    obs_li$hybrid_wTO, obs_li$hybrid_Q3, TRUE, B, 0L, s_seed)

  conds <- list(
    list(name = "param_cu",            cu_obs = TRUE,  cu_sim = TRUE,  obs = obs_cu, mc = mc_cu),
    list(name = "param_diag_mismatch", cu_obs = TRUE,  cu_sim = FALSE, obs = obs_cu, mc = mc_diag),
    list(name = "shuffled_cu",         cu_obs = TRUE,  cu_sim = TRUE,  obs = obs_cu, mc = mc_shuf),
    list(name = "li_baseline_omitted", cu_obs = FALSE, cu_sim = FALSE, obs = obs_li, mc = mc_li)
  )

  rows <- list()
  for (cd in conds) {
    for (an in arm_names) {
      pv_mat <- cd$mc[[paste0("pv_", an)]]
      S <- biasawareLID:::.bh_select(pv_mat, ut, 0.05)[ut]
      t_vec <- cd$obs[[an]][ut]
      E0 <- S & !is.na(t_vec) & (t_vec > 0.10)
      pv_ut <- pv_mat[ut]
      rows[[length(rows) + 1L]] <- data.frame(
        rep = r, condition = cd$name,
        allow_cu_obs = cd$cu_obs, allow_cu_sim = cd$cu_sim,
        arm = an, B = B,
        n_bh = sum(S), n_E0 = sum(E0),
        any_bh = any(S), known_pair_bh = S[known_idx], any_other_bh = any(S[-known_idx]),
        any_E0 = any(E0), known_pair_E0 = E0[known_idx], any_other_E0 = any(E0[-known_idx]),
        p_known_pair = pv_ut[known_idx], T_known_pair = t_vec[known_idx],
        cfa_conv = as.integer(conv), cfa_adm = as.integer(adm),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

reps_df <- do.call(rbind, parallel::mclapply(seq_len(R), run_rep, mc.cores = n_cores))
cat(sprintf("Controlled CU finished in %.1f s.\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

summ_df <- summarize_with_ci(
  reps_df,
  c("condition", "allow_cu_obs", "allow_cu_sim", "arm", "B"),
  c("any_bh", "known_pair_bh", "any_other_bh", "any_E0", "known_pair_E0", "any_other_E0",
    "n_bh", "n_E0", "p_known_pair", "T_known_pair", "cfa_conv", "cfa_adm")
)
print(summ_df[, c("condition", "arm", "any_bh_mean", "known_pair_bh_mean", "any_other_bh_mean", "p_known_pair_mean")], digits = 4)

if (!is_bench) {
  write.csv(reps_df, file.path(SIM_OUT_DIR, "v46_cu_controlled_reps.csv"), row.names = FALSE)
  write.csv(summ_df, file.path(SIM_OUT_DIR, "v46_cu_controlled_summary.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(SIM_OUT_DIR, "v46_cu_controlled_session.txt"))
}
