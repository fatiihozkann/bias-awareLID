test_that("QR projection matches lm() residuals to < 1e-12", {
  set.seed(101)
  n <- 300
  p <- 12
  k <- 3
  fs <- matrix(rnorm(n * k), n, k)
  B_true <- matrix(rnorm(k * p), k, p)
  X <- fs %*% B_true + matrix(rnorm(n * p), n, p)
  colnames(X) <- paste0("X", seq_len(p))

  E_lm <- X
  for (j in seq_len(p)) E_lm[, j] <- stats::resid(stats::lm(X[, j] ~ fs))

  qrobj <- qr(cbind(1, fs))
  Qmat <- qr.Q(qrobj)[, seq_len(qrobj$rank), drop = FALSE]
  E_qr <- X - Qmat %*% crossprod(Qmat, X)
  colnames(E_qr) <- colnames(X)

  expect_identical(colnames(E_qr), colnames(X))
  expect_lt(max(abs(E_qr - E_lm)), 1e-12)
})

test_that("Bug A: mean centering + parametric + refit keeps bl NULL on converged refits", {
  set.seed(7)
  N <- 400
  lam <- c(0.85, 0.85, 0.25, 0.25, 0.60, 0.60)
  p <- length(lam)
  eta <- rnorm(N)
  X <- outer(eta, lam) + matrix(rnorm(N * p), N, p) * rep(sqrt(1 - lam^2), each = N)
  colnames(X) <- paste0("I", seq_len(p))
  grp <- factor(rep(1:2, each = N / 2))

  rz <- cfa_residualize(X)
  obs_mean <- biasawareLID:::.centered_W(rz$residuals, baseline = NULL)
  base_model <- model_baseline(rz$fit, colnames(X))

  pr_mean_refit <- biasawareLID:::.parametric_pvalues(
    rz$fit, N, obs_mean$W, B = 40, seed = 99, baseline = NULL,
    refit = TRUE, model = paste0("F1 =~ ", paste(colnames(X), collapse = " + ")),
    items = colnames(X)
  )
  pr_mean_norefit <- biasawareLID:::.parametric_pvalues(
    rz$fit, N, obs_mean$W, B = 40, seed = 99, baseline = NULL,
    refit = FALSE, items = colnames(X)
  )
  pr_model_refit <- biasawareLID:::.parametric_pvalues(
    rz$fit, N, obs_mean$W, B = 40, seed = 99, baseline = base_model,
    refit = TRUE, model = paste0("F1 =~ ", paste(colnames(X), collapse = " + ")),
    items = colnames(X)
  )
  # Mean centering with refit=TRUE must stay aligned with mean centering refit=FALSE,
  # not silently switch to model centering (which differs sharply for heterogeneous loadings).
  expect_lt(mean(abs(pr_mean_refit$pW - pr_mean_norefit$pW)), 0.08)
  expect_gt(max(abs(pr_mean_refit$pW - pr_model_refit$pW)), 0.15)
})

test_that("Bug B: .safe_chol guards non-PD latent covariance with warning", {
  M_npd <- matrix(c(1, 1.4, 1.4, 1), 2, 2)
  expect_warning(R <- biasawareLID:::.safe_chol(M_npd), "not positive definite")
  M_reconstructed <- crossprod(R)
  expect_true(all(eigen(M_reconstructed, symmetric = TRUE, only.values = TRUE)$values > 0))

  M_1x1 <- matrix(-0.5, 1, 1)
  expect_warning(R1 <- biasawareLID:::.safe_chol(M_1x1), "not positive definite")
  expect_equal(as.numeric(crossprod(R1)), 1e-8)

  # Also test real lavaan fit with non-PD psi in .parametric_pvalues
  set.seed(123)
  X <- matrix(rnorm(60 * 6), 60, 6)
  colnames(X) <- paste0("X", 1:6)
  m <- "F1 =~ X1 + X2 + X3\nF2 =~ X4 + X5 + X6"
  fit <- suppressWarnings(lavaan::cfa(m, data = as.data.frame(X), estimator = "MLR"))
  # Construct a small non-PD psi test via an un-converged / collinear factor pair if needed
  X2 <- X
  X2[, 4:6] <- X2[, 1:3] + matrix(rnorm(60 * 3, sd = 0.02), 60, 3)
  fit2 <- suppressWarnings(lavaan::cfa(m, data = as.data.frame(X2), estimator = "MLR"))
  ph <- as.matrix(lavaan::lavInspect(fit2, "est")$psi)
  if (min(eigen(ph, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    W_obs <- matrix(0.1, 6, 6); diag(W_obs) <- 0
    expect_warning(
      biasawareLID:::.parametric_pvalues(fit2, 60, W_obs, B = 5, seed = 1,
                                          baseline = NULL, items = colnames(X2)),
      "not positive definite"
    )
  }
})

test_that("Bug C: .safe_sample and singleton n=1 group never trigger sample(1:x) trap", {
  expect_identical(biasawareLID:::.safe_sample(42L), 42L)
  expect_identical(biasawareLID:::.safe_sample(42L, size = 1L, replace = TRUE), 42L)
  expect_identical(biasawareLID:::.safe_sample(42L, size = 3L, replace = TRUE), c(42L, 42L, 42L))
  expect_error(biasawareLID:::.safe_sample(42L, size = 2L, replace = FALSE))

  set.seed(55)
  sim <- simulate_lid_data(N = 200, p = 8, rho = .3, n_groups = 2, seed = 55)
  g <- factor(c("singleton", as.character(sim$group[-1])))
  res <- suppressWarnings(group_aware_lid(sim$data, g, B = 20, seed = 55))
  expect_true(all(is.finite(res$edges$p_value)))

  boot <- suppressWarnings(lid_bootstrap(sim$data, g, reps = 3, B = 20, seed = 55))
  expect_equal(nrow(boot$replications), 3L)
  expect_true(all(boot$replications$converged))
})

test_that("Bug D: cfa_residualize sets NA_real_ with warning when sum(u) <= 10 and checks row count", {
  sim <- simulate_lid_data(N = 200, p = 6, rho = 0, n_groups = 2, seed = 12)
  X <- sim$data
  X[9:200, 1] <- NA_real_  # only 8 non-missing observations for item 1
  expect_warning(
    rz <- cfa_residualize(X),
    "<= 10 complete cases"
  )
  expect_true(all(is.na(rz$residuals[, 1])))
  expect_true(all(is.finite(rz$residuals[, -1])))

  # Downstream group_aware_lid handles an all-NA residual column without crashing nearPD
  res <- suppressWarnings(group_aware_lid(X, sim$group, B = 20, seed = 12))
  expect_s3_class(res, "biasaware_lid")
})

test_that("Bug E: lid_bootstrap tracks converged & post_check and forwards all options", {
  sim <- simulate_lid_data(N = 250, p = 8, rho = .4, n_groups = 2, seed = 21)
  boot <- suppressWarnings(lid_bootstrap(
    sim$data, sim$group, reps = 3, B = 40, seed = 21,
    centering = "mean", null = "parametric", refit = FALSE,
    direct_test = TRUE, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_signed_range", penalty = "none", use_nearPD = "never"
  ))
  expect_true(all(c("converged", "post_check") %in% names(boot$replications)))
  expect_true(all(c("final_frequency", "final_frequency_admissible") %in%
                    names(boot$edge_stability)))
  expect_true(all(boot$replications$converged))
  expect_true(all(boot$replications$post_check))
  expect_equal(boot$edge_stability$final_frequency,
               boot$edge_stability$final_frequency_admissible)

  s <- boot$baseline$settings
  expect_equal(s$centering, "mean")
  expect_equal(s$null, "parametric")
  expect_equal(s$refit, FALSE)
  expect_equal(s$direct_test, TRUE)
  expect_equal(s$screen, "hybrid")
  expect_equal(s$stat, "Q3")
  expect_equal(s$het_stat, "Q3_signed_range")
  expect_equal(s$penalty, "none")
  expect_equal(s$use_nearPD, "never")
})
