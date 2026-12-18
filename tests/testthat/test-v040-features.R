test_that("split_sample inference is reproducible, handles n_E0 == 0, and sets confirm_fit", {
  sim <- simulate_lid_data(N = 400, p = 10, rho = .45, n_groups = 2, seed = 401)
  r1 <- group_aware_lid(
    sim$data, sim$group, B = 1000, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", heterogeneity_test = TRUE,
    inference = "split_sample", split_frac = 0.5, seed = 401
  )
  r2 <- group_aware_lid(
    sim$data, sim$group, B = 1000, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", heterogeneity_test = TRUE,
    inference = "split_sample", split_frac = 0.5, seed = 401
  )
  expect_identical(r1$edges, r2$edges)
  expect_identical(r1$split_indices, r2$split_indices)
  expect_equal(length(r1$split_indices$discovery), 200L)
  expect_equal(length(r1$split_indices$confirmation), 200L)
  expect_length(intersect(r1$split_indices$discovery, r1$split_indices$confirmation), 0L)
  expect_s4_class(r1$confirm_fit, "lavaan")
  expect_false(r1$het_exploratory)
  expect_true("p_adj" %in% names(r1$edges))
  expect_true("p_het_adj" %in% names(r1$heterogeneity))
  expect_equal(r1$heterogeneity$p_het_adj, p.adjust(r1$heterogeneity$p_het, method = "BH"))

  # In-sample hybrid marks het_exploratory = TRUE
  r_in <- group_aware_lid(
    sim$data, sim$group, B = 1000, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", heterogeneity_test = TRUE,
    inference = "in_sample", seed = 401
  )
  expect_true(r_in$het_exploratory)
  expect_output(print(r_in), "exploratory: in-sample hybrid post-selection")

  # n_E0 == 0 under split_sample returns NULL heterogeneity cleanly
  r_empty <- group_aware_lid(
    sim$data, sim$group, B = 1000, tau = 0.99, screen = "hybrid",
    heterogeneity_test = TRUE, inference = "split_sample", seed = 401
  )
  expect_equal(r_empty$n_E0, 0L)
  expect_null(r_empty$heterogeneity)
  expect_true(all(r_empty$edges$partition == "unselected"))
})

test_that("wTO_dev and Q3_dev are decoupled from screening stat", {
  sim <- simulate_lid_data(N = 300, p = 10, rho = .4, n_groups = 2, seed = 402)
  rz <- cfa_residualize(sim$data)
  base <- model_baseline(rz$fit, colnames(sim$data))
  obs <- biasawareLID:::.centered_W(rz$residuals, base)
  gidx <- split(seq_len(nrow(sim$data)), sim$group)
  cwg <- lapply(gidx, function(ix) {
    biasawareLID:::.centered_W(rz$residuals[ix, , drop = FALSE], base)
  })

  # wTO_dev must use W regardless of stat
  p_wto_when_wto <- biasawareLID:::.het_stat_from_cwg(
    cwg, rz$residuals, gidx, stat = "wTO", het_stat = "wTO_dev",
    W_obs = obs$W, A_obs = obs$A
  )
  p_wto_when_q3 <- biasawareLID:::.het_stat_from_cwg(
    cwg, rz$residuals, gidx, stat = "Q3", het_stat = "wTO_dev",
    W_obs = obs$W, A_obs = obs$A
  )
  expect_identical(p_wto_when_wto, p_wto_when_q3)

  # Q3_dev must use A regardless of stat
  p_q3_when_wto <- biasawareLID:::.het_stat_from_cwg(
    cwg, rz$residuals, gidx, stat = "wTO", het_stat = "Q3_dev",
    W_obs = obs$W, A_obs = obs$A
  )
  p_q3_when_q3 <- biasawareLID:::.het_stat_from_cwg(
    cwg, rz$residuals, gidx, stat = "Q3", het_stat = "Q3_dev",
    W_obs = obs$W, A_obs = obs$A
  )
  expect_identical(p_q3_when_wto, p_q3_when_q3)
  expect_false(identical(p_wto_when_wto, p_q3_when_q3))
})

test_that("Q3_weighted_z uses raw subgroup C with exact two-group variance reduction", {
  sim <- simulate_lid_data(N = 300, p = 6, rho = 0, n_groups = 2, seed = 403)
  X <- sim$data
  grp <- factor(c(rep("A", 100), rep("B", 200)))
  rz <- cfa_residualize(X)
  base <- model_baseline(rz$fit, colnames(X))
  gidx <- split(seq_len(nrow(X)), grp)
  cwg <- lapply(gidx, function(ix) {
    biasawareLID:::.centered_W(rz$residuals[ix, , drop = FALSE], base)
  })

  P_wz <- biasawareLID:::.het_stat_from_cwg(
    cwg, rz$residuals, gidx, het_stat = "Q3_weighted_z"
  )
  # Check alias Q3_studentized gives identical result
  P_alias <- biasawareLID:::.het_stat_from_cwg(
    cwg, rz$residuals, gidx, het_stat = "Q3_studentized"
  )
  expect_identical(P_wz, P_alias)

  # Exact 2-group Fisher-z difference on raw residual correlations C^(g)
  z1 <- atanh(pmin(pmax(cwg[[1]]$C, -0.9999), 0.9999))
  z2 <- atanh(pmin(pmax(cwg[[2]]$C, -0.9999), 0.9999))
  expected_2g <- abs(z1 - z2) / sqrt(1 / (100 - 3) + 1 / (200 - 3))
  diag(expected_2g) <- 0
  expect_equal(P_wz, expected_2g, tolerance = 1e-12)
})

test_that("model_baseline allow_correlated_theta handles off-diagonal Theta", {
  set.seed(404)
  N <- 400
  eta <- rnorm(N)
  lam <- rep(0.7, 6)
  Psi <- diag(1 - lam^2)
  Psi[1, 2] <- Psi[2, 1] <- 0.35 * (1 - lam[1]^2)
  ev <- eigen(Psi, symmetric = TRUE)
  E <- matrix(rnorm(N * 6), N, 6) %*% (ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors))
  X <- outer(eta, lam) + E
  colnames(X) <- paste0("X", 1:6)
  mod_cu <- "F1 =~ X1 + X2 + X3 + X4 + X5 + X6\nX1 ~~ X2"
  fit_cu <- lavaan::cfa(mod_cu, data = as.data.frame(X), estimator = "MLR")

  b_diag <- model_baseline(fit_cu, colnames(X), allow_correlated_theta = FALSE)
  b_full <- model_baseline(fit_cu, colnames(X), allow_correlated_theta = TRUE)
  expect_lt(b_diag["X1", "X2"], 0)
  expect_gt(b_full["X1", "X2"], 0.15)
})

test_that("lid_bootstrap cluster argument resamples intact clusters", {
  sim <- simulate_lid_data(N = 240, p = 6, rho = .4, n_groups = 2, seed = 405)
  cl <- rep(seq_len(24), each = 10)
  b_cl <- suppressWarnings(lid_bootstrap(
    sim$data, sim$group, reps = 3, B = 50, seed = 405,
    penalty = "none", cluster = cl
  ))
  expect_equal(b_cl$resample_unit, "cluster")
  expect_equal(nrow(b_cl$replications), 3L)
  expect_true(all(b_cl$replications$converged))
})
