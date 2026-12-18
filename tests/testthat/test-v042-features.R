test_that("v0.4.2 parametric correlated-uniqueness null distinguishes baseline-relative CU from global LI", {
  set.seed(4201)
  N <- 500
  eta <- rnorm(N)
  lam <- rep(0.7, 6)
  Psi <- diag(1 - lam^2)
  # Plant one prespecified CU (X1-X2) and one unmodeled extra LID (X3-X4)
  Psi[1, 2] <- Psi[2, 1] <- 0.35 * (1 - lam[1]^2)
  Psi[3, 4] <- Psi[4, 3] <- 0.45 * (1 - lam[3]^2)
  ev <- eigen(Psi, symmetric = TRUE)
  E <- matrix(rnorm(N * 6), N, 6) %*% (ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors))
  X <- outer(eta, lam) + E
  colnames(X) <- paste0("X", 1:6)
  grp <- factor(rep(c("G1", "G2"), each = N / 2))
  mod_cu <- "F1 =~ X1 + X2 + X3 + X4 + X5 + X6\nX1 ~~ X2"

  r_cu_norefit <- suppressWarnings(group_aware_lid(
    X, grp, model = mod_cu, B = 400, null = "parametric", refit = FALSE,
    screen = "pooled", stat = "Q3", penalty = "none", seed = 4201,
    allow_correlated_theta = TRUE
  ))
  r_cu_refit <- suppressWarnings(group_aware_lid(
    X, grp, model = mod_cu, B = 200, null = "parametric", refit = TRUE,
    screen = "pooled", stat = "Q3", penalty = "none", seed = 4201,
    allow_correlated_theta = TRUE
  ))
  idx12 <- r_cu_norefit$edges$item_i == "X1" & r_cu_norefit$edges$item_j == "X2"
  idx34 <- r_cu_norefit$edges$item_i == "X3" & r_cu_norefit$edges$item_j == "X4"

  # X1-X2 is absorbed by the CU baseline and must not be falsely flagged under baseline-relative null
  expect_false(r_cu_norefit$edges$E0[idx12])
  expect_false(r_cu_refit$edges$E0[idx12])
  expect_gt(r_cu_norefit$edges$p_value[idx12], 0.20)
  # Unmodeled X3-X4 must be detected under both refit = FALSE and refit = TRUE
  expect_true(r_cu_norefit$edges$E0[idx34])
  expect_true(r_cu_refit$edges$E0[idx34])

  # Under global LI null (allow_correlated_theta = FALSE), X1-X2 is NOT subtracted and is flagged
  r_li <- suppressWarnings(group_aware_lid(
    X, grp, model = mod_cu, B = 400, null = "parametric", refit = FALSE,
    screen = "pooled", stat = "Q3", penalty = "none", seed = 4201,
    allow_correlated_theta = FALSE
  ))
  expect_true(r_li$edges$E0[idx12])
  expect_lt(r_li$edges$p_value[idx12], 0.01)
})

test_that("v0.4.2 Bartlett weights match lavaan lavPredict under correlated theta and guard non-PD theta", {
  set.seed(4202)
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
  fit <- lavaan::cfa(mod_cu, data = as.data.frame(X), estimator = "MLR", missing = "fiml")
  est <- lavaan::lavInspect(fit, "est")
  L <- as.matrix(est$lambda)
  Th <- 0.5 * (as.matrix(est$theta) + t(as.matrix(est$theta)))
  Wb <- solve(t(L) %*% solve(Th) %*% L) %*% t(L) %*% solve(Th)
  nu <- as.numeric(est$nu)
  fs_lav <- lavaan::lavPredict(fit, method = "Bartlett")
  fs_man <- sweep(X, 2, nu, "-") %*% t(Wb)
  expect_lt(max(abs(fs_lav - fs_man)), 1e-12)

  # Preserve allow_correlated_theta = FALSE RNG behavior
  grp <- factor(rep(c("G1", "G2"), each = N / 2))
  r1 <- suppressWarnings(group_aware_lid(
    X, grp, B = 100, null = "parametric", screen = "pooled", stat = "Q3",
    penalty = "none", seed = 77, allow_correlated_theta = FALSE
  ))
  expect_equal(nrow(r1$edges), 15L)

  # Non-PD theta error under allow_correlated_theta = TRUE
  set.seed(1)
  N_bad <- 100
  eta_bad <- rnorm(N_bad)
  X_bad <- matrix(rnorm(N_bad * 4), N_bad, 4)
  X_bad[, 1] <- eta_bad + 0.02 * rnorm(N_bad)
  X_bad[, 2] <- eta_bad + 0.02 * rnorm(N_bad)
  X_bad[, 3] <- 0.5 * eta_bad + rnorm(N_bad)
  X_bad[, 4] <- 0.5 * eta_bad + rnorm(N_bad)
  colnames(X_bad) <- paste0("X", 1:4)
  grp_bad <- factor(rep(c("G1", "G2"), each = N_bad / 2))
  mod_bad <- "F1 =~ X1 + X2 + X3 + X4\nX1 ~~ X2"
  expect_error(
    suppressWarnings(group_aware_lid(
      X_bad, grp_bad, model = mod_bad, B = 20, null = "parametric",
      penalty = "none", seed = 1, allow_correlated_theta = TRUE
    )),
    "not strictly positive definite"
  )
})
