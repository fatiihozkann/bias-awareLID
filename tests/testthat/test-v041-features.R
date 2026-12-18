test_that("group_aware_lid supports allow_correlated_theta and reused split_indices", {
  set.seed(410)
  N <- 400
  eta <- rnorm(N)
  lam <- rep(0.7, 6)
  Psi <- diag(1 - lam^2)
  Psi[1, 2] <- Psi[2, 1] <- 0.35 * (1 - lam[1]^2)
  ev <- eigen(Psi, symmetric = TRUE)
  E <- matrix(rnorm(N * 6), N, 6) %*% (ev$vectors %*% diag(sqrt(ev$values)) %*% t(ev$vectors))
  X <- outer(eta, lam) + E
  colnames(X) <- paste0("X", 1:6)
  grp <- factor(rep(c("G1", "G2"), each = N / 2))
  mod_cu <- "F1 =~ X1 + X2 + X3 + X4 + X5 + X6\nX1 ~~ X2"

  r_base <- suppressWarnings(group_aware_lid(
    X, grp, model = mod_cu, B = 200, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", heterogeneity_test = TRUE,
    inference = "split_sample", seed = 410, allow_correlated_theta = TRUE
  ))
  r_reuse <- suppressWarnings(group_aware_lid(
    X, grp, model = mod_cu, B = 200, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", heterogeneity_test = TRUE,
    inference = "split_sample", seed = 999,
    allow_correlated_theta = TRUE, split_indices = r_base$split_indices
  ))
  expect_identical(r_base$split_indices, r_reuse$split_indices)
  expect_true(r_base$settings$allow_correlated_theta)
  # With X1 ~~ X2 absorbed into correlated Theta, centered Q3* on X1-X2 is near 0
  idx12 <- r_base$edges$item_i == "X1" & r_base$edges$item_j == "X2"
  expect_lt(abs(r_base$edges$Q3_star_signed[idx12]), 0.05)

  expect_error(
    group_aware_lid(X, grp, inference = "split_sample",
                    split_indices = list(discovery = 1:50, confirmation = 40:100)),
    "disjoint"
  )
})

test_that("lid_bootstrap cluster_mode = 'whole' handles cross-group intact clusters", {
  sim <- simulate_lid_data(N = 240, p = 6, rho = .4, n_groups = 2, seed = 411)
  # Clusters span both groups (non-nested)
  cl_cross <- factor(rep(seq_len(24), times = 10))
  b_whole <- suppressWarnings(lid_bootstrap(
    sim$data, sim$group, reps = 3, B = 50, seed = 411,
    penalty = "none", cluster = cl_cross, cluster_mode = "whole"
  ))
  b_wg <- suppressWarnings(lid_bootstrap(
    sim$data, sim$group, reps = 3, B = 50, seed = 411,
    penalty = "none", cluster = cl_cross, cluster_mode = "within_group"
  ))
  expect_equal(b_whole$resample_unit, "cluster")
  expect_equal(b_whole$cluster_mode, "whole")
  expect_equal(b_wg$cluster_mode, "within_group")
  expect_true(all(b_whole$replications$converged))
})
