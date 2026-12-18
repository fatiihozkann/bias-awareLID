test_that("use_nearPD bypasses nearPD on complete-data PSD matrices", {
  sim <- simulate_lid_data(N = 300, p = 10, rho = .3, n_groups = 2, seed = 8)
  rz <- cfa_residualize(sim$data)
  base <- model_baseline(rz$fit, colnames(sim$data))

  cw_if <- biasawareLID:::.centered_W(rz$residuals, base, use_nearPD = "if_needed")
  expect_false(cw_if$nearpd_used)
  expect_equal(cw_if$nearpd_frob, 0)

  cw_al <- biasawareLID:::.centered_W(rz$residuals, base, use_nearPD = "always")
  expect_true(cw_al$nearpd_used)
  expect_gt(cw_al$nearpd_frob, 0)

  cw_nv <- biasawareLID:::.centered_W(rz$residuals, base, use_nearPD = "never")
  expect_false(cw_nv$nearpd_used)
  expect_equal(cw_nv$nearpd_frob, 0)
  expect_identical(cw_if$W, cw_nv$W)
})

test_that("group_aware_lid defaults, partitioning, direct_test=TRUE with n_final=0, and warnings work", {
  sim <- simulate_lid_data(N = 400, p = 10, rho = .5, n_groups = 2, seed = 31)

  # BH rank-1 resolution warning: p=10 -> m=45, q=0.05 -> q/m = 1/900; B=100 -> 1/101 > 1/900
  expect_warning(
    res_smallB <- group_aware_lid(sim$data, sim$group, B = 100, q = 0.05, seed = 31),
    "resolution"
  )
  expect_equal(res_smallB$settings$penalty, "none")
  expect_equal(res_smallB$beta_star, 0)
  expect_true(all(res_smallB$edges$partition %in% c("unselected", "qualified")))

  # With sufficient B (B >= 900 for p=10, q=0.05), no BH resolution warning
  res_none <- group_aware_lid(sim$data, sim$group, B = 1000, q = 0.05,
                              heterogeneity_test = TRUE, seed = 31)
  expect_true(all(res_none$edges$partition %in%
                    c("unselected", "het_not_detected", "heterogeneous")))
  expect_equal(
    sum(res_none$edges$partition %in% c("het_not_detected", "heterogeneous")),
    res_none$n_E0
  )

  # Retention penalty with 0 < n_E0 < 10 emits warning
  expect_warning(
    res_ret <- bias_aware_lid(sim$data, sim$group, B = 1000, q = 0.05, tau = 0.15, seed = 31),
    "\\|E0\\|"
  )
  expect_equal(res_ret$settings$penalty, "retention")
  expect_true(res_ret$n_E0 > 0L && res_ret$n_E0 < 10L)

  # direct_test = TRUE with n_final = 0 populates p_direct and sets direct_BH = FALSE
  res_empty <- suppressWarnings(group_aware_lid(
    sim$data, sim$group, B = 200, q = 0.05, tau = 0.99,
    null = "parametric", direct_test = TRUE, seed = 31
  ))
  expect_equal(res_empty$n_final, 0L)
  expect_true(all(is.finite(res_empty$edges$p_direct)))
  expect_identical(res_empty$edges$direct_BH, rep(FALSE, nrow(res_empty$edges)))
  expect_true(all(res_empty$edges$partition == "unselected"))
})

test_that("hybrid screening, stat = 'Q3', and signed/studentized het_stat work", {
  set.seed(202)
  N <- 450
  p <- 10
  lam <- rep(0.6, p)
  eta <- rnorm(N)
  # Group 1 has strong +0.45 dependence on (X1, X2); Group 2 has -0.45 opposite sign; Group 3 null
  grp <- factor(rep(1:3, each = N / 3))
  make_grp <- function(n, r12) {
    Psi <- diag(1 - lam^2)
    Psi[1, 2] <- Psi[2, 1] <- r12 * (1 - lam[1]^2)
    ev <- eigen(Psi, symmetric = TRUE)
    Ehalf <- ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8))) %*% t(ev$vectors)
    eta_g <- rnorm(n)
    outer(eta_g, lam) + matrix(rnorm(n * p), n, p) %*% Ehalf
  }
  X <- rbind(make_grp(150, 0.45), make_grp(150, -0.45), make_grp(150, 0.0))
  colnames(X) <- paste0("X", seq_len(p))

  # Hybrid screening + Q3 catches diluted/opposite-sign pair (X1, X2)
  # Use B = 1000 (> m/q = 45/0.05 = 900) so BH rank-1 rejection is achievable without resolution warning
  r_hyb_q3 <- group_aware_lid(
    X, grp, B = 1000, null = "parametric", screen = "hybrid", stat = "Q3",
    het_stat = "Q3_signed_range", heterogeneity_test = TRUE, seed = 202
  )
  pair12 <- r_hyb_q3$edges[r_hyb_q3$edges$item_i == "X1" & r_hyb_q3$edges$item_j == "X2", ]
  expect_true(pair12$E0)
  expect_equal(pair12$partition, "heterogeneous")
  expect_equal(r_hyb_q3$W, abs(r_hyb_q3$Q_pooled))
  expect_equal(r_hyb_q3$W_groups[[1]], abs(r_hyb_q3$Q_groups[[1]]))
  expect_true(pair12$screen_stat >= abs(pair12$Q3_star_signed))

  # Studentized heterogeneity test with permutation null and hybrid screen
  r_stud <- group_aware_lid(
    X, grp, B = 1000, null = "permutation", screen = "hybrid", stat = "Q3",
    het_stat = "Q3_studentized", heterogeneity_test = TRUE, seed = 202
  )
  pair12_s <- r_stud$edges[r_stud$edges$item_i == "X1" & r_stud$edges$item_j == "X2", ]
  expect_true(pair12_s$E0)
  expect_equal(pair12_s$partition, "heterogeneous")
  expect_gt(pair12_s$group_disparity, 3)

  # print and summary run cleanly
  expect_output(print(r_hyb_q3), "Group-aware LID analysis")
  expect_output(summary(r_hyb_q3), "Final LID edges")
})
