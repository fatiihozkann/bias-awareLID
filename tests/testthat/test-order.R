test_that("matched item labels protect both reference branches", {
  set.seed(25)
  x <- matrix(rnorm(6000), 600, 10)
  x[, 1:5] <- x[, 1:5] + rnorm(600)
  x[, 6:10] <- x[, 6:10] + rnorm(600)
  colnames(x) <- LETTERS[1:10]
  g <- rep(1:2, each = 300)
  m <- "F1 =~ A+B+C+D+E
        F2 =~ F+G+H+I+J"
  idx <- c(1, 6, 2, 7, 3, 8, 4, 9, 5, 10)
  for (ref in c("parametric", "permutation")) {
    a <- suppressWarnings(bias_aware_lid(x, g, m, B = 30, null = ref))
    b <- suppressWarnings(bias_aware_lid(x[, idx], g, m, B = 30, null = ref))
    for (k in c("W", "Q_pooled", "P")) expect_equal(a[[k]][idx, idx], b[[k]], tolerance = 1e-6)
    expect_true(all(is.finite(b$edges$p_value)))
  }
  b <- suppressWarnings(bias_aware_lid(x[, idx], g, m, B = 4, null = "parametric", refit = TRUE))
  expect_true(all(is.finite(b$edges$p_value)))

  # Also check group_aware_lid alignment with hybrid/Q3/studentized options
  g1 <- suppressWarnings(group_aware_lid(
    x, g, m, B = 30, null = "parametric", screen = "hybrid",
    stat = "Q3", het_stat = "Q3_studentized", heterogeneity_test = TRUE
  ))
  g2 <- suppressWarnings(group_aware_lid(
    x[, idx], g, m, B = 30, null = "parametric", screen = "hybrid",
    stat = "Q3", het_stat = "Q3_studentized", heterogeneity_test = TRUE
  ))
  for (k in c("W", "Q_pooled", "P", "T_screen")) {
    expect_equal(g1[[k]][idx, idx], g2[[k]], tolerance = 1e-6)
  }

  colnames(x)[2] <- "A"
  expect_error(bias_aware_lid(x, g, m, B = 3), "unique")
})
