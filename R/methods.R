#' Print method for biasaware_lid objects
#'
#' @param x object of class \code{biasaware_lid}.
#' @param ... unused.
#' @return \code{x} invisibly.
#' @export
print.biasaware_lid <- function(x, ...) {
  s <- x$settings
  cat("Group-aware LID analysis\n")
  cat(sprintf(
    "  Groups: %s | B = %d, q = %.2f, tau = %.2f, floor = %.2f, seed = %d\n",
    paste(names(s$groups), as.integer(s$groups), sep = "=", collapse = ", "),
    s$B, s$q, s$tau, s$floor, s$seed
  ))
  if (!is.null(s$screen)) {
    inf_lbl <- if (!is.null(s$inference)) s$inference else "in_sample"
    cat(sprintf(
      "  Options: centering = %s, null = %s, screen = %s, stat = %s, het_stat = %s, penalty = %s, inference = %s\n",
      s$centering, s$null, s$screen, s$stat, s$het_stat, s$penalty, inf_lbl
    ))
  }
  cat(sprintf(
    "  BH-significant: %d | qualified E0: %d | beta* = %.2f | final: %d\n",
    x$n_bh, x$n_E0, x$beta_star, x$n_final
  ))
  if (!is.null(x$edges$partition)) {
    pt <- table(factor(
      x$edges$partition,
      levels = c("het_not_detected", "heterogeneous", "qualified", "unselected")
    ))
    cat(sprintf(
      "  Partition: het_not_detected = %d, heterogeneous = %d, qualified = %d, unselected = %d\n",
      pt[["het_not_detected"]], pt[["heterogeneous"]], pt[["qualified"]], pt[["unselected"]]
    ))
  }
  if (!is.null(x$heterogeneity)) {
    exp_tag <- if (isTRUE(x$het_exploratory)) " [exploratory: in-sample hybrid post-selection]" else ""
    cat(sprintf(
      "  Heterogeneity test: %d/%d E0 pairs flagged (BH q = %.2f)%s\n",
      sum(x$heterogeneity$het_BH), nrow(x$heterogeneity), s$q, exp_tag
    ))
  }
  if (nrow(x$removed)) {
    cat("  Penalty-removed:", paste(x$removed$item_i, x$removed$item_j,
        sep = "-", collapse = ", "), "\n")
  }
  cat(sprintf("  Sign reversals: E0 %d, final %d\n",
      x$reversals_E0, x$reversals_final))
  invisible(x)
}

#' Summary method for biasaware_lid objects
#'
#' @param object object of class \code{biasaware_lid}.
#' @param ... unused.
#' @return data frame of final selected edges invisibly.
#' @export
summary.biasaware_lid <- function(object, ...) {
  e <- object$edges[object$edges$final, , drop = FALSE]
  ord_col <- if ("screen_stat" %in% names(e)) "screen_stat" else "wTO"
  if (nrow(e) > 0L) e <- e[order(-e[[ord_col]]), , drop = FALSE]
  cat("Final LID edges (", nrow(e), "):\n", sep = "")
  cols <- intersect(
    c("item_i", "item_j", "wTO", "Q3_star_signed", "screen_stat",
      "group_disparity", "partition", "sign_reversal"),
    names(e)
  )
  print(utils::head(e[, cols, drop = FALSE], 25), row.names = FALSE)
  invisible(e)
}
