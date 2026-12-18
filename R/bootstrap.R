#' Stratified full-pipeline bootstrap stability
#'
#' Repeats the complete group-aware/bias-aware pipeline (CFA refit, inference,
#' \code{E0} construction, optional penalty reselection) in stratified resamples
#' that preserve the original group sizes. Supports person-level resampling
#' (\code{cluster = NULL}) or cluster-level resampling of intact clusters (e.g.,
#' schools) within each group. Records convergence and admissibility
#' (\code{post.check}) per resample and returns selection frequencies over both
#' all converged resamples and admissible (\code{converged & post_check}) resamples.
#'
#' @inheritParams group_aware_lid
#' @param reps number of bootstrap replications (default 200).
#' @param seed base seed; replication \code{r} uses \code{seed + r}.
#' @param criteria stability criteria (default \code{c(.80, .90)}).
#' @param cluster optional vector of cluster identifiers (e.g., school IDs) of
#'   length \code{nrow(data)} for cluster bootstrap resampling.
#' @param cluster_mode character string controlling cluster resampling when
#'   \code{cluster} is supplied: \code{"whole"} (default) resamples intact
#'   clusters across the full sample preserving cross-group within-cluster
#'   dependence (automatically stratifying whole clusters by \code{group} only
#'   when every cluster belongs to a single group, e.g., schools within
#'   countries); \code{"within_group"} resamples clusters independently within
#'   each \code{group} cell.
#' @return list with \code{edge_stability} (per-pair frequencies over all
#'   converged and admissible resamples plus stability flags), \code{replications}
#'   (per-replication summary including \code{converged} and \code{post_check}),
#'   \code{baseline} (fitted object on the original data), \code{n_converged},
#'   \code{n_admissible}, \code{resample_unit} (\code{"person"} or \code{"cluster"}),
#'   and \code{cluster_mode}.
#' @export
lid_bootstrap <- function(data, group, model = NULL, reps = 200, B = 1000,
                          q = .05, tau = .10, floor = .90, seed = 880000,
                          criteria = c(.80, .90),
                          centering = c("model", "mean"),
                          null = c("permutation", "parametric"),
                          heterogeneity_test = FALSE,
                          refit = FALSE,
                          direct_test = FALSE,
                          screen = c("pooled", "hybrid"),
                          stat = c("wTO", "Q3"),
                          het_stat = c("wTO_dev", "Q3_dev", "Q3_signed_range",
                                       "Q3_weighted_z", "Q3_studentized"),
                          penalty = c("retention", "none"),
                          use_nearPD = c("if_needed", "always", "never"),
                          inference = c("in_sample", "split_sample"),
                          split_frac = 0.5,
                          split_seed = seed + 13L,
                          allow_correlated_theta = FALSE,
                          cluster = NULL,
                          cluster_mode = c("whole", "within_group")) {
  centering <- match.arg(centering)
  null <- match.arg(null)
  screen <- match.arg(screen)
  stat <- match.arg(stat)
  het_stat <- match.arg(het_stat)
  if (identical(het_stat, "Q3_studentized")) het_stat <- "Q3_weighted_z"
  penalty <- match.arg(penalty)
  use_nearPD <- match.arg(use_nearPD)
  inference <- match.arg(inference)
  cluster_mode <- match.arg(cluster_mode)

  X <- as.matrix(data)
  group <- factor(group)
  gidx <- split(seq_len(nrow(X)), group)

  has_cluster <- !is.null(cluster)
  nested_clusters <- FALSE
  if (has_cluster) {
    if (length(cluster) != nrow(X) || anyNA(cluster)) {
      stop("'cluster' must have length nrow(data) with no missing values")
    }
    cl_fac <- factor(cluster)
    nested_clusters <- all(rowSums(table(cl_fac, group) > 0L) <= 1L)
    if (identical(cluster_mode, "whole") && !nested_clusters) {
      all_clusters <- split(seq_len(nrow(X)), cl_fac, drop = TRUE)
    } else {
      g_clusters <- lapply(gidx, function(ix) {
        split(ix, factor(cluster[ix]), drop = TRUE)
      })
    }
  }

  freq_conv <- NULL
  freq_adm <- NULL
  conv_n <- 0L
  adm_n <- 0L
  summ <- vector("list", reps)

  for (r in seq_len(reps)) {
    set.seed(seed + r)
    if (has_cluster) {
      if (identical(cluster_mode, "whole") && !nested_clusters) {
        drawn <- .safe_sample(seq_along(all_clusters), length(all_clusters), replace = TRUE)
        idx <- unlist(all_clusters[drawn], use.names = FALSE)
      } else {
        idx <- unlist(lapply(g_clusters, function(cl_list) {
          drawn <- .safe_sample(seq_along(cl_list), length(cl_list), replace = TRUE)
          unlist(cl_list[drawn], use.names = FALSE)
        }), use.names = FALSE)
      }
    } else {
      idx <- unlist(lapply(gidx, function(ix) .safe_sample(ix, length(ix), TRUE)),
                    use.names = FALSE)
    }
    res <- tryCatch(
      group_aware_lid(
        X[idx, , drop = FALSE], droplevels(group[idx]), model,
        B = B, q = q, tau = tau, floor = floor, seed = seed + 100000 + r,
        centering = centering, null = null,
        heterogeneity_test = heterogeneity_test, refit = refit,
        direct_test = direct_test, screen = screen, stat = stat,
        het_stat = het_stat, penalty = penalty, use_nearPD = use_nearPD,
        inference = inference, split_frac = split_frac, split_seed = split_seed + r,
        allow_correlated_theta = allow_correlated_theta
      ),
      error = function(e) NULL
    )
    if (is.null(res)) {
      summ[[r]] <- data.frame(
        rep = r, ok = FALSE, converged = FALSE, post_check = FALSE,
        beta = NA_real_, n_bh = NA_integer_, n_E0 = NA_integer_, n_final = NA_integer_
      )
      next
    }
    conv <- isTRUE(tryCatch(lavaan::lavInspect(res$fit, "converged"), error = function(e) FALSE))
    pchk <- isTRUE(tryCatch(lavaan::lavInspect(res$fit, "post.check"), error = function(e) FALSE))
    f <- as.integer(res$edges$final)
    if (conv) {
      freq_conv <- if (is.null(freq_conv)) f else freq_conv + f
      conv_n <- conv_n + 1L
      if (pchk) {
        freq_adm <- if (is.null(freq_adm)) f else freq_adm + f
        adm_n <- adm_n + 1L
      }
    }
    summ[[r]] <- data.frame(
      rep = r, ok = conv, converged = conv, post_check = pchk,
      beta = res$beta_star, n_bh = res$n_bh, n_E0 = res$n_E0, n_final = res$n_final
    )
  }

  base <- group_aware_lid(
    X, group, model,
    B = B, q = q, tau = tau, floor = floor, seed = seed,
    centering = centering, null = null,
    heterogeneity_test = heterogeneity_test, refit = refit,
    direct_test = direct_test, screen = screen, stat = stat,
    het_stat = het_stat, penalty = penalty, use_nearPD = use_nearPD,
    inference = inference, split_frac = split_frac, split_seed = split_seed,
    allow_correlated_theta = allow_correlated_theta
  )
  if (!conv_n) stop("No converged bootstrap fits")

  es <- data.frame(
    base$edges[, c("item_i", "item_j")],
    final_frequency = freq_conv / conv_n,
    final_frequency_admissible = if (adm_n > 0L) freq_adm / adm_n else rep(NA_real_, nrow(base$edges)),
    stringsAsFactors = FALSE
  )
  for (cr in criteria) es[[paste0("stable_", cr * 100)]] <- es$final_frequency >= cr
  list(
    edge_stability = es,
    replications = do.call(rbind, summ),
    baseline = base,
    n_converged = conv_n,
    n_admissible = adm_n,
    resample_unit = if (has_cluster) "cluster" else "person",
    cluster_mode = if (has_cluster) cluster_mode else NA_character_
  )
}
