# Portable simulation helpers for Revision_v4 (biasawareLID >= 0.4.0)
resolve_revision_root <- function() {
  env_root <- Sys.getenv("BIASAWARE_ROOT", unset = "")
  if (nzchar(env_root) && dir.exists(env_root)) {
    return(normalizePath(env_root, winslash = "/", mustWork = FALSE))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    raw_file <- gsub("~\\+~", " ", sub("^--file=", "", file_arg[1]))
    script_dir <- dirname(normalizePath(raw_file, winslash = "/", mustWork = FALSE))
    # Walk upward until we find directory containing biasawareLID or analysis
    cur <- script_dir
    for (k in seq_len(6)) {
      if (dir.exists(file.path(cur, "biasawareLID")) || dir.exists(file.path(cur, "analysis"))) {
        return(cur)
      }
      parent <- dirname(cur)
      if (identical(parent, cur)) break
      cur <- parent
    }
  }
  cur <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (k in seq_len(6)) {
    if (dir.exists(file.path(cur, "biasawareLID")) || dir.exists(file.path(cur, "analysis"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  stop("Cannot locate project root; set BIASAWARE_ROOT environment variable.")
}

REV_ROOT <- resolve_revision_root()
RLIB_DIR <- file.path(REV_ROOT, "r_lib")
if (dir.exists(RLIB_DIR)) .libPaths(c(RLIB_DIR, .libPaths()))

suppressPackageStartupMessages({
  library(biasawareLID)
  library(lavaan)
  library(Matrix)
  library(parallel)
})
stopifnot(packageVersion("biasawareLID") >= "0.4.0")

SIM_OUT_DIR <- file.path(REV_ROOT, "analysis", "simulations")
ARCHIVED_DIR <- file.path(REV_ROOT, "analysis", "archived")
dir.create(SIM_OUT_DIR, showWarnings = FALSE, recursive = TRUE)

resolve_data_dir <- function() {
  cli <- commandArgs(trailingOnly = TRUE)
  raw_flag <- grep("^--raw-data-dir=", cli, value = TRUE)
  if (length(raw_flag) > 0L) {
    cand0 <- normalizePath(sub("^--raw-data-dir=", "", raw_flag[1]), winslash = "/", mustWork = FALSE)
    if (nzchar(cand0) && dir.exists(cand0)) return(cand0)
  }
  env_raw <- Sys.getenv("BIASAWARE_RAW_DATA_DIR", unset = "")
  if (nzchar(env_raw) && dir.exists(env_raw)) return(normalizePath(env_raw, winslash = "/", mustWork = FALSE))
  env_d <- Sys.getenv("BIASAWARE_DATA_DIR", unset = "")
  if (nzchar(env_d) && dir.exists(env_d)) return(normalizePath(env_d, winslash = "/", mustWork = FALSE))
  cand1 <- file.path(dirname(REV_ROOT), "hepsi")
  if (dir.exists(cand1)) return(normalizePath(cand1, winslash = "/", mustWork = FALSE))
  cand2 <- file.path(REV_ROOT, "data")
  if (dir.exists(cand2)) return(normalizePath(cand2, winslash = "/", mustWork = FALSE))
  stop("Raw data directory not found; pass --raw-data-dir=... or set BIASAWARE_RAW_DATA_DIR.")
}

canon <- function(i, j) {
  paste(pmin(as.character(i), as.character(j)),
        pmax(as.character(i), as.character(j)), sep = "--")
}

to_dichotomous <- function(x) {
  as.integer(x > stats::median(x, na.rm = TRUE))
}

to_polytomous5 <- function(x) {
  xj <- x + stats::rnorm(length(x), sd = 1e-6)
  br <- stats::quantile(xj, probs = seq(0, 1, length.out = 6), na.rm = TRUE)
  br <- unique(br)
  while (length(br) < 6) br <- sort(unique(c(br, br + 1e-6 * seq_along(br))))
  as.integer(cut(xj, breaks = br, include.lowest = TRUE))
}

wilson_ci <- function(k, n, z = 1.959964) {
  if (is.na(n) || n <= 0) return(c(lower = NA_real_, upper = NA_real_))
  p <- k / n
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- (z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n)) / denom
  c(lower = max(0, center - half), upper = min(1, center + half))
}

#' Score a biasaware_lid object against planted consistent (cs) and group-specific (gs) pairs
score_lid_v3 <- function(res, cs_pairs = character(0), gs_pairs = character(0),
                         use_col = "E0") {
  e <- res$edges
  ekey <- canon(e$item_i, e$item_j)
  m_pairs <- nrow(e)
  true_pairs <- c(cs_pairs, gs_pairs)

  sel <- as.logical(e[[use_col]])
  planted <- ekey %in% true_pairs
  cs_mask <- ekey %in% cs_pairs
  gs_mask <- ekey %in% gs_pairs

  tp <- sum(sel & planted)
  fp <- sum(sel & !planted)
  n_sel <- tp + fp

  tp_cs <- sum(sel & cs_mask)
  tp_gs <- sum(sel & gs_mask)

  gs_in_E0 <- sum(e$E0 & gs_mask)
  cs_in_E0 <- sum(e$E0 & cs_mask)

  het <- res$heterogeneity
  het_gs <- 0L
  het_cs_false <- 0L
  het_nonplanted_false <- 0L
  n_tested <- 0L
  if (!is.null(het) && nrow(het) > 0L) {
    n_tested <- nrow(het)
    hkey <- canon(het$item_i, het$item_j)
    het_gs <- sum(het$het_BH & (hkey %in% gs_pairs))
    het_cs_false <- sum(het$het_BH & (hkey %in% cs_pairs))
    het_nonplanted_false <- sum(het$het_BH & !(hkey %in% true_pairs))
  }
  het_fp_total <- het_cs_false + het_nonplanted_false
  het_total <- het_gs + het_fp_total
  n_non_gs <- m_pairs - length(gs_pairs)

  n_true <- length(true_pairs)
  n_cs <- length(cs_pairs)
  n_gs <- length(gs_pairs)

  data.frame(
    n_bh = res$n_bh,
    n_E0 = res$n_E0,
    n_final = res$n_final,
    tp = tp,
    fp = fp,
    recall = if (n_true > 0L) tp / n_true else NA_real_,
    precision = if (n_sel > 0L) tp / n_sel else NA_real_,
    fdr = if (n_sel > 0L) fp / n_sel else 0,
    recall_cs = if (n_cs > 0L) tp_cs / n_cs else NA_real_,
    recall_gs = if (n_gs > 0L) tp_gs / n_gs else NA_real_,
    gs_in_E0 = gs_in_E0,
    cs_in_E0 = cs_in_E0,
    n_het_tested = n_tested,
    het_gs = het_gs,
    het_cs_false = het_cs_false,
    het_nonplanted_false = het_nonplanted_false,
    het_fp_total = het_fp_total,
    het_total_flags = het_total,
    het_cond_gs = if (gs_in_E0 > 0L) het_gs / gs_in_E0 else NA_real_,
    het_overall_gs = if (n_gs > 0L) het_gs / n_gs else NA_real_,
    het_precision = if (het_total > 0L) het_gs / het_total else NA_real_,
    het_fdr = if (het_total > 0L) het_fp_total / het_total else 0,
    het_specificity = if (n_non_gs > 0L) 1 - (het_fp_total / n_non_gs) else NA_real_,
    het_false_cs_rate = if (n_cs > 0L) het_cs_false / n_cs else NA_real_,
    het_nonplanted_any = het_nonplanted_false > 0L,
    het_false_any = het_fp_total > 0L,
    any_bh = res$n_bh > 0L,
    any_sel = n_sel > 0L,
    any_het = het_total > 0L,
    stringsAsFactors = FALSE
  )
}

summarize_with_ci <- function(df, group_cols, metric_cols = NULL) {
  if (is.null(metric_cols)) {
    metric_cols <- names(df)[vapply(df, function(x) is.numeric(x) || is.logical(x), logical(1))]
    metric_cols <- setdiff(metric_cols, c(group_cols, "rep", "seed", "cid"))
  }
  keys <- if (length(group_cols) == 1L) {
    as.character(df[[group_cols]])
  } else {
    do.call(paste, c(df[group_cols], sep = "||"))
  }
  sp <- split(seq_len(nrow(df)), keys)
  rows <- lapply(sp, function(idx) {
    sub <- df[idx, , drop = FALSE]
    out <- sub[1L, group_cols, drop = FALSE]
    out$n_reps <- nrow(sub)
    for (mc in metric_cols) {
      v <- as.numeric(sub[[mc]])
      n_ok <- sum(!is.na(v))
      m <- if (n_ok > 0) mean(v, na.rm = TRUE) else NA_real_
      s <- if (n_ok > 1) stats::sd(v, na.rm = TRUE) else NA_real_
      se <- if (n_ok > 1) s / sqrt(n_ok) else NA_real_
      out[[paste0(mc, "_n")]] <- n_ok
      out[[paste0(mc, "_mean")]] <- m
      out[[paste0(mc, "_sd")]] <- s
      out[[paste0(mc, "_se")]] <- se
      if (is.logical(sub[[mc]])) {
        wci <- wilson_ci(sum(v, na.rm = TRUE), n_ok)
        out[[paste0(mc, "_ci_low")]] <- wci[["lower"]]
        out[[paste0(mc, "_ci_high")]] <- wci[["upper"]]
      }
    }
    out
  })
  res <- do.call(rbind, rows)
  rownames(res) <- NULL
  res
}

# Fork-based mclapply requires a positive worker count. On Windows it is serial.
analysis_workers <- function(detected = tryCatch(parallel::detectCores(), error = function(e) NA_integer_),
                             platform = .Platform$OS.type) {
  if (identical(platform, "windows") || length(detected) != 1L ||
      !is.numeric(detected) || !is.finite(detected) || detected <= 3L) return(1L)
  as.integer(min(8, detected - 2))
}
