# Empirical Analysis 3 (v4 - Online Supplement S6): IMPACT Multidimensional Scale (N = 976, p = 37)
# Adds X11SK-removed sensitivity analysis (p = 36, 200-rep bootstrap), explicit 218 vs 216
# MG-CFA exceedance counts, and verified quantile tertile sizes (340 / 335 / 301).
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(dirname(script_dir), "simulations", "sim_helpers_v4.R"))
source(file.path(script_dir, "mg_lid_comparator.R"))

data_dir <- resolve_data_dir()
out_dir <- file.path(REV_ROOT, "analysis", "empirical")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
n_cores <- analysis_workers()

d <- read.csv(file.path(data_dir, "Impact.csv"), check.names = FALSE)
d <- d[, nzchar(trimws(names(d)))]
names(d) <- paste0("X", names(d))
Xi <- as.matrix(d)
stopifnot(all(dim(Xi) == c(976, 37)), sum(Xi > 5, na.rm = TRUE) == 7)
Xi[Xi > 5] <- NA

Z <- rowSums(Xi, na.rm = TRUE)
c12 <- quantile(Z, c(1/3, 2/3))
gi <- factor(cut(Z, c(-Inf, c12[1], c12[2], Inf), labels = c("Low", "Medium", "High")))
tertile_df <- as.data.frame(table(tertile = gi), stringsAsFactors = FALSE)
names(tertile_df) <- c("tertile", "N")
write.csv(tertile_df, file.path(out_dir, "IMPACT_tertile_counts.csv"), row.names = FALSE)
cat("=== IMPACT Tertile Sizes (tied total-score quantile cuts) ===\n")
print(tertile_df, row.names = FALSE)

build_impact_model <- function(cols) {
  suf <- sub("^X[0-9]+", "", cols)
  smap <- split(cols, factor(suf, levels = c("TS", "SK", "C", "PG", "CT")))
  paste(vapply(names(smap), function(s) paste0(s, " =~ ", paste(smap[[s]], collapse = " + ")), ""), collapse = "\n")
}

mod37 <- build_impact_model(colnames(Xi))
cols36 <- setdiff(colnames(Xi), "X11SK")
Xi36 <- Xi[, cols36, drop = FALSE]
mod36 <- build_impact_model(cols36)

# 1. Explicit 218 vs 216 MG-CFA exceedance counts
cmp_imp <- mg_lid_comparator(data = as.data.frame(cbind(Xi, group = gi)), items = colnames(Xi),
                             group = "group", ordered = FALSE, estimator = "MLR",
                             model = mod37, res_cutoffs = c(.10, .20), verbose = FALSE)
bp <- cmp_imp$by_pair
n_any_10 <- sum(bp$n_flag_mag10 > 0L)
n_some_10 <- sum(bp$class_mag10 == "group-specific")
n_all_10  <- sum(bp$class_mag10 == "consistent")
n_any_20 <- sum(bp$n_flag_mag20 > 0L)
n_some_20 <- sum(bp$class_mag20 == "group-specific")
mg_counts <- data.frame(
  total_pairs = nrow(bp),
  any_group_gt_10 = n_any_10, some_but_not_all_gt_10 = n_some_10, all_groups_gt_10 = n_all_10,
  any_group_gt_20 = n_any_20, some_but_not_all_gt_20 = n_some_20
)
args_cli <- commandArgs(trailingOnly = TRUE)
only_mgcfa <- any(args_cli == "--only-mgcfa")
write.csv(mg_counts, file.path(out_dir, "IMPACT_mgcfa_218_vs_216.csv"), row.names = FALSE)
cat("=== 1. IMPACT MG-CFA Exact Counts (218 any vs 216 group-specific) ===\n")
print(mg_counts, row.names = FALSE)
if (only_mgcfa) quit(save = "no", status = 0L)

# 2. Primary 0.4.0 screens (p=37 vs p=36 X11SK-removed) at B = 20,000
cat("\n=== 2. IMPACT p=37 vs p=36 (X11SK removed) Screens (B=20,000) ===\n")
run_imp <- function(Xdat, mod, tag, B = 20000L) {
  r_p <- suppressWarnings(group_aware_lid(
    Xdat, gi, model = mod, B = B, seed = 42L,
    heterogeneity_test = TRUE, screen = "pooled", stat = "wTO",
    het_stat = "wTO_dev", penalty = "none"
  ))
  r_hs <- suppressWarnings(group_aware_lid(
    Xdat, gi, model = mod, B = B, seed = 42L,
    heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", penalty = "none", inference = "split_sample"
  ))
  write.csv(r_p$edges,  file.path(out_dir, paste0("IMPACT_", tag, "_pooled_wTO_edges.csv")), row.names = FALSE)
  write.csv(r_hs$edges, file.path(out_dir, paste0("IMPACT_", tag, "_hybrid_split_edges.csv")), row.names = FALSE)
  data.frame(
    spec = tag, p = ncol(Xdat),
    pooled_BH = r_p$n_bh, pooled_E0 = r_p$n_E0,
    pooled_het = if (!is.null(r_p$heterogeneity)) sum(r_p$heterogeneity$het_BH) else 0L,
    pooled_E0_pairs = paste(r_p$edges$item_i[r_p$edges$E0], r_p$edges$item_j[r_p$edges$E0], sep = "--", collapse = "; "),
    hsplit_E0 = r_hs$n_E0,
    hsplit_het = if (!is.null(r_hs$heterogeneity)) sum(r_hs$heterogeneity$het_BH) else 0L,
    stringsAsFactors = FALSE
  )
}
s37 <- run_imp(Xi,   mod37, "p37_full",    B = 20000L)
s36 <- run_imp(Xi36, mod36, "p36_noX11SK", B = 20000L)
imp_comp <- rbind(s37, s36)
write.csv(imp_comp, file.path(out_dir, "IMPACT_X11SK_screen_comparison.csv"), row.names = FALSE)
print(imp_comp, row.names = FALSE)

# 3. Parallel 200-rep Bootstrap on X11SK-removed (p=36, B=10,000, seed=880000) vs archived p=37 (157/200 admissible)
cat("\n=== 3. IMPACT X11SK-Removed 200-Rep Bootstrap (B=10,000) ===\n")
t0 <- Sys.time()
gidx <- split(seq_len(nrow(Xi36)), gi)
out_l <- parallel::mclapply(seq_len(200L), function(r) {
  set.seed(880000L + r)
  idx <- unlist(lapply(gidx, function(ix) biasawareLID:::.safe_sample(ix, length(ix), TRUE)), use.names = FALSE)
  res <- tryCatch(suppressWarnings(group_aware_lid(
    Xi36[idx, , drop = FALSE], gi[idx], model = mod36, B = 10000L, q = .05, tau = .10,
    floor = .90, seed = 880000L + 100000L + r, penalty = "retention"
  )), error = function(e) NULL)
  if (is.null(res)) {
    return(list(row = data.frame(rep = r, ok = FALSE, converged = FALSE, post_check = FALSE,
                                 n_bh = NA_integer_, n_E0 = NA_integer_, n_final = NA_integer_),
                fin = NULL))
  }
  cv <- isTRUE(tryCatch(lavInspect(res$fit, "converged"), error = function(e) FALSE))
  pk <- isTRUE(tryCatch(lavInspect(res$fit, "post.check"), error = function(e) FALSE))
  list(row = data.frame(rep = r, ok = cv, converged = cv, post_check = pk,
                        n_bh = res$n_bh, n_E0 = res$n_E0, n_final = res$n_final),
       fin = as.integer(res$edges$final))
}, mc.cores = n_cores)

summ36 <- do.call(rbind, lapply(out_l, `[[`, "row"))
base36 <- suppressWarnings(group_aware_lid(
  Xi36, gi, model = mod36, B = 10000L, q = .05, tau = .10, floor = .90, seed = 880000L, penalty = "retention"
))
cv_i <- which(summ36$converged); ad_i <- which(summ36$converged & summ36$post_check)
mat_cv <- do.call(cbind, lapply(out_l[cv_i], `[[`, "fin"))
mat_ad <- if (length(ad_i)) do.call(cbind, lapply(out_l[ad_i], `[[`, "fin")) else NULL
es36 <- data.frame(
  base36$edges[, c("item_i", "item_j")],
  baseline_final = base36$edges$final,
  final_frequency = rowMeans(mat_cv),
  final_frequency_admissible = if (!is.null(mat_ad)) rowMeans(mat_ad) else NA_real_,
  stringsAsFactors = FALSE
)
es36 <- es36[order(-es36$final_frequency), ]
write.csv(summ36, file.path(out_dir, "IMPACT_noX11SK_boot_replications.csv"), row.names = FALSE)
write.csv(es36,   file.path(out_dir, "IMPACT_noX11SK_boot_edge_stability.csv"), row.names = FALSE)
cat(sprintf("[IMPACT noX11SK] %.1fs | converged=%d/200 | admissible=%d/200 (vs 157/200 with X11SK)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), length(cv_i), length(ad_i)))
print(head(es36, 8), row.names = FALSE)
