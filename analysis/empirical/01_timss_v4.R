# Empirical Analysis 1 (v4): TIMSS 2019 Grade 8 Mathematics Attitude (N = 4,800, p = 9)
# Portable script using biasawareLID >= 0.4.1; supports whole-school & person bootstraps,
# split-sample confirmation, 1-pair student held-out validation, and 134/134 school-disjoint CV.
args_cli <- commandArgs(trailingOnly = TRUE)
targeted_only <- any(args_cli == "--targeted-only")
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(dirname(script_dir), "simulations", "sim_helpers_v4.R"))

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(qgraph)
  library(EGAnet)
})

data_dir <- resolve_data_dir()
out_dir <- file.path(REV_ROOT, "analysis", "empirical")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
n_cores <- analysis_workers()

items <- paste0("BSBM19", LETTERS[1:9])
timss_raw <- read_sav(
  file.path(data_dir, "bsgusam7.sav"),
  col_select = matches("^(BSBM19[A-I]|ITSEX|BSBG04|IDSCHOOL|TOTWGT|HOUWGT)$")
)

df_prep <- timss_raw |>
  rename(Gender = ITSEX, Books = BSBG04)
for (v in c(items, "Gender", "Books")) {
  df_prep[[v]] <- as.numeric(df_prep[[v]])
  df_prep[[v]][df_prep[[v]] < 0] <- NA
}
df_cc <- df_prep |>
  filter(!is.na(Gender), !is.na(Books), !is.na(IDSCHOOL)) |>
  mutate(
    SES = case_when(Books <= 2 ~ "Low", Books <= 3 ~ "Middle", TRUE ~ "High"),
    Gender_label = ifelse(Gender == 1, "Female", "Male"),
    Group = factor(paste(Gender_label, SES, sep = "_"),
                   levels = c("Female_High", "Female_Low", "Female_Middle",
                              "Male_High", "Male_Low", "Male_Middle"))
  ) |>
  filter(if_all(all_of(items), ~ !is.na(.)))

set.seed(2025L)
df_t <- df_cc |>
  group_by(Group) |>
  slice_sample(n = 800, replace = FALSE) |>
  ungroup()
df_t$Group <- factor(as.character(df_t$Group))
df_t$Gender <- factor(df_t$Gender_label, levels = c("Female", "Male"))
df_t$SES <- factor(df_t$SES, levels = c("Low", "Middle", "High"))
df_t$IDSCHOOL <- factor(df_t$IDSCHOOL)
df_t$TOTWGT <- as.numeric(df_t$TOTWGT)
df_t$HOUWGT <- as.numeric(df_t$HOUWGT)

Xt <- as.matrix(df_t[, items])
storage.mode(Xt) <- "double"
gt <- df_t$Group
cl_t <- df_t$IDSCHOOL
cat(sprintf("TIMSS analytic N = %d across %d groups and %d schools (clusters).\n",
            nrow(Xt), nlevels(gt), nlevels(cl_t)))

m1_t <- paste0("F1 =~ ", paste(items, collapse = " + "))
m2_t <- "Pos =~ BSBM19A + BSBM19D + BSBM19F + BSBM19G
Neg =~ BSBM19B + BSBM19C + BSBM19E + BSBM19H + BSBM19I"
mb_t <- "Gen =~ BSBM19A + BSBM19B + BSBM19C + BSBM19D + BSBM19E + BSBM19F + BSBM19G + BSBM19H + BSBM19I
Neg =~ BSBM19B + BSBM19C + BSBM19E + BSBM19H + BSBM19I
Gen ~~ 0*Neg"

# ==============================================================================
# 1. Primary 0.4.0 Screening (in_sample + split_sample confirmation, B=20,000)
# ==============================================================================
cat("\n=== 1. TIMSS 0.4.0 Screening Suite (B=20,000) ===\n")
t_runs <- list()
run_timss_spec <- function(mlbl, syn, vlbl, screen, stat, het_stat, inference = "in_sample", B = 20000L) {
  res <- suppressWarnings(group_aware_lid(
    Xt, gt, model = syn, B = B, seed = 42L,
    heterogeneity_test = TRUE, screen = screen, stat = stat,
    het_stat = het_stat, penalty = "none", inference = inference
  ))
  fn <- paste0("TIMSS_", mlbl, "_", vlbl)
  write.csv(res$edges, file.path(out_dir, paste0(fn, "_edges.csv")), row.names = FALSE)
  if (!is.null(res$heterogeneity)) {
    write.csv(res$heterogeneity, file.path(out_dir, paste0(fn, "_het.csv")), row.names = FALSE)
  }
  n_het <- if (!is.null(res$heterogeneity)) sum(res$heterogeneity$het_BH) else 0L
  het_p <- if (n_het > 0L) {
    h <- res$heterogeneity[res$heterogeneity$het_BH, ]
    paste(h$item_i, h$item_j, sep = "--", collapse = "; ")
  } else ""
  e0_p <- paste(res$edges$item_i[res$edges$E0], res$edges$item_j[res$edges$E0], sep = "--", collapse = "; ")
  t_runs[[length(t_runs) + 1L]] <<- data.frame(
    model = mlbl, variant = vlbl, inference = inference, screen = screen, stat = stat,
    het_stat = het_stat, het_exploratory = isTRUE(res$het_exploratory),
    n_bh = res$n_bh, n_E0 = res$n_E0, n_het_BH = n_het, het_pairs = het_p,
    rev_E0 = res$reversals_E0, E0_pairs = e0_p, stringsAsFactors = FALSE
  )
  res
}

if (!targeted_only) {
for (ms in list(list(l = "1F", s = m1_t), list(l = "Bifactor", s = mb_t), list(l = "2F", s = m2_t))) {
  run_timss_spec(ms$l, ms$s, "pooled_wTO_wTOdev_in",   "pooled", "wTO", "wTO_dev",       "in_sample")
  run_timss_spec(ms$l, ms$s, "pooled_Q3_Q3wz_in",      "pooled", "Q3",  "Q3_weighted_z", "in_sample")
  run_timss_spec(ms$l, ms$s, "hybrid_wTO_wTOdev_in",   "hybrid", "wTO", "wTO_dev",       "in_sample")
  run_timss_spec(ms$l, ms$s, "hybrid_Q3_Q3wz_in",      "hybrid", "Q3",  "Q3_weighted_z", "in_sample")
  run_timss_spec(ms$l, ms$s, "hybrid_Q3_Q3wz_split",   "hybrid", "Q3",  "Q3_weighted_z", "split_sample")
  run_timss_spec(ms$l, ms$s, "hybrid_wTO_wTOdev_split","hybrid", "wTO", "wTO_dev",       "split_sample")
}
t_summ <- do.call(rbind, t_runs)
write.csv(t_summ, file.path(out_dir, "TIMSS_v3_screening_summary.csv"), row.names = FALSE)
print(t_summ[, c("model", "variant", "n_bh", "n_E0", "n_het_BH", "het_exploratory", "E0_pairs")], row.names = FALSE)
}

# ==============================================================================
# 2. Person-Level, Within-Group School & Whole-School Bootstraps (200 reps each)
# ==============================================================================
cat("\n=== 2. TIMSS Bootstraps (200 reps) ===\n")
run_boot_parallel <- function(X, group, model, label, cluster = NULL,
                              cluster_mode = c("whole", "within_group"),
                              reps = 200L, B = 2000L, seed = 880000L) {
  cluster_mode <- match.arg(cluster_mode)
  t0 <- Sys.time()
  X <- as.matrix(X); group <- factor(group)
  gidx <- split(seq_len(nrow(X)), group)
  has_cl <- !is.null(cluster)
  nested_cl <- if (has_cl) all(rowSums(table(factor(cluster), group) > 0L) <= 1L) else FALSE
  if (has_cl) {
    if (identical(cluster_mode, "whole") && !nested_cl) {
      all_cl <- split(seq_len(nrow(X)), factor(cluster), drop = TRUE)
    } else {
      g_cl <- lapply(gidx, function(ix) split(ix, factor(cluster[ix]), drop = TRUE))
    }
  }

  out_l <- parallel::mclapply(seq_len(reps), function(r) {
    set.seed(seed + r)
    idx <- if (has_cl) {
      if (identical(cluster_mode, "whole") && !nested_cl) {
        dr <- biasawareLID:::.safe_sample(seq_along(all_cl), length(all_cl), TRUE)
        unlist(all_cl[dr], use.names = FALSE)
      } else {
        unlist(lapply(g_cl, function(cl_l) {
          dr <- biasawareLID:::.safe_sample(seq_along(cl_l), length(cl_l), TRUE)
          unlist(cl_l[dr], use.names = FALSE)
        }), use.names = FALSE)
      }
    } else {
      unlist(lapply(gidx, function(ix) biasawareLID:::.safe_sample(ix, length(ix), TRUE)), use.names = FALSE)
    }
    res <- tryCatch(suppressWarnings(group_aware_lid(
      X[idx, , drop = FALSE], droplevels(group[idx]), model = model, B = B, q = .05, tau = .10,
      seed = seed + 100000L + r, penalty = "none"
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

  summ <- do.call(rbind, lapply(out_l, `[[`, "row"))
  base <- suppressWarnings(group_aware_lid(X, group, model = model, B = B, q = .05, tau = .10,
                                           seed = seed, penalty = "none"))
  cv_i <- which(summ$converged); ad_i <- which(summ$converged & summ$post_check)
  mat_cv <- do.call(cbind, lapply(out_l[cv_i], `[[`, "fin"))
  mat_ad <- if (length(ad_i)) do.call(cbind, lapply(out_l[ad_i], `[[`, "fin")) else NULL
  es <- data.frame(
    base$edges[, c("item_i", "item_j")],
    baseline_final = base$edges$final,
    final_frequency = rowMeans(mat_cv),
    final_frequency_admissible = if (!is.null(mat_ad)) rowMeans(mat_ad) else NA_real_,
    resample_unit = if (has_cl) "cluster" else "person",
    cluster_mode = if (has_cl) cluster_mode else NA_character_,
    stringsAsFactors = FALSE
  )
  es$stable_80 <- es$final_frequency >= 0.80
  es$stable_90 <- es$final_frequency >= 0.90
  es <- es[order(-es$final_frequency), ]
  write.csv(es, file.path(out_dir, paste0("TIMSS_", label, "_boot_edge_stability.csv")), row.names = FALSE)
  write.csv(summ, file.path(out_dir, paste0("TIMSS_", label, "_boot_replications.csv")), row.names = FALSE)
  cat(sprintf("[%s] %.1fs | conv=%d/%d | adm=%d/%d | >=80%%=%d | >=90%%=%d\n",
              label, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              length(cv_i), reps, length(ad_i), reps, sum(es$stable_80), sum(es$stable_90)))
  es
}

if (!targeted_only) {
  es_1f_p <- run_boot_parallel(Xt, gt, m1_t, "1F_person",        cluster = NULL, B = 2000L)
  es_1f_c <- run_boot_parallel(Xt, gt, m1_t, "1F_cluster",       cluster = cl_t, cluster_mode = "within_group", B = 2000L)
  es_bf_p <- run_boot_parallel(Xt, gt, mb_t, "Bifactor_person",  cluster = NULL, B = 2000L)
  es_bf_c <- run_boot_parallel(Xt, gt, mb_t, "Bifactor_cluster", cluster = cl_t, cluster_mode = "within_group", B = 2000L)
}
es_1f_ws <- run_boot_parallel(Xt, gt, m1_t, "1F_wholeschool",       cluster = cl_t, cluster_mode = "whole", B = 2000L)
es_bf_ws <- run_boot_parallel(Xt, gt, mb_t, "Bifactor_wholeschool", cluster = cl_t, cluster_mode = "whole", B = 2000L)

# ==============================================================================
# 3. 50/50 Student-Level (Discovery-Selected 1-Pair) & School-Disjoint CFA CV
# ==============================================================================
cat("\n=== 3. TIMSS Split-Sample & School-Disjoint Downstream CFA Validation ===\n")
set.seed(2026L)
gidx_t <- split(seq_len(nrow(df_t)), df_t$Group)
D_t <- sort(unlist(lapply(gidx_t, function(ix) sample(ix, length(ix) %/% 2L)), use.names = FALSE))
C_t <- setdiff(seq_len(nrow(df_t)), D_t)

# Check school overlap in student-level split
sh_stu <- length(intersect(unique(cl_t[D_t]), unique(cl_t[C_t])))
cat(sprintf("Student-level 50/50 split shared schools: %d / %d\n", sh_stu, nlevels(cl_t)))

# Discovery screen on D_t determines strictly which E0 pairs are freed in HeldOut
disc_screen <- suppressWarnings(group_aware_lid(
  Xt[D_t, , drop = FALSE], droplevels(gt[D_t]), model = mb_t, B = 5000L, seed = 2026L, penalty = "none"
))
disc_e0 <- disc_screen$edges[disc_screen$edges$E0, c("item_i", "item_j", "wTO", "Q3_star_signed", "p_adj")]
cat("Student-Discovery (n=2400) Bifactor E0 pairs:\n")
print(disc_e0, row.names = FALSE)
mb_t_disc <- paste(c(mb_t, paste(disc_e0$item_i, "~~", disc_e0$item_j)), collapse = "\n")

# School-disjoint 50/50 split (134 vs 134 unique schools, 0 overlap)
set.seed(2027L)
u_sch <- levels(cl_t)
d_sch_ids <- sample(u_sch, length(u_sch) %/% 2L)
D_sch <- which(cl_t %in% d_sch_ids)
C_sch <- which(!(cl_t %in% d_sch_ids))
sh_dis <- length(intersect(unique(cl_t[D_sch]), unique(cl_t[C_sch])))
cat(sprintf("School-disjoint 134/134 split: D n=%d, C n=%d, shared schools=%d\n",
            length(D_sch), length(C_sch), sh_dis))

write.csv(data.frame(
  split_type = c("student_50_50", "school_disjoint_134_134"),
  shared_schools = c(sh_stu, sh_dis),
  total_schools = c(nlevels(cl_t), nlevels(cl_t)),
  n_disc = c(length(D_t), length(D_sch)),
  n_hold = c(length(C_t), length(C_sch))
), file.path(out_dir, "TIMSS_split_school_overlap_v4.csv"), row.names = FALSE)

disc_sch_screen <- suppressWarnings(group_aware_lid(
  Xt[D_sch, , drop = FALSE], droplevels(gt[D_sch]), model = mb_t, B = 5000L, seed = 2027L, penalty = "none"
))
sch_e0 <- disc_sch_screen$edges[disc_sch_screen$edges$E0, c("item_i", "item_j", "wTO", "Q3_star_signed", "p_adj")]
cat("School-Disjoint Discovery (134 schools) Bifactor E0 pairs:\n")
print(sch_e0, row.names = FALSE)
mb_t_sch <- paste(c(mb_t, paste(sch_e0$item_i, "~~", sch_e0$item_j)), collapse = "\n")

mb_t_3pair <- paste0(mb_t, "\nBSBM19E ~~ BSBM19I\nBSBM19B ~~ BSBM19C\nBSBM19B ~~ BSBM19I")

eval_downstream <- function(df_sub, free_syn, split_lbl, pairs_lbl) {
  fb0 <- cfa(mb_t,     data = df_sub, estimator = "MLR", missing = "fiml", std.lv = TRUE)
  fb1 <- cfa(free_syn, data = df_sub, estimator = "MLR", missing = "fiml", std.lv = TRUE)
  lrt <- lavTestLRT(fb0, fb1)
  fm0 <- fitMeasures(fb0, c("chisq.scaled", "df.scaled", "cfi.robust", "tli.robust", "rmsea.robust", "srmr"))
  fm1 <- fitMeasures(fb1, c("chisq.scaled", "df.scaled", "cfi.robust", "tli.robust", "rmsea.robust", "srmr"))
  fs0 <- lavPredict(fb0, method = "Bartlett"); fs1 <- lavPredict(fb1, method = "Bartlett")
  data.frame(
    split = split_lbl, freed_pairs = pairs_lbl, N = nrow(df_sub),
    base_chi2 = fm0["chisq.scaled"], base_cfi = fm0["cfi.robust"], base_tli = fm0["tli.robust"],
    base_rmsea = fm0["rmsea.robust"], base_srmr = fm0["srmr"],
    free_chi2 = fm1["chisq.scaled"], free_cfi = fm1["cfi.robust"], free_tli = fm1["tli.robust"],
    free_rmsea = fm1["rmsea.robust"], free_srmr = fm1["srmr"],
    delta_chi2 = lrt[2, "Chisq diff"], delta_df = lrt[2, "Df diff"], delta_p = lrt[2, "Pr(>Chisq)"],
    r_Gen_Bartlett = cor(fs0[, "Gen"], fs1[, "Gen"]),
    r_Neg_Bartlett = cor(fs0[, "Neg"], fs1[, "Neg"]),
    stringsAsFactors = FALSE
  )
}

disc_p_lbl <- paste(disc_e0$item_i, disc_e0$item_j, sep = "--", collapse = "; ")
sch_p_lbl  <- paste(sch_e0$item_i,  sch_e0$item_j,  sep = "--", collapse = "; ")

ds_v4 <- rbind(
  eval_downstream(df_t[D_t, ],   mb_t_disc,  "Student_Discovery_1pair",    disc_p_lbl),
  eval_downstream(df_t[C_t, ],   mb_t_disc,  "Student_HeldOut_1pair",      disc_p_lbl),
  eval_downstream(df_t[D_sch, ], mb_t_sch,   "SchoolDisjoint_Discovery",   sch_p_lbl),
  eval_downstream(df_t[C_sch, ], mb_t_sch,   "SchoolDisjoint_HeldOut",     sch_p_lbl),
  eval_downstream(df_t,          mb_t_3pair, "Full_Sample_3pair_Exploratory", "BSBM19E--BSBM19I; BSBM19B--BSBM19C; BSBM19B--BSBM19I")
)
write.csv(ds_v4, file.path(out_dir, "TIMSS_downstream_split_cv_v4.csv"), row.names = FALSE)
print(ds_v4[, c("split", "freed_pairs", "N", "delta_chi2", "delta_df", "delta_p", "base_cfi", "free_cfi", "r_Gen_Bartlett", "r_Neg_Bartlett")], row.names = FALSE)

if (!targeted_only) {
fit_u <- cfa(mb_t, data = df_t, estimator = "MLR", missing = "fiml", std.lv = TRUE)
fit_w <- cfa(mb_t, data = df_t, estimator = "MLR", missing = "fiml", std.lv = TRUE, sampling.weights = "TOTWGT")
w_norm <- df_t$TOTWGT / sum(df_t$TOTWGT)
fs_w <- lavPredict(fit_w, method = "Bartlett")
Xrw <- matrix(NA_real_, nrow(Xt), ncol(Xt), dimnames = list(NULL, colnames(Xt)))
for (j in seq_len(ncol(Xt))) Xrw[, j] <- resid(lm(Xt[, j] ~ fs_w, weights = w_norm))
blw <- model_baseline(fit_w, colnames(Xt))
Cw <- cov.wt(Xrw, wt = w_norm, cor = TRUE)$cor
Qw <- Cw - blw; diag(Qw) <- 0; Aw <- abs(Qw); diag(Aw) <- 0; kw <- rowSums(Aw)
Ww <- (Aw %*% Aw + Aw) / (outer(kw, kw, pmin) + 1 - Aw); diag(Ww) <- 0
res_unw <- group_aware_lid(Xt, gt, model = mb_t, B = 2000L, seed = 42L, penalty = "none")
ij_t <- which(upper.tri(Ww), arr.ind = TRUE)
wgt_cmp <- data.frame(
  pair = paste(colnames(Xt)[ij_t[, 1]], colnames(Xt)[ij_t[, 2]], sep = "--"),
  wTO_unweighted = res_unw$edges$wTO, wTO_TOTWGT = Ww[ij_t],
  Q3_unweighted = res_unw$edges$Q3_star_signed, Q3_TOTWGT = Qw[ij_t],
  stringsAsFactors = FALSE
)
write.csv(wgt_cmp, file.path(out_dir, "TIMSS_TOTWGT_sensitivity.csv"), row.names = FALSE)
cat(sprintf("\nTIMSS TOTWGT vs unweighted r: wTO = %.5f, Q3* = %.5f\n",
            cor(wgt_cmp$wTO_unweighted, wgt_cmp$wTO_TOTWGT),
            cor(wgt_cmp$Q3_unweighted, wgt_cmp$Q3_TOTWGT)))
}
