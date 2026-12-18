# Empirical Analysis 2 (v4): PISA 2022 Student-Teacher Relationships (RELATST; VNM N=5,901; MC4_bal N=16,000)
# Portable script using biasawareLID >= 0.4.1; verifies complete-case cascade (18,895 -> 18,865 -> 18,862),
# 2-indicator Bifactor C0_{4,8} = -1 diagnostic, common-split CU_1F_theta48 vs Bifactor_Neg sensitivity,
# school-disjoint 50/50 split check, and whole-school (CNTSCHID) bootstraps.
args_cli <- commandArgs(trailingOnly = TRUE)
targeted_only <- any(args_cli == "--targeted-only")
bf_ws_only    <- any(args_cli == "--bf-ws-only")
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(dirname(script_dir), "simulations", "sim_helpers_v4.R"))

suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
})

data_dir <- resolve_data_dir()
out_dir <- file.path(REV_ROOT, "analysis", "empirical")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
n_cores <- analysis_workers()

items_p <- paste0("ST267Q0", seq_len(8), "JA")
pisa_raw <- read_sav(
  file.path(data_dir, "CY08MSP_STU_QQQ.SAV"),
  col_select = matches("^(CNT$|CNTSCHID$|ST267Q0|ST004D01T$|ESCS$|W_FSTUWT$)")
)
for (v in items_p) {
  pisa_raw[[v]] <- as.numeric(pisa_raw[[v]])
  pisa_raw[[v]][pisa_raw[[v]] < 0 | pisa_raw[[v]] > 90] <- NA
}
pisa_raw$Gender <- as.numeric(pisa_raw$ST004D01T); pisa_raw$Gender[pisa_raw$Gender < 0] <- NA
pisa_raw$ESCS <- as.numeric(pisa_raw$ESCS); pisa_raw$ESCS[pisa_raw$ESCS < -90] <- NA
pisa_raw$W_FSTUWT <- as.numeric(pisa_raw$W_FSTUWT)
pisa_raw$CNTSCHID <- as.character(pisa_raw$CNTSCHID)

# 1. Exact complete-case cascade audit (18,895 items -> 18,865 ESCS -> 18,862 4-country)
n_items_cc <- sum(complete.cases(pisa_raw[, items_p]))
n_wgt_sch_cc <- sum(complete.cases(pisa_raw[, c(items_p, "Gender", "W_FSTUWT", "CNTSCHID")]))
cc_all <- pisa_raw[complete.cases(pisa_raw[, c(items_p, "Gender", "ESCS", "W_FSTUWT", "CNTSCHID")]), ]
n_escs_cc <- nrow(cc_all)
cnt_tab <- as.data.frame(table(CNT = as.character(cc_all$CNT)), stringsAsFactors = FALSE)
cnt_tab <- cnt_tab[order(-cnt_tab$Freq), ]
cnt_tab$in_four_country_design <- cnt_tab$CNT %in% c("VNM", "KHM", "GTM", "PRY")
write.csv(cnt_tab, file.path(out_dir, "PISA_country_complete_counts.csv"), row.names = FALSE)
n_4c_elig <- sum(cnt_tab$Freq[cnt_tab$in_four_country_design])
cat(sprintf("PISA cascade: 8-item complete=%d | +Gender/School/Wgt=%d | +ESCS=%d | 4-country=%d\n",
            n_items_cc, n_wgt_sch_cc, n_escs_cc, n_4c_elig))
print(cnt_tab, row.names = FALSE)

major4 <- c("VNM", "KHM", "GTM", "PRY")
p_cc <- cc_all[cc_all$CNT %in% major4, ]

vnm <- p_cc |>
  filter(CNT == "VNM") |>
  mutate(
    SES = ntile(ESCS, 3),
    SES_label = case_when(SES == 1 ~ "Low", SES == 2 ~ "Middle", TRUE ~ "High"),
    Gender_label = ifelse(Gender == 1, "Female", "Male"),
    Group = factor(paste(Gender_label, SES_label, sep = "_"),
                   levels = c("Female_Low", "Female_Middle", "Female_High",
                              "Male_Low", "Male_Middle", "Male_High"))
  )

set.seed(2025L)
mc4_bal <- p_cc |>
  mutate(CNT = factor(CNT, levels = major4)) |>
  group_by(CNT) |>
  slice_sample(n = 4000, replace = FALSE) |>
  ungroup()

Xv <- as.matrix(vnm[, items_p]); storage.mode(Xv) <- "double"; gv <- vnm$Group; clv <- factor(vnm$CNTSCHID)
Xm <- as.matrix(mc4_bal[, items_p]); storage.mode(Xm) <- "double"; gm <- mc4_bal$CNT; clm <- factor(paste(mc4_bal$CNT, mc4_bal$CNTSCHID, sep = "_"))
cat(sprintf("VNM: N=%d, schools=%d | MC4_bal: N=%d, schools=%d\n", nrow(Xv), nlevels(clv), nrow(Xm), nlevels(clm)))
cascade_df <- data.frame(
  stage = c("complete_8_items", "complete_8_items_gender_school_wgt", "complete_plus_ESCS",
            "four_country_eligible", "four_country_balanced", "vietnam_analytic"),
  N = c(n_items_cc, n_wgt_sch_cc, n_escs_cc, n_4c_elig, nrow(Xm), nrow(Xv)),
  stringsAsFactors = FALSE
)
write.csv(cascade_df, file.path(out_dir, "PISA_sample_cascade_v4.csv"), row.names = FALSE)

m1_p <- paste0("F1 =~ ", paste(items_p, collapse = " + "))
mb_p <- "Gen =~ ST267Q01JA + ST267Q02JA + ST267Q03JA + ST267Q04JA + ST267Q05JA + ST267Q06JA + ST267Q07JA + ST267Q08JA
Neg =~ w*ST267Q04JA + w*ST267Q08JA
Gen ~~ 0*Neg"
m2_p <- "Pos =~ ST267Q01JA + ST267Q02JA + ST267Q03JA + ST267Q05JA + ST267Q06JA + ST267Q07JA
Neg =~ ST267Q04JA + ST267Q08JA"
mcu_p <- paste0(m1_p, "\nST267Q04JA ~~ ST267Q08JA")

# ==============================================================================
# 2. Bifactor 2-Indicator Structural Constraint Diagnostic (C0_{4,8} = -1)
# ==============================================================================
if (!bf_ws_only) {
diag_rows <- list()
for (ds in list(list(lbl = "VNM", X = Xv), list(lbl = "MC4_bal", X = Xm))) {
  rz_b <- cfa_residualize(ds$X, mb_p)
  c0_b <- model_baseline(rz_b$fit, items_p, allow_correlated_theta = FALSE)
  cw_b <- biasawareLID:::.centered_W(rz_b$residuals, c0_b)
  diag_rows[[length(diag_rows) + 1L]] <- data.frame(
    dataset = ds$lbl,
    C0_Q04_Q08 = c0_b["ST267Q04JA", "ST267Q08JA"],
    r_res_Q04_Q08 = cw_b$C["ST267Q04JA", "ST267Q08JA"],
    Q3star_Q04_Q08 = cw_b$Q["ST267Q04JA", "ST267Q08JA"],
    wTO_Q04_Q08 = cw_b$W["ST267Q04JA", "ST267Q08JA"],
    stringsAsFactors = FALSE
  )
}
diag_df <- do.call(rbind, diag_rows)
write.csv(diag_df, file.path(out_dir, "PISA_bifactor_Q04_Q08_diagnostic.csv"), row.names = FALSE)
cat("\n=== 2-Indicator Bifactor Q04-Q08 Structural Diagnostic ===\n")
print(diag_df, row.names = FALSE)

# ==============================================================================
# 3. Correlated-Uniqueness (CU) Sensitivity Model (allowing correlated Theta_{4,8})
# ==============================================================================
run_cu_lid <- function(X, grp, model_cu, free_pair = c("ST267Q04JA", "ST267Q08JA"),
                       screen = "pooled", stat = "wTO", het_stat = "wTO_dev",
                       inference = "in_sample", B = 2000L, q = 0.05, tau = 0.10,
                       seed = 42L, split_indices = NULL) {
  X <- as.matrix(X); grp <- factor(grp); items <- colnames(X); p <- ncol(X)
  used_split <- NULL
  if (identical(inference, "split_sample")) {
    if (!is.null(split_indices)) {
      D_idx <- sort(as.integer(split_indices$discovery))
      C_idx <- sort(as.integer(split_indices$confirmation))
    } else {
      set.seed(seed + 13L)
      gidx_f <- split(seq_len(nrow(X)), grp)
      D_idx <- sort(unlist(lapply(gidx_f, function(ix) sample(ix, floor(0.5 * length(ix)))), use.names = FALSE))
      C_idx <- setdiff(seq_len(nrow(X)), D_idx)
    }
    used_split <- list(discovery = D_idx, confirmation = C_idx)
    X_d <- X[D_idx, , drop = FALSE]; g_d <- droplevels(grp[D_idx])
    X_c <- X[C_idx, , drop = FALSE]; g_c <- droplevels(grp[C_idx])
  } else {
    X_d <- X; g_d <- grp; X_c <- X; g_c <- grp
  }

  rz_d <- cfa_residualize(X_d, model_cu)
  base_d <- model_baseline(rz_d$fit, items, allow_correlated_theta = TRUE)
  obs_d <- biasawareLID:::.centered_W(rz_d$residuals, base_d)
  gd_ix <- split(seq_len(nrow(X_d)), g_d)
  cwgd <- lapply(gd_ix, function(ix) biasawareLID:::.centered_W(rz_d$residuals[ix, , drop = FALSE], base_d))
  S_d <- if (stat == "wTO") obs_d$W else obs_d$A
  T_d <- if (screen == "hybrid") {
    Reduce(function(a, b) pmax(a, b, na.rm = TRUE), c(list(S_d), lapply(cwgd, `[[`, if (stat == "wTO") "W" else "A")))
  } else S_d

  pv <- biasawareLID:::.permute_pvalues(rz_d$residuals, g_d, T_d, B, seed, screen = screen, stat = stat)
  ut <- upper.tri(T_d)
  # Mask out the freed Q04-Q08 parameter pair (leaves m = 27 residual pairs)
  fp_idx <- match(free_pair, items)
  mask_ut <- ut
  mask_ut[min(fp_idx), max(fp_idx)] <- FALSE
  S_sel <- biasawareLID:::.bh_select(pv, mask_ut, q)
  E0 <- S_sel & !is.na(T_d) & (T_d > tau)

  if (identical(inference, "split_sample")) {
    rz_c <- cfa_residualize(X_c, model_cu)
    base_c <- model_baseline(rz_c$fit, items, allow_correlated_theta = TRUE)
    obs_c <- biasawareLID:::.centered_W(rz_c$residuals, base_c)
    gc_ix <- split(seq_len(nrow(X_c)), g_c)
    cwgc <- lapply(gc_ix, function(ix) biasawareLID:::.centered_W(rz_c$residuals[ix, , drop = FALSE], base_c))
    Xres_2 <- rz_c$residuals; g_2 <- g_c; base_2 <- base_c
    W_2 <- obs_c$W; A_2 <- obs_c$A; S_2 <- if (stat == "wTO") obs_c$W else obs_c$A
  } else {
    Xres_2 <- rz_d$residuals; g_2 <- g_d; base_2 <- base_d
    W_2 <- obs_d$W; A_2 <- obs_d$A; S_2 <- S_d
  }

  het_df <- NULL
  if (sum(E0) > 0L) {
    het_df <- biasawareLID:::.heterogeneity_pvalues(
      Xres_2, g_2, S_2, E0, base_2, B, seed + 7L,
      stat = stat, het_stat = het_stat, W_obs = W_2, A_obs = A_2
    )
    m <- nrow(het_df); ps <- sort(het_df$p_het); k <- which(ps <= seq_len(m) * q / m)
    het_df$het_BH <- het_df$p_het <= (if (length(k)) ps[max(k)] else 0)
    het_df$item_i <- items[het_df$i]; het_df$item_j <- items[het_df$j]
  }
  ij <- which(mask_ut, arr.ind = TRUE)
  list(
    n_bh = sum(S_sel), n_E0 = sum(E0),
    E0_pairs = paste(items[which(E0 & mask_ut, arr.ind = TRUE)[, 1]],
                     items[which(E0 & mask_ut, arr.ind = TRUE)[, 2]], sep = "--", collapse = "; "),
    n_het_BH = if (!is.null(het_df)) sum(het_df$het_BH) else 0L,
    het_df = het_df,
    split_indices = used_split,
    theta48_cu_est = tryCatch(lavaan::parameterEstimates(rz_d$fit)[lavaan::parameterEstimates(rz_d$fit)$lhs == free_pair[1] & lavaan::parameterEstimates(rz_d$fit)$rhs == free_pair[2], "std.all"], error = function(e) NA_real_)
  )
}

# Also test MG-CFA theta_{4,8} equality directly in CU model!
test_cu_theta48_mgcfa <- function(df_sub, grp_col, free_pair = c("ST267Q04JA", "ST267Q08JA")) {
  m0 <- paste0(m1_p, "\n", free_pair[1], " ~~ c(e)*", free_pair[2]) # Wait: c(e)* across G groups needs explicit labels
  G <- nlevels(factor(df_sub[[grp_col]]))
  lbls_eq <- paste(rep("e", G), collapse = ",")
  lbls_fr <- paste(paste0("e", seq_len(G)), collapse = ",")
  m_eq <- paste0(m1_p, "\n", free_pair[1], " ~~ c(", lbls_eq, ")*", free_pair[2])
  m_fr <- paste0(m1_p, "\n", free_pair[1], " ~~ c(", lbls_fr, ")*", free_pair[2])
  f0 <- cfa(m_eq, data = df_sub, group = grp_col, group.equal = "loadings", estimator = "MLR", std.lv = TRUE)
  f1 <- cfa(m_fr, data = df_sub, group = grp_col, group.equal = "loadings", estimator = "MLR", std.lv = TRUE)
  lrt <- lavTestLRT(f0, f1)
  data.frame(chi2_diff = lrt[2, "Chisq diff"], df_diff = lrt[2, "Df diff"], p_lrt = lrt[2, "Pr(>Chisq)"])
}

# ==============================================================================
# 4. Full Screening Matrix (1F, Bifactor, CU, 2F; identical common split)
# ==============================================================================
cat("\n=== 4. PISA 0.4.2 Screening Suite (B=2,000, in_sample + split_sample) ===\n")
pisa_rows <- list()
common_rows <- list()
disjoint_rows <- list()
overlap_rows <- list()

make_school_disjoint_split <- function(grp, cl_vec, nested = FALSE, seed = 142L) {
  set.seed(seed)
  cl_c <- as.character(cl_vec)
  if (!nested) {
    us <- unique(cl_c)
    ds <- sample(us, length(us) %/% 2L)
    D_idx <- which(cl_c %in% ds)
    C_idx <- which(!(cl_c %in% ds))
  } else {
    D_idx <- integer(0); C_idx <- integer(0)
    for (g_ix in split(seq_along(grp), grp)) {
      us <- unique(cl_c[g_ix])
      ds <- sample(us, length(us) %/% 2L)
      D_idx <- c(D_idx, g_ix[cl_c[g_ix] %in% ds])
      C_idx <- c(C_idx, g_ix[!(cl_c[g_ix] %in% ds)])
    }
    D_idx <- sort(D_idx); C_idx <- sort(C_idx)
  }
  list(discovery = D_idx, confirmation = C_idx)
}

for (ds in list(list(lbl = "VNM", X = Xv, g = gv, df = vnm, gcol = "Group", cl = clv, nested = FALSE),
                list(lbl = "MC4_bal", X = Xm, g = gm, df = mc4_bal, gcol = "CNT", cl = clm, nested = TRUE))) {
  # Obtain canonical stratified student-level split from Bifactor_Neg (seed = 42)
  bf_split_ref <- suppressWarnings(group_aware_lid(
    ds$X, ds$g, model = mb_p, B = 2000L, seed = 42L,
    heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", penalty = "none", inference = "split_sample"
  ))
  c_split <- bf_split_ref$split_indices
  sh_stu <- length(intersect(unique(ds$cl[c_split$discovery]), unique(ds$cl[c_split$confirmation])))

  sch_split <- make_school_disjoint_split(ds$g, ds$cl, nested = ds$nested, seed = 142L)
  sh_dis <- length(intersect(unique(ds$cl[sch_split$discovery]), unique(ds$cl[sch_split$confirmation])))
  stopifnot(sh_dis == 0L)

  overlap_rows[[length(overlap_rows) + 1L]] <- data.frame(
    dataset = ds$lbl, split_type = c("student_50_50", "school_disjoint_50_50"),
    shared_schools = c(sh_stu, sh_dis), total_schools = rep(nlevels(ds$cl), 2L),
    n_disc = c(length(c_split$discovery), length(sch_split$discovery)),
    n_hold = c(length(c_split$confirmation), length(sch_split$confirmation)),
    stringsAsFactors = FALSE
  )

  # Common-split sensitivity table across 1F, Bifactor_Neg, 2F_Wording, CU_1F_theta48
  for (ms in list(list(l = "1F", s = m1_p), list(l = "Bifactor_Neg", s = mb_p), list(l = "2F_Wording", s = m2_p))) {
    r_cs <- suppressWarnings(group_aware_lid(
      ds$X, ds$g, model = ms$s, B = 2000L, seed = 42L,
      heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
      het_stat = "Q3_weighted_z", penalty = "none", inference = "split_sample",
      split_indices = c_split
    ))
    stopifnot(identical(r_cs$split_indices, c_split))
    n_het <- if (!is.null(r_cs$heterogeneity)) sum(r_cs$heterogeneity$het_BH) else 0L
    het_p <- if (n_het > 0L) { h <- r_cs$heterogeneity[r_cs$heterogeneity$het_BH, ]; paste(h$item_i, h$item_j, sep = "--", collapse = "; ") } else ""
    common_rows[[length(common_rows) + 1L]] <- data.frame(
      dataset = ds$lbl, model = ms$l, n_disc = length(c_split$discovery), n_conf = length(c_split$confirmation),
      n_bh = r_cs$n_bh, n_E0 = r_cs$n_E0, n_het_BH = n_het, het_pairs = het_p, stringsAsFactors = FALSE
    )
  }
  cu_cs <- run_cu_lid(ds$X, ds$g, mcu_p, screen = "hybrid", stat = "Q3", het_stat = "Q3_weighted_z",
                      inference = "split_sample", B = 2000L, seed = 42L, split_indices = c_split)
  stopifnot(identical(cu_cs$split_indices, c_split))
  if (!is.null(cu_cs$het_df)) {
    write.csv(cu_cs$het_df, file.path(out_dir, paste0("PISA_", ds$lbl, "_CU_common_split_het.csv")), row.names = FALSE)
  }
  cu_het_p <- if (!is.null(cu_cs$het_df) && cu_cs$n_het_BH > 0L) {
    h <- cu_cs$het_df[cu_cs$het_df$het_BH, ]; paste(h$item_i, h$item_j, sep = "--", collapse = "; ")
  } else ""
  common_rows[[length(common_rows) + 1L]] <- data.frame(
    dataset = ds$lbl, model = "CU_1F_theta48", n_disc = length(c_split$discovery), n_conf = length(c_split$confirmation),
    n_bh = cu_cs$n_bh, n_E0 = cu_cs$n_E0, n_het_BH = cu_cs$n_het_BH, het_pairs = cu_het_p, stringsAsFactors = FALSE
  )

  # School-disjoint sensitivity (Bifactor_Neg vs CU_1F_theta48)
  bf_sd <- suppressWarnings(group_aware_lid(
    ds$X, ds$g, model = mb_p, B = 2000L, seed = 42L,
    heterogeneity_test = TRUE, screen = "hybrid", stat = "Q3",
    het_stat = "Q3_weighted_z", penalty = "none", inference = "split_sample",
    split_indices = sch_split
  ))
  n_het_bs <- if (!is.null(bf_sd$heterogeneity)) sum(bf_sd$heterogeneity$het_BH) else 0L
  het_bs <- if (n_het_bs > 0L) { h <- bf_sd$heterogeneity[bf_sd$heterogeneity$het_BH, ]; paste(h$item_i, h$item_j, sep = "--", collapse = "; ") } else ""
  disjoint_rows[[length(disjoint_rows) + 1L]] <- data.frame(
    dataset = ds$lbl, model = "Bifactor_Neg", n_disc = length(sch_split$discovery), n_conf = length(sch_split$confirmation),
    n_bh = bf_sd$n_bh, n_E0 = bf_sd$n_E0, n_het_BH = n_het_bs, het_pairs = het_bs, stringsAsFactors = FALSE
  )
  cu_sd <- run_cu_lid(ds$X, ds$g, mcu_p, screen = "hybrid", stat = "Q3", het_stat = "Q3_weighted_z",
                      inference = "split_sample", B = 2000L, seed = 42L, split_indices = sch_split)
  cu_het_sd <- if (!is.null(cu_sd$het_df) && cu_sd$n_het_BH > 0L) {
    h <- cu_sd$het_df[cu_sd$het_df$het_BH, ]; paste(h$item_i, h$item_j, sep = "--", collapse = "; ")
  } else ""
  disjoint_rows[[length(disjoint_rows) + 1L]] <- data.frame(
    dataset = ds$lbl, model = "CU_1F_theta48", n_disc = length(sch_split$discovery), n_conf = length(sch_split$confirmation),
    n_bh = cu_sd$n_bh, n_E0 = cu_sd$n_E0, n_het_BH = cu_sd$n_het_BH, het_pairs = cu_het_sd, stringsAsFactors = FALSE
  )

  if (!targeted_only) {
  for (ms in list(list(l = "1F", s = m1_p), list(l = "Bifactor_Neg", s = mb_p), list(l = "2F_Wording", s = m2_p))) {
    specs <- list(
      list(vl = "pooled_wTO_wTOdev_in",    scr = "pooled", st = "wTO", hs = "wTO_dev",       inf = "in_sample"),
      list(vl = "pooled_Q3_Q3wz_in",       scr = "pooled", st = "Q3",  hs = "Q3_weighted_z", inf = "in_sample"),
      list(vl = "hybrid_wTO_wTOdev_in",    scr = "hybrid", st = "wTO", hs = "wTO_dev",       inf = "in_sample"),
      list(vl = "hybrid_Q3_Q3wz_in",       scr = "hybrid", st = "Q3",  hs = "Q3_weighted_z", inf = "in_sample"),
      list(vl = "hybrid_wTO_wTOdev_split", scr = "hybrid", st = "wTO", hs = "wTO_dev",       inf = "split_sample"),
      list(vl = "hybrid_Q3_Q3wz_split",    scr = "hybrid", st = "Q3",  hs = "Q3_weighted_z", inf = "split_sample")
    )
    for (sp in specs) {
      res <- suppressWarnings(group_aware_lid(
        ds$X, ds$g, model = ms$s, B = 2000L, seed = 42L,
        heterogeneity_test = TRUE, screen = sp$scr, stat = sp$st,
        het_stat = sp$hs, penalty = "none", inference = sp$inf,
        split_indices = if (identical(sp$inf, "split_sample")) c_split else NULL
      ))
      fn <- paste0("PISA_", ds$lbl, "_", ms$l, "_", sp$vl)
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
      pisa_rows[[length(pisa_rows) + 1L]] <- data.frame(
        dataset = ds$lbl, model = ms$l, variant = sp$vl, inference = sp$inf,
        screen = sp$scr, stat = sp$st, het_stat = sp$hs,
        het_exploratory = isTRUE(res$het_exploratory),
        n_bh = res$n_bh, n_E0 = res$n_E0, n_het_BH = n_het, het_pairs = het_p,
        E0_pairs = e0_p, stringsAsFactors = FALSE
      )
    }
  }
  # CU sensitivity model (27 remaining pairs, exact common split)
  for (sp in list(
    list(vl = "CU_pooled_wTO_in",   scr = "pooled", st = "wTO", hs = "wTO_dev",       inf = "in_sample"),
    list(vl = "CU_pooled_Q3_in",    scr = "pooled", st = "Q3",  hs = "Q3_weighted_z", inf = "in_sample"),
    list(vl = "CU_hybrid_Q3_in",    scr = "hybrid", st = "Q3",  hs = "Q3_weighted_z", inf = "in_sample"),
    list(vl = "CU_hybrid_Q3_split", scr = "hybrid", st = "Q3",  hs = "Q3_weighted_z", inf = "split_sample")
  )) {
    cu_r <- run_cu_lid(ds$X, ds$g, mcu_p, screen = sp$scr, stat = sp$st, het_stat = sp$hs,
                       inference = sp$inf, B = 2000L, seed = 42L,
                       split_indices = if (identical(sp$inf, "split_sample")) c_split else NULL)
    if (!is.null(cu_r$het_df)) {
      write.csv(cu_r$het_df, file.path(out_dir, paste0("PISA_", ds$lbl, "_", sp$vl, "_het.csv")), row.names = FALSE)
    }
    het_p <- if (!is.null(cu_r$het_df) && cu_r$n_het_BH > 0L) {
      h <- cu_r$het_df[cu_r$het_df$het_BH, ]
      paste(h$item_i, h$item_j, sep = "--", collapse = "; ")
    } else ""
    pisa_rows[[length(pisa_rows) + 1L]] <- data.frame(
      dataset = ds$lbl, model = "CU_1F_theta48", variant = sp$vl, inference = sp$inf,
      screen = sp$scr, stat = sp$st, het_stat = sp$hs,
      het_exploratory = identical(sp$inf, "in_sample") && identical(sp$scr, "hybrid"),
      n_bh = cu_r$n_bh, n_E0 = cu_r$n_E0, n_het_BH = cu_r$n_het_BH, het_pairs = het_p,
      E0_pairs = cu_r$E0_pairs, stringsAsFactors = FALSE
    )
  }
  cu_lrt <- test_cu_theta48_mgcfa(ds$df, ds$gcol)
  cat(sprintf("MG-CFA CU theta_{4,8} equality LRT [%s]: chi2_diff=%.2f (df=%.0f), p=%.4g\n",
              ds$lbl, cu_lrt$chi2_diff, cu_lrt$df_diff, cu_lrt$p_lrt))
  }
}
write.csv(do.call(rbind, overlap_rows),  file.path(out_dir, "PISA_split_school_overlap_v4.csv"), row.names = FALSE)
write.csv(do.call(rbind, common_rows),   file.path(out_dir, "PISA_v4_common_split_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, disjoint_rows), file.path(out_dir, "PISA_v4_schooldisjoint_split_summary.csv"), row.names = FALSE)
cat("=== PISA Common-Split Summary ===\n"); print(do.call(rbind, common_rows), row.names = FALSE)
cat("=== PISA School-Disjoint Split Summary ===\n"); print(do.call(rbind, disjoint_rows), row.names = FALSE)

if (!targeted_only && !bf_ws_only) {
  pisa_summ <- do.call(rbind, pisa_rows)
  write.csv(pisa_summ, file.path(out_dir, "PISA_v3_screening_summary.csv"), row.names = FALSE)
  print(pisa_summ[, c("dataset", "model", "variant", "n_bh", "n_E0", "n_het_BH", "het_pairs")], row.names = FALSE)
}
} # end if (!bf_ws_only)

# ==============================================================================
# 5. Person-Level, Within-Group School & Whole-School Bootstraps (200 reps)
# ==============================================================================
cat("\n=== 5. PISA Bootstraps (200 reps) ===\n")
run_pisa_boot <- function(X, group, model, label, cluster = NULL,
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
  write.csv(es, file.path(out_dir, paste0("PISA_", label, "_boot_edge_stability.csv")), row.names = FALSE)
  write.csv(summ, file.path(out_dir, paste0("PISA_", label, "_boot_replications.csv")), row.names = FALSE)
  cat(sprintf("[%s] %.1fs | conv=%d/%d | adm=%d/%d | >=80%%=%d | >=90%%=%d\n",
              label, as.numeric(difftime(Sys.time(), t0, units = "secs")),
              length(cv_i), reps, length(ad_i), reps, sum(es$stable_80), sum(es$stable_90)))
  es
}

# Check school identifier uniqueness and country nesting
n_raw_sch_mc4 <- length(unique(mc4_bal$CNTSCHID))
n_cnt_sch_mc4 <- nlevels(clm)
nested_mc4_chk <- all(rowSums(table(clm, gm) > 0L) <= 1L)
cat(sprintf("MC4 school IDs: raw CNTSCHID=%d, country-nested CNT_CNTSCHID=%d, strictly nested=%s\n",
            n_raw_sch_mc4, n_cnt_sch_mc4, as.character(nested_mc4_chk)))
stopifnot(nested_mc4_chk)

if (!targeted_only && !bf_ws_only) {
  run_pisa_boot(Xv, gv, m1_p, "VNM_1F_person",   cluster = NULL, B = 2000L)
  run_pisa_boot(Xv, gv, m1_p, "VNM_1F_cluster",  cluster = clv,  cluster_mode = "within_group", B = 2000L)
  run_pisa_boot(Xm, gm, m1_p, "MC4_1F_person",   cluster = NULL, B = 2000L)
  run_pisa_boot(Xm, gm, m1_p, "MC4_1F_cluster",  cluster = clm,  cluster_mode = "within_group", B = 2000L)
  run_pisa_boot(Xv, gv, mb_p, "VNM_BF_person",   cluster = NULL, B = 2000L)
  run_pisa_boot(Xm, gm, mb_p, "MC4_BF_person",   cluster = NULL, B = 2000L)
}
if (!bf_ws_only) {
  run_pisa_boot(Xv, gv, m1_p, "VNM_1F_wholeschool", cluster = clv, cluster_mode = "whole", B = 2000L)
  run_pisa_boot(Xm, gm, m1_p, "MC4_1F_wholeschool", cluster = clm, cluster_mode = "whole", B = 2000L)
}
run_pisa_boot(Xv, gv, mb_p, "VNM_BF_wholeschool", cluster = clv, cluster_mode = "whole", B = 2000L)
run_pisa_boot(Xm, gm, mb_p, "MC4_BF_wholeschool", cluster = clm, cluster_mode = "whole", B = 2000L)
