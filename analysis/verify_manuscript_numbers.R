#!/usr/bin/env Rscript
# Portable Automated Manuscript & Supplement Number Verification
# Asserts headline numbers in the manuscript and supplement against CSV outputs.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "simulations", "sim_helpers_v4.R"))

sim_dir  <- file.path(REV_ROOT, "analysis", "simulations")
emp_dir  <- file.path(REV_ROOT, "analysis", "empirical")
arch_dir <- file.path(REV_ROOT, "analysis", "archived")

checks <- list()
assert_close <- function(name, observed, expected, tol = 1e-4) {
  ok <- !is.na(observed) && length(observed) == 1 && abs(observed - expected) <= tol
  checks[[length(checks) + 1]] <<- data.frame(
    check = name, observed = observed, expected = expected, pass = ok, stringsAsFactors = FALSE
  )
}

# 0. Package version check
checks[[length(checks) + 1]] <- data.frame(
  check = "Pkg_biasawareLID_0_4_2",
  observed = as.numeric(utils::packageVersion("biasawareLID") >= "0.4.2"),
  expected = 1,
  pass = isTRUE(utils::packageVersion("biasawareLID") >= "0.4.2"),
  stringsAsFactors = FALSE
)

# 1. Study A: Complete heterogeneity null (v3_split_null_summary.csv)
sn <- read.csv(file.path(sim_dir, "v3_split_null_summary.csv"))
assert_close("StudyA_hybrid_in_wTO_false_any",   sn$het_false_any_mean[sn$arm == "hybrid_in_sample_wTO_wTO_dev"], 0.172)
assert_close("StudyA_hybrid_in_Q3_false_any",    sn$het_false_any_mean[sn$arm == "hybrid_in_sample_Q3_Q3_weighted_z"], 0.134)
assert_close("StudyA_hybrid_split_wTO_false_any",sn$het_false_any_mean[sn$arm == "hybrid_split_sample_wTO_wTO_dev"], 0.038)
assert_close("StudyA_hybrid_split_Q3_false_any", sn$het_false_any_mean[sn$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 0.030)
assert_close("StudyA_pooled_wTO_false_any",      sn$het_false_any_mean[sn$arm == "pooled_in_sample_wTO_wTO_dev"], 0.042)
assert_close("StudyA_pooled_Q3_false_any",       sn$het_false_any_mean[sn$arm == "pooled_in_sample_Q3_Q3_weighted_z"], 0.046)

# 2. Study B: Split-sample minority & opposite-sign power (v3_split_power_summary.csv)
sp <- read.csv(file.path(sim_dir, "v3_split_power_summary.csv"))
assert_close("StudyB_min40_split_Q3_power",  sp$het_overall_gs_mean[sp$design == "minority_800_200_rho40" & sp$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 0.686)
assert_close("StudyB_min40_split_Q3_hetFDR", sp$het_fdr_mean[sp$design == "minority_800_200_rho40" & sp$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 0.022)
assert_close("StudyB_min50_split_Q3_power",  sp$het_overall_gs_mean[sp$design == "minority_800_200_rho50" & sp$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 0.974)
assert_close("StudyB_min50_split_Q3_hetFDR", sp$het_fdr_mean[sp$design == "minority_800_200_rho50" & sp$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 0.021)
assert_close("StudyB_opp35_split_Q3_power",  sp$het_overall_gs_mean[sp$design == "oppsign_500_500_pm35" & sp$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 1.000)
assert_close("StudyB_opp35_split_Q3_hetFDR", sp$het_fdr_mean[sp$design == "oppsign_500_500_pm35" & sp$arm == "hybrid_split_sample_Q3_Q3_weighted_z"], 0.030)

# 3. High-precision global null (v3_global_null_summary.csv)
gn <- read.csv(file.path(sim_dir, "v3_global_null_summary.csv"))
assert_close("GN_p10_pooled_wTO", gn$any_sel_mean[gn$cell == "p10_850_150_B2000" & gn$arm == "pooled_wTO"], 0.009)
assert_close("GN_p10_pooled_Q3",  gn$any_sel_mean[gn$cell == "p10_850_150_B2000" & gn$arm == "pooled_Q3"],  0.027)
assert_close("GN_p10_hybrid_wTO", gn$any_sel_mean[gn$cell == "p10_850_150_B2000" & gn$arm == "hybrid_wTO"], 0.051)
assert_close("GN_p10_hybrid_Q3",  gn$any_sel_mean[gn$cell == "p10_850_150_B2000" & gn$arm == "hybrid_Q3"],  0.064)
assert_close("GN_p30_hybrid_wTO", gn$any_sel_mean[gn$cell == "p30_250_250_B10000" & gn$arm == "hybrid_wTO"], 0.050)
assert_close("GN_p30_pooled_wTO", gn$any_sel_mean[gn$cell == "p30_250_250_B10000" & gn$arm == "pooled_wTO"], 0.060)

# 4. Study D: Matched-FDR cliques (v3_matched_fdr_summary.csv)
mf <- read.csv(file.path(sim_dir, "v3_matched_fdr_summary.csv"))
assert_close("MatchedFDR_r40_tau20_Q3_rec",  mf$recall_mean[mf$rho == 0.4 & mf$stat == "Q3"  & mf$tau == 0.20], 0.635, tol = 5e-4)
assert_close("MatchedFDR_r40_tau20_Q3_fdr",  mf$fdr_mean[mf$rho == 0.4 & mf$stat == "Q3"  & mf$tau == 0.20],    0.0208, tol = 5e-4)
assert_close("MatchedFDR_r40_tau20_wTO_rec", mf$recall_mean[mf$rho == 0.4 & mf$stat == "wTO" & mf$tau == 0.20], 0.4654, tol = 5e-4)
assert_close("MatchedFDR_r40_tau10_wTO_fdr", mf$fdr_mean[mf$rho == 0.4 & mf$stat == "wTO" & mf$tau == 0.10],    0.7348, tol = 5e-4)

# 5. Study C: Robustness (v3_robustness_summary.csv + v4_unequal_theta_summary.csv)
rb <- read.csv(file.path(sim_dir, "v3_robustness_summary.csv"))
ut <- read.csv(file.path(sim_dir, "v4_unequal_theta_summary.csv"))
assert_close("Robust_skew_split_false",      rb$het_false_any_mean[rb$scenario == "skew_psi_unequal_ng" & rb$arm == "hybrid_split_Q3_wz"], 0.0267, tol = 5e-4)
assert_close("Robust_utheta_split_false",    ut$het_false_any_mean[ut$arm == "hybrid_split_Q3_wz"],   0.0333, tol = 5e-4)
assert_close("Robust_utheta_pooled_false",   ut$het_false_any_mean[ut$arm == "pooled_insample_Q3_wz"], 0.0567, tol = 5e-4)
assert_close("Robust_utheta_insamp_false",   ut$het_false_any_mean[ut$arm == "hybrid_insample_Q3_wz"], 0.1433, tol = 5e-4)
assert_close("Robust_comb_null_split_false", rb$het_false_any_mean[rb$scenario == "comb_noninv_null_het" & rb$arm == "hybrid_split_Q3_wz"], 0.0867, tol = 5e-4)
assert_close("Robust_comb_gs_split_power",   rb$het_overall_gs_mean[rb$scenario == "comb_noninv_with_gs" & rb$arm == "hybrid_split_Q3_wz"], 0.950)

# 6. Study E: Genuine MG-CFA Benchmark (v3_mgcfa_benchmark_summary.csv)
mg <- read.csv(file.path(sim_dir, "v3_mgcfa_benchmark_summary.csv"))
assert_close("MGCFA_all_conv_min",           min(mg$conv_rate_mean), 1.000)
assert_close("MGCFA_all_adm_min",            min(mg$adm_rate_mean),  1.000)
assert_close("MGCFA_cont_split_Q3_power",    mg$het_overall_gs_mean[mg$dtype == "continuous" & mg$method == "mlr_hybrid_split_Q3_wz"], 0.8583, tol = 5e-4)
assert_close("MGCFA_cont_matched_split_LRT", mg$het_overall_gs_mean[mg$dtype == "continuous" & mg$method == "mgcfa_mlr_matchedE0_split_lrt_bh"], 0.800)
assert_close("MGCFA_cont_all45_wald",        mg$het_overall_gs_mean[mg$dtype == "continuous" & mg$method == "mgcfa_mlr_all45_wald_bh"], 0.9267, tol = 5e-4)
assert_close("MGCFA_dich_wlsmv_all45_wald",  mg$het_overall_gs_mean[mg$dtype == "dichotomous" & mg$method == "mgcfa_wlsmv_all45_wald_bh"], 0.300)

# 7. Empirical TIMSS & PISA (including v4 CV, common-split, overlap, and whole-school bootstraps)
ts  <- read.csv(file.path(emp_dir, "TIMSS_v3_screening_summary.csv"))
td  <- read.csv(file.path(emp_dir, "TIMSS_downstream_split_cv_v4.csv"))
to  <- read.csv(file.path(emp_dir, "TIMSS_split_school_overlap_v4.csv"))
tw  <- read.csv(file.path(emp_dir, "TIMSS_TOTWGT_sensitivity.csv"))
pc  <- read.csv(file.path(emp_dir, "PISA_country_complete_counts.csv"))
pca <- read.csv(file.path(emp_dir, "PISA_sample_cascade_v4.csv"))
po  <- read.csv(file.path(emp_dir, "PISA_split_school_overlap_v4.csv"))
pd  <- read.csv(file.path(emp_dir, "PISA_bifactor_Q04_Q08_diagnostic.csv"))
ps  <- read.csv(file.path(emp_dir, "PISA_v3_screening_summary.csv"))
pcs <- read.csv(file.path(emp_dir, "PISA_v4_common_split_summary.csv"))
pds <- read.csv(file.path(emp_dir, "PISA_v4_schooldisjoint_split_summary.csv"))

assert_close("TIMSS_1F_pooled_wTO_E0",     ts$n_E0[ts$model == "1F" & ts$variant == "pooled_wTO_wTOdev_in"], 33)
assert_close("TIMSS_1F_pooled_wTO_het",    ts$n_het_BH[ts$model == "1F" & ts$variant == "pooled_wTO_wTOdev_in"], 22)
assert_close("TIMSS_BF_hybrid_in_Q3_E0",   ts$n_E0[ts$model == "Bifactor" & ts$variant == "hybrid_Q3_Q3wz_in"], 9)
assert_close("TIMSS_BF_hybrid_in_wTO_E0",  ts$n_E0[ts$model == "Bifactor" & ts$variant == "hybrid_wTO_wTOdev_in"], 8)
assert_close("TIMSS_BF_split_het",         ts$n_het_BH[ts$model == "Bifactor" & ts$variant == "hybrid_Q3_Q3wz_split"], 0)
assert_close("TIMSS_CV_stu_1pair_dchi2",   td$delta_chi2[td$split == "Student_HeldOut_1pair"], 31.4378, tol = 1e-2)
assert_close("TIMSS_CV_stu_1pair_rGen",    td$r_Gen_Bartlett[td$split == "Student_HeldOut_1pair"], 0.999923, tol = 1e-4)
assert_close("TIMSS_CV_disj_2pair_dchi2",  td$delta_chi2[td$split == "SchoolDisjoint_HeldOut"], 67.9472, tol = 1e-2)
assert_close("TIMSS_CV_full_3pair_dchi2",  td$delta_chi2[td$split == "Full_Sample_3pair_Exploratory"], 134.9378, tol = 1e-2)
assert_close("TIMSS_stu_shared_schools",   to$shared_schools[to$split_type == "student_50_50"], 264)
assert_close("TIMSS_disj_shared_schools",  to$shared_schools[to$split_type == "school_disjoint_134_134"], 0)
assert_close("TIMSS_TOTWGT_r_Q3",          cor(tw$Q3_unweighted, tw$Q3_TOTWGT), 0.99260, tol = 1e-4)

assert_close("PISA_8item_complete", pca$N[pca$stage == "complete_8_items"], 18895)
assert_close("PISA_total_complete", pca$N[pca$stage == "complete_plus_ESCS"], 18865)
assert_close("PISA_4c_complete",    pca$N[pca$stage == "four_country_eligible"], 18862)
assert_close("PISA_VNM_C0_48",      pd$C0_Q04_Q08[pd$dataset == "VNM"], -1.000)
assert_close("PISA_VNM_stu_shared", po$shared_schools[po$dataset == "VNM" & po$split_type == "student_50_50"], 177)
assert_close("PISA_MC4_stu_shared", po$shared_schools[po$dataset == "MC4_bal" & po$split_type == "student_50_50"], 849)
assert_close("PISA_MC4_common_BF_E0",  pcs$n_E0[pcs$dataset == "MC4_bal" & pcs$model == "Bifactor_Neg"], 12)
assert_close("PISA_MC4_common_BF_het", pcs$n_het_BH[pcs$dataset == "MC4_bal" & pcs$model == "Bifactor_Neg"], 6)
assert_close("PISA_MC4_common_CU_E0",  pcs$n_E0[pcs$dataset == "MC4_bal" & pcs$model == "CU_1F_theta48"], 14)
assert_close("PISA_MC4_common_CU_het", pcs$n_het_BH[pcs$dataset == "MC4_bal" & pcs$model == "CU_1F_theta48"], 6)
assert_close("PISA_MC4_disj_BF_E0",    pds$n_E0[pds$dataset == "MC4_bal" & pds$model == "Bifactor_Neg"], 8)
assert_close("PISA_MC4_disj_BF_het",   pds$n_het_BH[pds$dataset == "MC4_bal" & pds$model == "Bifactor_Neg"], 6)
assert_close("PISA_MC4_disj_CU_E0",    pds$n_E0[pds$dataset == "MC4_bal" & pds$model == "CU_1F_theta48"], 16)
assert_close("PISA_MC4_disj_CU_het",   pds$n_het_BH[pds$dataset == "MC4_bal" & pds$model == "CU_1F_theta48"], 8)
assert_close("PISA_VNM_v3csv_CU_split_E0",  ps$n_E0[ps$dataset == "VNM" & ps$model == "CU_1F_theta48" & ps$variant == "CU_hybrid_Q3_split"], 12)
assert_close("PISA_VNM_v3csv_CU_split_het", ps$n_het_BH[ps$dataset == "VNM" & ps$model == "CU_1F_theta48" & ps$variant == "CU_hybrid_Q3_split"], 0)
assert_close("PISA_MC4_v3csv_CU_split_E0",  ps$n_E0[ps$dataset == "MC4_bal" & ps$model == "CU_1F_theta48" & ps$variant == "CU_hybrid_Q3_split"], 14)
assert_close("PISA_MC4_v3csv_CU_split_het", ps$n_het_BH[ps$dataset == "MC4_bal" & ps$model == "CU_1F_theta48" & ps$variant == "CU_hybrid_Q3_split"], 6)
pv_cu_det <- read.csv(file.path(emp_dir, "PISA_VNM_CU_hybrid_Q3_split_het.csv"))
pm_cu_det <- read.csv(file.path(emp_dir, "PISA_MC4_bal_CU_hybrid_Q3_split_het.csv"))
assert_close("PISA_VNM_detcsv_CU_split_E0",  nrow(pv_cu_det), 12)
assert_close("PISA_VNM_detcsv_CU_split_het", sum(pv_cu_det$het_BH), 0)
assert_close("PISA_MC4_detcsv_CU_split_E0",  nrow(pm_cu_det), 14)
assert_close("PISA_MC4_detcsv_CU_split_het", sum(pm_cu_det$het_BH), 6)

# 7b. Exact Table 6 Bootstrap Stability (Person & Whole-School)
tb_p <- read.csv(file.path(emp_dir, "TIMSS_Bifactor_person_boot_edge_stability.csv"))
tb_w <- read.csv(file.path(emp_dir, "TIMSS_Bifactor_wholeschool_boot_edge_stability.csv"))
pv_b <- read.csv(file.path(emp_dir, "PISA_VNM_BF_person_boot_edge_stability.csv"))
pv_1p <- read.csv(file.path(emp_dir, "PISA_VNM_1F_person_boot_edge_stability.csv"))
pv_1w <- read.csv(file.path(emp_dir, "PISA_VNM_1F_wholeschool_boot_edge_stability.csv"))
pm_b <- read.csv(file.path(emp_dir, "PISA_MC4_BF_person_boot_edge_stability.csv"))
pm_1w <- read.csv(file.path(emp_dir, "PISA_MC4_1F_wholeschool_boot_edge_stability.csv"))

assert_close("T6_TIMSS_BF_person_EI",   tb_p$final_frequency_admissible[tb_p$item_i == "BSBM19E" & tb_p$item_j == "BSBM19I"], 0.930)
assert_close("T6_TIMSS_BF_whole_EI",    tb_w$final_frequency_admissible[tb_w$item_i == "BSBM19E" & tb_w$item_j == "BSBM19I"], 0.965)
assert_close("T6_TIMSS_BF_whole_BC",    tb_w$final_frequency_admissible[tb_w$item_i == "BSBM19B" & tb_w$item_j == "BSBM19C"], 0.910)
assert_close("T6_PISA_VNM_1F_person_Q38", pv_1p$final_frequency_admissible[pv_1p$item_i == "ST267Q03JA" & pv_1p$item_j == "ST267Q08JA"], 0.915)
assert_close("T6_PISA_VNM_1F_whole_Q38",  pv_1w$final_frequency_admissible[pv_1w$item_i == "ST267Q03JA" & pv_1w$item_j == "ST267Q08JA"], 0.925)
assert_close("T6_PISA_VNM_BF_person_Q23", pv_b$final_frequency_admissible[pv_b$item_i == "ST267Q02JA" & pv_b$item_j == "ST267Q03JA"], 1.000)
assert_close("T6_PISA_VNM_BF_person_Q26", pv_b$final_frequency_admissible[pv_b$item_i == "ST267Q02JA" & pv_b$item_j == "ST267Q06JA"], 0.895)
assert_close("T6_PISA_MC4_BF_person_Q23", pm_b$final_frequency_admissible[pm_b$item_i == "ST267Q02JA" & pm_b$item_j == "ST267Q03JA"], 0.980)
assert_close("T6_PISA_MC4_1F_whole_Q35",  pm_1w$final_frequency_admissible[pm_1w$item_i == "ST267Q03JA" & pm_1w$item_j == "ST267Q05JA"], 0.795)

# 8. Archived baseline & Table 4 historical dichotomous correction
mr <- read.csv(file.path(arch_dir, "main_replications.csv"))
elig <- mr[mr$n_E0 >= 10, ]
assert_close("Arch_elig10_n",     nrow(elig), 347)
assert_close("Arch_elig10_prune", sum(elig$n_final < elig$n_E0), 171)

t4 <- read.csv(file.path(arch_dir, "table4_summary_with_se.csv"))
assert_close("Arch_T4_dich_gs_het", t4$het_flags_gs_mean[t4$dtype == "dichotomous"] / 2, 0.125)

nr <- read.csv(file.path(arch_dir, "null_replications.csv"))
assert_close("Arch_null_shuf_cnt",  sum(nr$final_perm > 0),  60)
assert_close("Arch_null_param_cnt", sum(nr$final_param > 0), 51)

e1c <- read.csv(file.path(arch_dir, "ext1c_fdr_decomp_summary.csv"))
assert_close("Arch_e1c_fitted_wTO", e1c$fdr_mean[e1c$centering_source == "fitted" & e1c$stat == "wTO" & e1c$use_nearPD == "if_needed"], 0.7421, tol = 5e-4)
assert_close("Arch_e1c_true_wTO",   e1c$fdr_mean[e1c$centering_source == "true"   & e1c$stat == "wTO" & e1c$use_nearPD == "if_needed"], 0.5574, tol = 5e-4)
assert_close("Arch_e1c_fitted_Q3",  e1c$fdr_mean[e1c$centering_source == "fitted" & e1c$stat == "Q3"  & e1c$use_nearPD == "if_needed"], 0.4260, tol = 5e-4)
assert_close("Arch_e1c_true_Q3",    e1c$fdr_mean[e1c$centering_source == "true"   & e1c$stat == "Q3"  & e1c$use_nearPD == "if_needed"], 0.2623, tol = 5e-4)

# 9. IMPACT Supplement S6, tertile sizes, & X11SK sensitivity
mg_imp <- read.csv(file.path(emp_dir, "IMPACT_mgcfa_218_vs_216.csv"))
tc_imp <- read.csv(file.path(emp_dir, "IMPACT_tertile_counts.csv"))
sc_imp <- read.csv(file.path(emp_dir, "IMPACT_X11SK_screen_comparison.csv"))
br_imp <- read.csv(file.path(emp_dir, "IMPACT_noX11SK_boot_replications.csv"))
be_imp <- read.csv(file.path(emp_dir, "IMPACT_noX11SK_boot_edge_stability.csv"))

assert_close("IMPACT_tertile_Low",    tc_imp$N[tc_imp$tertile == "Low"], 340)
assert_close("IMPACT_tertile_Medium", tc_imp$N[tc_imp$tertile == "Medium"], 335)
assert_close("IMPACT_tertile_High",   tc_imp$N[tc_imp$tertile == "High"], 301)

assert_close("IMPACT_mgcfa_any10", mg_imp$any_group_gt_10[1], 218)
assert_close("IMPACT_mgcfa_gs10",  mg_imp$some_but_not_all_gt_10[1], 216)
assert_close("IMPACT_mgcfa_all10", mg_imp$all_groups_gt_10[1], 2)
assert_close("IMPACT_mgcfa_gs20",  mg_imp$some_but_not_all_gt_20[1], 6)

assert_close("IMPACT_p37_pooled_E0",  sc_imp$pooled_E0[sc_imp$spec == "p37_full"], 4)
assert_close("IMPACT_p36_pooled_E0",  sc_imp$pooled_E0[sc_imp$spec == "p36_noX11SK"], 4)
assert_close("IMPACT_p36_pooled_het", sc_imp$pooled_het[sc_imp$spec == "p36_noX11SK"], 0)
assert_close("IMPACT_p36_split_het",  sc_imp$hsplit_het[sc_imp$spec == "p36_noX11SK"], 0)

assert_close("IMPACT_noX11SK_adm", sum(br_imp$converged & br_imp$post_check), 156)
assert_close("IMPACT_noX11SK_X4TS_X22C_freq", be_imp$final_frequency[be_imp$item_i == "X4TS" & be_imp$item_j == "X22C"], 0.980)
assert_close("IMPACT_noX11SK_X4TS_X22C_adm",  be_imp$final_frequency_admissible[be_imp$item_i == "X4TS" & be_imp$item_j == "X22C"], 0.9872, tol = 5e-4)

# 10. Version 4.3 post hoc 5-arm ablation, C++ parity, exact projections, & paired CIs
v43_cpp <- read.csv(file.path(sim_dir, "v43_cpp_validation.csv"))
assert_close("V43_cpp_rows",        nrow(v43_cpp), 20)
assert_close("V43_cpp_stat_diff",   max(v43_cpp$max_stat_diff) < 1e-10, 1)
assert_close("V43_cpp_p_diff",      max(v43_cpp$max_p_diff), 0, tol = 1e-15)
assert_close("V43_cpp_padj_diff",   max(v43_cpp$max_padj_diff) < 1e-15, 1)

v43_ab <- read.csv(file.path(sim_dir, "v43_ablation_summary.csv"))
assert_close("V43_ab_rows", nrow(v43_ab), 20)
ab_val <- function(ds, a, col) v43_ab[[col]][v43_ab$design == ds & v43_ab$arm == a]
assert_close("V43_null_all45_full",    ab_val("null", "all45_full", "het_false_any"), 0.032)
assert_close("V43_null_all45_conf",    ab_val("null", "all45_confirm_half", "het_false_any"), 0.046)
assert_close("V43_null_pooled_split",  ab_val("null", "pooled_split_Q3", "het_false_any"), 0.048)
assert_close("V43_null_hybrid_split",  ab_val("null", "hybrid_split_Q3", "het_false_any"), 0.030)
assert_close("V43_null_hybrid_insamp", ab_val("null", "hybrid_insample_Q3", "het_false_any"), 0.134)

assert_close("V43_B1_all45_full_pow",  ab_val("minority_800_200_rho40", "all45_full", "gs_power"), 0.926)
assert_close("V43_B1_all45_conf_pow",  ab_val("minority_800_200_rho40", "all45_confirm_half", "gs_power"), 0.498)
assert_close("V43_B1_pool_split_pow",  ab_val("minority_800_200_rho40", "pooled_split_Q3", "gs_power"), 0.096)
assert_close("V43_B1_hyb_split_pow",   ab_val("minority_800_200_rho40", "hybrid_split_Q3", "gs_power"), 0.686)
assert_close("V43_B1_all45_full_fdr",  ab_val("minority_800_200_rho40", "all45_full", "het_fdr_mean"), 0.0647, tol = 5e-4)
assert_close("V43_B1_all45_conf_fdr",  ab_val("minority_800_200_rho40", "all45_confirm_half", "het_fdr_mean"), 0.061)
assert_close("V43_B1_hyb_split_fdr",   ab_val("minority_800_200_rho40", "hybrid_split_Q3", "het_fdr_mean"), 0.022)
assert_close("V43_B1_all45_full_adj",  ab_val("minority_800_200_rho40", "all45_full", "adj_share_of_false"), 42 / 71)
assert_close("V43_B1_hyb_split_adj",   ab_val("minority_800_200_rho40", "hybrid_split_Q3", "adj_share_of_false"), 1 / 17)

assert_close("V43_B2_all45_conf_pow",  ab_val("minority_800_200_rho50", "all45_confirm_half", "gs_power"), 0.860)
assert_close("V43_B2_hyb_split_pow",   ab_val("minority_800_200_rho50", "hybrid_split_Q3", "gs_power"), 0.974)
assert_close("V43_B2_hyb_split_fdr",   ab_val("minority_800_200_rho50", "hybrid_split_Q3", "het_fdr_mean"), 0.021)
assert_close("V43_B3_all45_full_fdr",  ab_val("oppsign_500_500_pm35", "all45_full", "het_fdr_mean"), 0.2207, tol = 5e-4)
assert_close("V43_B3_all45_conf_fdr",  ab_val("oppsign_500_500_pm35", "all45_confirm_half", "het_fdr_mean"), 0.1189, tol = 5e-4)
assert_close("V43_B3_hyb_split_fdr",   ab_val("oppsign_500_500_pm35", "hybrid_split_Q3", "het_fdr_mean"), 0.030)
assert_close("V43_B3_pool_split_pow",  ab_val("oppsign_500_500_pm35", "pooled_split_Q3", "gs_power"), 0.006)
assert_close("V43_B3_all45_full_adj",  ab_val("oppsign_500_500_pm35", "all45_full", "adj_share_of_false"), 218 / 287)

v43_pc <- read.csv(file.path(sim_dir, "v43_ablation_paired_contrasts.csv"))
pc_val <- function(ds, ct, mt) v43_pc$diff[v43_pc$design == ds & v43_pc$contrast == ct & v43_pc$metric == mt]
assert_close("V43_pc_B1_conf_vs_hyb",  pc_val("minority_800_200_rho40", "all45_confirm_minus_hybrid_split", "het_gs"), -0.188)
assert_close("V43_pc_B1_hyb_vs_pool",  pc_val("minority_800_200_rho40", "hybrid_split_minus_pooled_split", "het_gs"), 0.590)
assert_close("V43_pc_B3_full_vs_hyb_fdr", pc_val("oppsign_500_500_pm35", "all45_full_minus_hybrid_split", "het_fdr"), 0.191, tol = 1e-3)

v43_pr <- read.csv(file.path(sim_dir, "v43_projection_propagation.csv"))
assert_close("V43_proj_max_pkg_diff", max(v43_pr$max_pkg_diff) < 3e-8, 1)
assert_close("V43_proj_B1_GS_delta", v43_pr$delta_proj[v43_pr$design == "minority_800_200_rho40" & v43_pr$pair_type == "GS"], -0.3838, tol = 2e-4)
assert_close("V43_proj_B2_GS_delta", v43_pr$delta_proj[v43_pr$design == "minority_800_200_rho50" & v43_pr$pair_type == "GS"], -0.4903, tol = 2e-4)
assert_close("V43_proj_B3_GS_delta", v43_pr$delta_proj[v43_pr$design == "oppsign_500_500_pm35" & v43_pr$pair_type == "GS"], 0.6233, tol = 2e-4)

v43_df <- read.csv(file.path(sim_dir, "v43_studyD_fixed_paired.csv"))
assert_close("V43_D30_recall_diff",    v43_df$diff[v43_df$design == "rho_0.3" & v43_df$metric == "recall"], -0.0346, tol = 5e-4)
assert_close("V43_D40_recall_gs_diff", v43_df$diff[v43_df$design == "rho_0.4" & v43_df$metric == "recall_gs"], 0.2692, tol = 5e-4)

v43_dh <- read.csv(file.path(sim_dir, "v43_studyD_halfsplit_summary.csv"))
assert_close("V43_Dhs_30_q3_tau020", v43_dh$Q3_tau_020_pct[abs(v43_dh$rho - 0.3) < 1e-6], 1.0)
assert_close("V43_Dhs_40_q3_tau020", v43_dh$Q3_tau_020_pct[abs(v43_dh$rho - 0.4) < 1e-6], 0.9975)

v43_ep <- read.csv(file.path(sim_dir, "v43_studyE_paired.csv"))
assert_close("V43_E_cont_pow_diff",     v43_ep$diff[v43_ep$design == "continuous_mlr" & v43_ep$metric == "het_overall_gs"], 0.0583, tol = 5e-4)
assert_close("V43_E_poly_wlsmv_pow",    v43_ep$diff[v43_ep$design == "polytomous_wlsmv" & v43_ep$metric == "het_overall_gs"], 0.0575, tol = 5e-4)
assert_close("V43_E_dich_wlsmv_pow",    v43_ep$diff[v43_ep$design == "dichotomous_wlsmv" & v43_ep$metric == "het_overall_gs"], -0.005, tol = 5e-4)

# 11. Recompute the recovery scores from all archived rows. These scores
# compare flags with planted targets, not with projected-correlation nulls.
raw44 <- read.csv(file.path(sim_dir,"v43_ablation_reps.csv"))
assert_close("V44_ablation_rows",nrow(raw44),10000)
assert_close("V44_complete_cells",all(table(raw44$design,raw44$arm)==500L),1)
assert_close("V44_unique_keys",anyDuplicated(raw44[c("design","arm","rep")]),0)
assert_close("V44_offtarget_identity",max(abs(raw44$het_total-raw44$het_gs-raw44$het_fp)),0)
assert_close("V44_offtarget_partition",max(abs(raw44$het_fp-raw44$adjacent_false-raw44$nonadjacent_false)),0)
assert_close("V44_any_extra",all(raw44$het_false_any==(raw44$het_fp>0)),1)
raw44$local_fdp <- raw44$het_fp/pmax(1,raw44$het_total)
assert_close("V44_recovery_FDP",max(abs(raw44$local_fdp-raw44$het_fdr)),0,1e-12)
derived44 <- aggregate(cbind(local_fdp,het_gs,het_false_any)~design+arm,raw44,mean)
joined44 <- merge(v43_ab,derived44,by=c("design","arm"))
assert_close("V44_joined_cells",nrow(joined44),20)
assert_close("V44_recovery_FDR",max(abs(joined44$local_fdp-joined44$het_fdr_mean)),0,1e-12)
assert_close("V44_detection",max(abs(joined44$het_gs-joined44$gs_power)),0,1e-12)
assert_close("V44_any_extra_rates",max(abs(joined44$het_false_any.x-joined44$het_false_any.y)),0,1e-12)
opp44 <- subset(raw44, design=="oppsign_500_500_pm35" & arm=="all45_full")
assert_close("V44_adjacent_count",sum(opp44$adjacent_false),218)
assert_close("V44_extra_count",sum(opp44$het_fp),287)
proj44 <- read.csv(file.path(sim_dir,"v43_projection_propagation.csv"))
op44 <- subset(proj44, design=="oppsign_500_500_pm35")
assert_close("V44_projected_changes",sum(abs(op44$delta_proj)>1e-8 & abs(op44$theta_diff)<1e-8),44)
assert_close("V44_X1_X3",subset(op44,item_i=="X1" & item_j=="X3")$delta_proj,-.0749)
assert_close("V44_exact_matrices",max(proj44$max_pkg_diff)<=2.91e-8,1)
# Worker selection must also work in restricted sessions and on Windows.
assert_close("V44_no_detection",analysis_workers(NA_integer_,"unix"),1)
assert_close("V44_no_fork",analysis_workers(16L,"windows"),1)
assert_close("V44_worker_bounds",all(vapply(c(0,1,2,3,4,6,128),analysis_workers,integer(1),platform="unix")==c(1,1,1,1,2,4,8)),1)
assert_close("V44_worker_error",analysis_workers(NULL,"unix"),1)

# ---------------------------------------------------------------------------
# Version 4.5 (biasawareLID 0.4.2) Checks: Phases 1, 2, 3, and 6
# ---------------------------------------------------------------------------

# 11. C++ Stage-1 reference-engine equivalence validation (v4.5 & v4.6 expanded 64-config parity)
cpp_val <- read.csv(file.path(sim_dir, "v45_cpp_stage1_validation.csv"))
assert_close("V45_Cpp_9_cases", nrow(cpp_val), 9, tol = 0)
assert_close("V45_Cpp_max_stat_diff_tol", as.numeric(max(cpp_val$max_stat_diff) <= 1e-12), 1, tol = 0)
assert_close("V45_Cpp_max_p_diff_0", max(cpp_val$max_p_diff), 0, tol = 0)

cpp64 <- read.csv(file.path(sim_dir, "v46_cpp_stage1_validation.csv"))
assert_close("V46_Cpp_64_configs", nrow(cpp64), 64, tol = 0)
assert_close("V46_Cpp_10960_pairs", sum(cpp64$n_pairs), 10960, tol = 0)
assert_close("V46_Cpp_max_stat_diff_tol", as.numeric(max(cpp64$max_stat_diff) <= 1e-12), 1, tol = 0)
assert_close("V46_Cpp_max_p_diff_0", max(cpp64$max_p_diff), 0, tol = 0)
assert_close("V46_Cpp_e0_mismatches_0", max(cpp64$e0_mismatches), 0, tol = 0)

# 12. Phase 1 Stage-1 Reference-Distribution Calibration (27 cells, 100% conv/adm)
s1 <- read.csv(file.path(sim_dir, "v45_stage1_cal_summary.csv"))
assert_close("V45_S1_min_conv", min(s1$cfa_conv_mean), 1.0, tol = 0)
assert_close("V45_S1_min_adm", min(s1$cfa_adm_mean), 1.0, tol = 0)
s1_row <- function(cid, ref, arm) {
  s1[s1$cell_id == cid & s1$ref_method == ref & s1$arm == arm, , drop = FALSE]
}
assert_close("V45_S1_p6_eq_param_hybQ3", s1_row("1A_p6_250_250_equal", "param_norefit", "hybrid_Q3")$any_bh_mean, 0.0220)
assert_close("V45_S1_p6_eq_param_poolQ3", s1_row("1A_p6_250_250_equal", "param_norefit", "pooled_Q3")$any_bh_mean, 0.0120)
assert_close("V45_S1_p6_eq_shuf_hybQ3", s1_row("1A_p6_250_250_equal", "shuffled", "hybrid_Q3")$any_bh_mean, 0.0220)
assert_close("V45_S1_p6_eq_shuf_poolQ3", s1_row("1A_p6_250_250_equal", "shuffled", "pooled_Q3")$any_bh_mean, 0.0280)
assert_close("V45_S1_p6_sp_param_hybQ3", s1_row("1A_p6_250_250_spread", "param_norefit", "hybrid_Q3")$any_bh_mean, 0.0320)
assert_close("V45_S1_p6_sp_param_poolQ3", s1_row("1A_p6_250_250_spread", "param_norefit", "pooled_Q3")$any_bh_mean, 0.0180)
assert_close("V45_S1_p6_sp_shuf_hybQ3", s1_row("1A_p6_250_250_spread", "shuffled", "hybrid_Q3")$any_bh_mean, 0.0420)
assert_close("V45_S1_p6_sp_shuf_poolQ3", s1_row("1A_p6_250_250_spread", "shuffled", "pooled_Q3")$any_bh_mean, 0.0340)
assert_close("V45_S1_p10_sp_param_hybQ3", s1_row("1A_p10_250_250_spread", "param_norefit", "hybrid_Q3")$any_bh_mean, 0.0640)
assert_close("V45_S1_p10_sp_shuf_hybQ3", s1_row("1A_p10_250_250_spread", "shuffled", "hybrid_Q3")$any_bh_mean, 0.0640)
assert_close("V45_S1_p6_sp_refit_poolQ3", s1_row("1B_refit_null_p6_250_250_spread", "param_refit", "pooled_Q3")$any_bh_mean, 0.0600)
assert_close("V45_S1_p6_sp_norefit_poolQ3", s1_row("1B_refit_null_p6_250_250_spread", "param_norefit", "pooled_Q3")$any_bh_mean, 0.0250)
assert_close("V45_S1_p6_sp_shuf200_poolQ3", s1_row("1B_refit_null_p6_250_250_spread", "shuffled", "pooled_Q3")$any_bh_mean, 0.0500)
assert_close("V45_S1_refit_alt_hybQ3_rec", s1_row("1B_refit_alt_p10_250_250_equal_r30", "param_refit", "hybrid_Q3")$recall_mean, 0.9100)
assert_close("V45_S1_norefit_alt_hybQ3_rec", s1_row("1B_refit_alt_p10_250_250_equal_r30", "param_norefit", "hybrid_Q3")$recall_mean, 0.9150)

# 12b. Controlled Four-Condition CU Comparison & Separate 20-Seed Native 0.4.1 vs 0.4.2 Check (v4.6)
cu_nat <- read.csv(file.path(sim_dir, "v46_cu_native041_20reps.csv"))
assert_close("V46_CUnat_041_omit_any",   mean(cu_nat$any_bh[cu_nat$pkg_version == "0.4.1" & !cu_nat$allow_correlated_theta]), 1.0000)
assert_close("V46_CUnat_041_omit_known", mean(cu_nat$known_pair_bh[cu_nat$pkg_version == "0.4.1" & !cu_nat$allow_correlated_theta]), 1.0000)
assert_close("V46_CUnat_042_omit_any",   mean(cu_nat$any_bh[cu_nat$pkg_version == "0.4.2" & !cu_nat$allow_correlated_theta]), 1.0000)
assert_close("V46_CUnat_041_cu_any",     mean(cu_nat$any_bh[cu_nat$pkg_version == "0.4.1" & cu_nat$allow_correlated_theta]), 0.0500)
assert_close("V46_CUnat_041_cu_known",   mean(cu_nat$known_pair_bh[cu_nat$pkg_version == "0.4.1" & cu_nat$allow_correlated_theta]), 0.0000)
assert_close("V46_CUnat_042_cu_any",     mean(cu_nat$any_bh[cu_nat$pkg_version == "0.4.2" & cu_nat$allow_correlated_theta]), 0.0000)

cu_ctrl <- read.csv(file.path(sim_dir, "v46_cu_controlled_summary.csv"))
cu_row <- function(cond, arm_val) cu_ctrl[cu_ctrl$condition == cond & cu_ctrl$arm == arm_val, , drop = FALSE]
assert_close("V46_CUctrl_omit_hybQ3_known",   cu_row("li_baseline_omitted", "hybrid_Q3")$known_pair_bh_mean, 1.0000)
assert_close("V46_CUctrl_omit_poolQ3_known",  cu_row("li_baseline_omitted", "pooled_Q3")$known_pair_bh_mean, 1.0000)
assert_close("V46_CUctrl_diag_hybQ3_any",     cu_row("param_diag_mismatch", "hybrid_Q3")$any_bh_mean, 0.0420)
assert_close("V46_CUctrl_diag_hybQ3_known",   cu_row("param_diag_mismatch", "hybrid_Q3")$known_pair_bh_mean, 0.0000)
assert_close("V46_CUctrl_diag_poolQ3_any",    cu_row("param_diag_mismatch", "pooled_Q3")$any_bh_mean, 0.0300)
assert_close("V46_CUctrl_paramCU_hybQ3_any",  cu_row("param_cu", "hybrid_Q3")$any_bh_mean, 0.0480)
assert_close("V46_CUctrl_paramCU_hybQ3_known",cu_row("param_cu", "hybrid_Q3")$known_pair_bh_mean, 0.0000)
assert_close("V46_CUctrl_paramCU_hybwTO_any", cu_row("param_cu", "hybrid_wTO")$any_bh_mean, 0.0500)
assert_close("V46_CUctrl_paramCU_poolQ3_any", cu_row("param_cu", "pooled_Q3")$any_bh_mean, 0.0400)
assert_close("V46_CUctrl_paramCU_poolwTO_any",cu_row("param_cu", "pooled_wTO")$any_bh_mean, 0.0420)
assert_close("V46_CUctrl_shufCU_hybQ3_any",   cu_row("shuffled_cu", "hybrid_Q3")$any_bh_mean, 0.0320)
assert_close("V46_CUctrl_shufCU_poolwTO_any", cu_row("shuffled_cu", "pooled_wTO")$any_bh_mean, 0.0280)

assert_close("V45_S1_bifactor_param_hybQ3", s1_row("1C_bifactor_p8_250_250", "param_norefit", "hybrid_Q3")$any_bh_mean, 0.0300)
assert_close("V45_S1_bifactor_shuf_hybQ3", s1_row("1C_bifactor_p8_250_250", "shuffled", "hybrid_Q3")$any_bh_mean, 0.0240)
assert_close("V45_S1_alt400_100_eq_hybQ3_cs", s1_row("1C_alt_p10_400_100_equal_r30", "param_norefit", "hybrid_Q3")$recall_cs_mean, 0.5180)
assert_close("V45_S1_alt400_100_eq_hybQ3_gs", s1_row("1C_alt_p10_400_100_equal_r30", "param_norefit", "hybrid_Q3")$recall_gs_mean, 0.4340)
assert_close("V45_S1_alt400_100_eq_poolQ3_cs", s1_row("1C_alt_p10_400_100_equal_r30", "param_norefit", "pooled_Q3")$recall_cs_mean, 0.9980)
assert_close("V45_S1_alt400_100_eq_poolQ3_gs", s1_row("1C_alt_p10_400_100_equal_r30", "param_norefit", "pooled_Q3")$recall_gs_mean, 0.0600)
assert_close("V45_S1_alt400_100_sp_hybQ3_cs", s1_row("1C_alt_p10_400_100_spread_r30", "param_norefit", "hybrid_Q3")$recall_cs_mean, 0.6100)
assert_close("V45_S1_alt400_100_sp_hybQ3_gs", s1_row("1C_alt_p10_400_100_spread_r30", "param_norefit", "hybrid_Q3")$recall_gs_mean, 0.4320)
assert_close("V45_S1_alt400_100_sp_poolQ3_cs", s1_row("1C_alt_p10_400_100_spread_r30", "param_norefit", "pooled_Q3")$recall_cs_mean, 1.0000)
assert_close("V45_S1_alt400_100_sp_poolQ3_gs", s1_row("1C_alt_p10_400_100_spread_r30", "param_norefit", "pooled_Q3")$recall_gs_mean, 0.0340)

pr1 <- read.csv(file.path(sim_dir, "v45_stage1_cal_pair_rates.csv"))
p6s <- pr1[pr1$cell_id == "1A_p6_250_250_spread" & pr1$arm == "pooled_Q3", ]
p6s$tert <- cut(p6s$abs_mean_C0, breaks = quantile(p6s$abs_mean_C0, probs = c(0, 1/3, 2/3, 1)), include.lowest = TRUE)
t_agg <- aggregate(cbind(abs_mean_C0, bh_rate) ~ ref_method + tert, data = p6s, mean)
t_ord <- order(t_agg$ref_method, t_agg$abs_mean_C0)
t_agg <- t_agg[t_ord, ]
t_par <- t_agg[t_agg$ref_method == "param_norefit", ]
assert_close("V45_S1_C0_tert_low_poolQ3_param", t_par$bh_rate[1], 0.0032)
assert_close("V45_S1_C0_tert_mid_poolQ3_param", t_par$bh_rate[2], 0.0008)
assert_close("V45_S1_C0_tert_high_poolQ3_param", t_par$bh_rate[3], 0.0000)

# 13. Phase 2A Historical Disaggregation (null_replications.csv & main_replications.csv)
hn <- read.csv(file.path(sim_dir, "v45_historical_null_disagg.csv"))
hn_p <- hn[hn$cell_level == "by_p", ]
assert_close("V45_HistNull_p10_perm", hn_p$any_final_perm_mean[hn_p$p == 10], 50 / 1800, tol = 1e-5)
assert_close("V45_HistNull_p20_perm", hn_p$any_final_perm_mean[hn_p$p == 20], 10 / 1800, tol = 1e-5)
assert_close("V45_HistNull_p10_param", hn_p$any_final_param_mean[hn_p$p == 10], 46 / 1800, tol = 1e-5)
assert_close("V45_HistNull_p20_param", hn_p$any_final_param_mean[hn_p$p == 20], 5 / 1800, tol = 1e-5)

hm <- read.csv(file.path(sim_dir, "v45_historical_main_disagg.csv"))
hm_pr <- hm[hm$agg_level == "p_x_rho", ]
assert_close("V45_HistMain_p10_r10", hm_pr$recall_mean[hm_pr$p == 10 & abs(hm_pr$rho - 0.1) < 1e-6], 0.0679167)
assert_close("V45_HistMain_p10_r30", hm_pr$recall_mean[hm_pr$p == 10 & abs(hm_pr$rho - 0.3) < 1e-6], 0.6462500)
assert_close("V45_HistMain_p10_r50", hm_pr$recall_mean[hm_pr$p == 10 & abs(hm_pr$rho - 0.5) < 1e-6], 0.9125000)
assert_close("V45_HistMain_p20_r10", hm_pr$recall_mean[hm_pr$p == 20 & abs(hm_pr$rho - 0.1) < 1e-6], 0.0131250)
assert_close("V45_HistMain_p20_r30", hm_pr$recall_mean[hm_pr$p == 20 & abs(hm_pr$rho - 0.3) < 1e-6], 0.5852083)
assert_close("V45_HistMain_p20_r50", hm_pr$recall_mean[hm_pr$p == 20 & abs(hm_pr$rho - 0.5) < 1e-6], 0.8614583)
assert_close("V45_HistMain_p30_r10", hm_pr$recall_mean[hm_pr$p == 30 & abs(hm_pr$rho - 0.1) < 1e-6], 0.0000000)
assert_close("V45_HistMain_p30_r30", hm_pr$recall_mean[hm_pr$p == 30 & abs(hm_pr$rho - 0.3) < 1e-6], 0.2323611)
assert_close("V45_HistMain_p30_r50", hm_pr$recall_mean[hm_pr$p == 30 & abs(hm_pr$rho - 0.5) < 1e-6], 0.7391667)

# 14. Phase 2B p = 30 Global-Null Calibration (B = 10,000, R = 1,000)
p30n <- read.csv(file.path(sim_dir, "v45_p30_global_null_summary.csv"))
assert_close("V45_p30_null_hybQ3", p30n$any_bh_mean[p30n$arm == "hybrid_Q3"], 0.0450)
assert_close("V45_p30_null_hybwTO", p30n$any_bh_mean[p30n$arm == "hybrid_wTO"], 0.0450)
assert_close("V45_p30_null_poolQ3", p30n$any_bh_mean[p30n$arm == "pooled_Q3"], 0.0470)
assert_close("V45_p30_null_poolwTO", p30n$any_bh_mean[p30n$arm == "pooled_wTO"], 0.0560)
assert_close("V45_p30_null_conv", min(p30n$cfa_conv_mean), 1.0, tol = 0)
assert_close("V45_p30_null_adm", min(p30n$cfa_adm_mean), 1.0, tol = 0)

# 15. Phase 2C Baseline Null Resolution B=2,000 vs B=5,000 (18 cells, R=1,800/p)
bn <- read.csv(file.path(sim_dir, "v45_baseline_null_B5000_summary.csv"))
bn_row <- function(p_val, ref, B_val, arm) {
  bn[bn$p == p_val & bn$ref_method == ref & bn$B == B_val & bn$arm == arm, , drop = FALSE]
}
assert_close("V45_BN_p20_B2k_shuf_poolwTO_sel", bn_row(20, "shuffled", 2000, "pooled_wTO")$any_sel_mean, 0.0022222)
assert_close("V45_BN_p20_B5k_shuf_poolwTO_sel", bn_row(20, "shuffled", 5000, "pooled_wTO")$any_sel_mean, 0.0233333)
assert_close("V45_BN_p20_B2k_param_poolwTO_sel", bn_row(20, "parametric", 2000, "pooled_wTO")$any_sel_mean, 0.0050000)
assert_close("V45_BN_p20_B5k_param_poolwTO_sel", bn_row(20, "parametric", 5000, "pooled_wTO")$any_sel_mean, 0.0316667)
assert_close("V45_BN_p20_B5k_param_poolwTO_bh", bn_row(20, "parametric", 5000, "pooled_wTO")$any_bh_mean, 0.0461111)
assert_close("V45_BN_p20_B5k_param_poolQ3_sel", bn_row(20, "parametric", 5000, "pooled_Q3")$any_sel_mean, 0.0394444)
assert_close("V45_BN_p20_B5k_shuf_poolQ3_sel", bn_row(20, "shuffled", 5000, "pooled_Q3")$any_sel_mean, 0.0411111)
assert_close("V45_BN_p20_B5k_param_hybQ3_bh", bn_row(20, "parametric", 5000, "hybrid_Q3")$any_bh_mean, 0.0400000)
assert_close("V45_BN_p20_B5k_shuf_hybQ3_bh", bn_row(20, "shuffled", 5000, "hybrid_Q3")$any_bh_mean, 0.0461111)

# 15b. Phase 2C 108-Cell Paired Baseline Grid (0.4.2: B=2,000 vs B=10,000, 64,800 rows)
bg_sum <- read.csv(file.path(sim_dir, "v45_baseline_grid_B10000_summary.csv"))
bg_row <- function(p_val, rho_val, B_val, m_val) {
  bg_sum[bg_sum$p == p_val & abs(bg_sum$rho - rho_val) < 1e-6 & bg_sum$B == B_val & bg_sum$method == m_val, , drop = FALSE]
}
assert_close("V45_BG_p30_r10_B10k_wTO_rec", bg_row(30, 0.1, 10000, "wTO_retention")$recall_mean, 0.0184722)
assert_close("V45_BG_p30_r10_B10k_Q3_rec", bg_row(30, 0.1, 10000, "Q3_nopenalty")$recall_mean, 0.0483333)
assert_close("V45_BG_p30_r30_B2k_wTO_rec", bg_row(30, 0.3, 2000, "wTO_retention")$recall_mean, 0.2318056)
assert_close("V45_BG_p30_r30_B10k_wTO_rec", bg_row(30, 0.3, 10000, "wTO_retention")$recall_mean, 0.5715278)
assert_close("V45_BG_p30_r30_B2k_Q3_rec", bg_row(30, 0.3, 2000, "Q3_nopenalty")$recall_mean, 0.2754167)
assert_close("V45_BG_p30_r30_B10k_Q3_rec", bg_row(30, 0.3, 10000, "Q3_nopenalty")$recall_mean, 0.6372222)
assert_close("V45_BG_p30_r50_B2k_wTO_rec", bg_row(30, 0.5, 2000, "wTO_retention")$recall_mean, 0.7343056)
assert_close("V45_BG_p30_r50_B10k_wTO_rec", bg_row(30, 0.5, 10000, "wTO_retention")$recall_mean, 0.8455556)
assert_close("V45_BG_p30_r50_B2k_Q3_rec", bg_row(30, 0.5, 2000, "Q3_nopenalty")$recall_mean, 0.7133333)
assert_close("V45_BG_p30_r50_B10k_Q3_rec", bg_row(30, 0.5, 10000, "Q3_nopenalty")$recall_mean, 0.8709722)
assert_close("V45_BG_p20_r30_B10k_wTO_rec", bg_row(20, 0.3, 10000, "wTO_retention")$recall_mean, 0.6220833)
assert_close("V45_BG_p20_r30_B10k_Q3_rec", bg_row(20, 0.3, 10000, "Q3_nopenalty")$recall_mean, 0.6556250)

bg_pd <- read.csv(file.path(sim_dir, "v45_baseline_grid_paired_diff.csv"))
assert_close("V45_BG_diff_p30_r30_wTO", bg_pd$diff[bg_pd$method == "wTO_retention" & bg_pd$p == 30 & abs(bg_pd$rho - 0.3) < 1e-6 & bg_pd$metric == "recall"], 0.3397222)
assert_close("V45_BG_diff_p30_r30_Q3", bg_pd$diff[bg_pd$method == "Q3_nopenalty" & bg_pd$p == 30 & abs(bg_pd$rho - 0.3) < 1e-6 & bg_pd$metric == "recall"], 0.3618056)
assert_close("V45_BG_diff_p30_r50_wTO", bg_pd$diff[bg_pd$method == "wTO_retention" & bg_pd$p == 30 & abs(bg_pd$rho - 0.5) < 1e-6 & bg_pd$metric == "recall"], 0.1112500)
assert_close("V45_BG_diff_p30_r50_Q3", bg_pd$diff[bg_pd$method == "Q3_nopenalty" & bg_pd$p == 30 & abs(bg_pd$rho - 0.5) < 1e-6 & bg_pd$metric == "recall"], 0.1576389)

bg_reps <- read.csv(file.path(sim_dir, "v45_baseline_grid_B10000_reps.csv"))
assert_close("V45_BG_reps_64800", nrow(bg_reps), 64800, tol = 0)
assert_close("V45_BG_reps_conv", min(bg_reps$cfa_conv), 1, tol = 0)
assert_close("V45_BG_reps_adm", min(bg_reps$cfa_adm), 1, tol = 0)
assert_close("V45_BG_all_r10_B10k_Q3_rec", mean(bg_reps$recall[bg_reps$B == 10000 & bg_reps$method == "Q3_nopenalty" & abs(bg_reps$rho - 0.1) < 1e-6]), 0.0657639)
assert_close("V45_BG_all_r30_B10k_Q3_rec", mean(bg_reps$recall[bg_reps$B == 10000 & bg_reps$method == "Q3_nopenalty" & abs(bg_reps$rho - 0.3) < 1e-6]), 0.6574769)
assert_close("V45_BG_all_r50_B10k_Q3_rec", mean(bg_reps$recall[bg_reps$B == 10000 & bg_reps$method == "Q3_nopenalty" & abs(bg_reps$rho - 0.5) < 1e-6]), 0.8874769)
assert_close("V45_BG_all_r30_B10k_wTO_rec", mean(bg_reps$recall[bg_reps$B == 10000 & bg_reps$method == "wTO_retention" & abs(bg_reps$rho - 0.3) < 1e-6]), 0.6171759)
assert_close("V45_BG_all_r50_B10k_Q3_fdr", mean(bg_reps$fdr_uncond[bg_reps$B == 10000 & bg_reps$method == "Q3_nopenalty" & abs(bg_reps$rho - 0.5) < 1e-6]), 0.2028275)
assert_close("V45_BG_all_r50_B10k_wTO_fdr", mean(bg_reps$fdr_uncond[bg_reps$B == 10000 & bg_reps$method == "wTO_retention" & abs(bg_reps$rho - 0.5) < 1e-6]), 0.3198987)
assert_close("V45_BG_p30_r30_k3_B10k_Q3_rec", mean(bg_reps$recall[bg_reps$B == 10000 & bg_reps$method == "Q3_nopenalty" & bg_reps$p == 30 & abs(bg_reps$rho - 0.3) < 1e-6 & bg_reps$k == 3]), 0.5547222)
assert_close("V45_BG_p30_r30_k3_B10k_wTO_rec", mean(bg_reps$recall[bg_reps$B == 10000 & bg_reps$method == "wTO_retention" & bg_reps$p == 30 & abs(bg_reps$rho - 0.3) < 1e-6 & bg_reps$k == 3]), 0.5016667)

# 16. Genuine Study D Clique Reanalysis at B = B_het = 10,000 (v4.6, R = 200)
sd_sum <- read.csv(file.path(sim_dir, "v46_studyD_B10000_summary.csv"))
sd_row <- function(rho_val, B_val, Bhet_val, stat_val, tau_val) {
  sd_sum[abs(sd_sum$rho - rho_val) < 1e-6 & sd_sum$B == B_val & sd_sum$B_het == Bhet_val &
           sd_sum$stat == stat_val & abs(sd_sum$tau - tau_val) < 1e-6, , drop = FALSE]
}
assert_close("V46_StudyD_r30_10k_Q3_t10_rec",  sd_row(0.3, 10000, 10000, "Q3",  0.10)$recall_mean, 0.7216667)
assert_close("V46_StudyD_r30_10k_Q3_t10_fdr",  sd_row(0.3, 10000, 10000, "Q3",  0.10)$fdr_mean, 0.2290668)
assert_close("V46_StudyD_r30_10k_Q3_t10_e2e",  sd_row(0.3, 10000, 10000, "Q3",  0.10)$het_overall_gs_mean, 0.2491667)
assert_close("V46_StudyD_r30_10k_Q3_t20_rec",  sd_row(0.3, 10000, 10000, "Q3",  0.20)$recall_mean, 0.4279167)
assert_close("V46_StudyD_r30_10k_Q3_t20_fdr",  sd_row(0.3, 10000, 10000, "Q3",  0.20)$fdr_mean, 0.0046786)
assert_close("V46_StudyD_r30_10k_Q3_t20_e2e",  sd_row(0.3, 10000, 10000, "Q3",  0.20)$het_overall_gs_mean, 0.0300000)
assert_close("V46_StudyD_r30_10k_wTO_t15_rec", sd_row(0.3, 10000, 10000, "wTO", 0.15)$recall_mean, 0.4625000)
assert_close("V46_StudyD_r30_10k_wTO_t15_fdr", sd_row(0.3, 10000, 10000, "wTO", 0.15)$fdr_mean, 0.0110119)
assert_close("V46_StudyD_r30_10k_wTO_t15_e2e", sd_row(0.3, 10000, 10000, "wTO", 0.15)$het_overall_gs_mean, 0.0233333)
assert_close("V46_StudyD_r40_10k_Q3_t10_rec",  sd_row(0.4, 10000, 10000, "Q3",  0.10)$recall_mean, 0.9383333)
assert_close("V46_StudyD_r40_10k_Q3_t10_fdr",  sd_row(0.4, 10000, 10000, "Q3",  0.10)$fdr_mean, 0.4454491)
assert_close("V46_StudyD_r40_10k_Q3_t10_e2e",  sd_row(0.4, 10000, 10000, "Q3",  0.10)$het_overall_gs_mean, 0.7933333)
assert_close("V46_StudyD_r40_10k_Q3_t20_e2e",  sd_row(0.4, 10000, 10000, "Q3",  0.20)$het_overall_gs_mean, 0.2475000)
assert_close("V46_StudyD_r40_10k_wTO_t10_e2e", sd_row(0.4, 10000, 10000, "wTO", 0.10)$het_overall_gs_mean, 0.8033333)
assert_close("V46_StudyD_r40_10k_wTO_t20_e2e", sd_row(0.4, 10000, 10000, "wTO", 0.20)$het_overall_gs_mean, 0.0091667)

sd_pair <- read.csv(file.path(sim_dir, "v46_studyD_B10000_paired.csv"))
assert_close("V46_StudyD_pair_r30_rec", sd_pair$diff[sd_pair$design == "rho_0.30" & sd_pair$metric == "recall"], -0.0345833)
assert_close("V46_StudyD_pair_r30_gs",  sd_pair$diff[sd_pair$design == "rho_0.30" & sd_pair$metric == "recall_gs"], 0.0183333)
assert_close("V46_StudyD_pair_r30_e2e", sd_pair$diff[sd_pair$design == "rho_0.30" & sd_pair$metric == "het_overall_gs"], 0.0066667)
assert_close("V46_StudyD_pair_r40_rec", sd_pair$diff[sd_pair$design == "rho_0.40" & sd_pair$metric == "recall"], 0.1695833)
assert_close("V46_StudyD_pair_r40_gs",  sd_pair$diff[sd_pair$design == "rho_0.40" & sd_pair$metric == "recall_gs"], 0.2691667)
assert_close("V46_StudyD_pair_r40_e2e", sd_pair$diff[sd_pair$design == "rho_0.40" & sd_pair$metric == "het_overall_gs"], 0.2383333)

sd_hs <- read.csv(file.path(sim_dir, "v46_studyD_B10000_halfsplit.csv"))
assert_close("V46_StudyD_hs_r30_Q3_e2e", sd_hs$Q3_het_gs_mean[abs(sd_hs$rho - 0.3) < 1e-6], 0.0299033)
assert_close("V46_StudyD_hs_r40_Q3_e2e", sd_hs$Q3_het_gs_mean[abs(sd_hs$rho - 0.4) < 1e-6], 0.2475975)

sd_da <- read.csv(file.path(sim_dir, "v46_studyD_B10000_delta_audit.csv"))
assert_close("V46_StudyD_delta_t10_het", sd_da$d_any_het[abs(sd_da$tau - 0.10) < 1e-6], 83, tol = 0)
assert_close("V46_StudyD_delta_t15_het", sd_da$d_any_het[abs(sd_da$tau - 0.15) < 1e-6], 27, tol = 0)
assert_close("V46_StudyD_delta_t20_het", sd_da$d_any_het[abs(sd_da$tau - 0.20) < 1e-6], 10, tol = 0)
assert_close("V46_StudyD_delta_t20_gs",  sd_da$d_het_gs[abs(sd_da$tau - 0.20) < 1e-6], 9, tol = 0)
assert_close("V46_StudyD_delta_total",   unique(sd_da$overall_datasets_changed), 130, tol = 0)

# 16b. Version 4.7 Row-Level Audits (Study D Stage-1/Stage-2 & CU param_diag_mismatch)
sd_reps <- read.csv(file.path(sim_dir, "v46_studyD_B10000_reps.csv"))
sd_s2_m <- merge(sd_reps[sd_reps$B == 10000 & sd_reps$B_het == 2000, ],
                 sd_reps[sd_reps$B == 10000 & sd_reps$B_het == 10000, ],
                 by = c("rho", "rep", "stat", "tau"), suffixes = c("_2k", "_10k"))
chg_gs  <- abs(sd_s2_m$het_overall_gs_2k - sd_s2_m$het_overall_gs_10k) > 1e-12
chg_any <- chg_gs |
  (abs(sd_s2_m$het_fdr_2k - sd_s2_m$het_fdr_10k) > 1e-12) |
  (abs(sd_s2_m$het_false_any_2k - sd_s2_m$het_false_any_10k) > 1e-12)
assert_close("V47_StudyD_S2_any_rows",        sum(chg_any), 228, tol = 0)
assert_close("V47_StudyD_S2_any_rho_rep_stat", nrow(unique(sd_s2_m[chg_any, c("rho", "rep", "stat")])), 155, tol = 0)
assert_close("V47_StudyD_S2_any_datasets",    nrow(unique(sd_s2_m[chg_any, c("rho", "rep")])), 130, tol = 0)
assert_close("V47_StudyD_S2_gs_rows",         sum(chg_gs), 165, tol = 0)
assert_close("V47_StudyD_S2_gs_rho_rep_stat", nrow(unique(sd_s2_m[chg_gs, c("rho", "rep", "stat")])), 111, tol = 0)
assert_close("V47_StudyD_S2_gs_datasets",     nrow(unique(sd_s2_m[chg_gs, c("rho", "rep")])), 90, tol = 0)

sd_s1_m <- merge(sd_reps[sd_reps$B == 2000 & sd_reps$B_het == 10000, ],
                 sd_reps[sd_reps$B == 10000 & sd_reps$B_het == 10000, ],
                 by = c("rho", "rep", "stat", "tau"), suffixes = c("_2k", "_10k"))
sd_s1_agg <- aggregate(cbind(recall_2k, recall_10k, fdr_2k, fdr_10k) ~ rho + stat + tau, sd_s1_m, mean)
ge15 <- sd_s1_agg[sd_s1_agg$tau >= 0.15 - 1e-9, ]
ge20 <- sd_s1_agg[sd_s1_agg$tau >= 0.20 - 1e-9, ]
fdr_diff_ge15 <- ge15[abs(ge15$fdr_10k - ge15$fdr_2k) > 1e-12, ]
assert_close("V47_StudyD_S1_ge15_rec_invar",  max(abs(ge15$recall_10k - ge15$recall_2k)), 0, tol = 0)
assert_close("V47_StudyD_S1_ge15_sole_fdr_n", nrow(fdr_diff_ge15), 1, tol = 0)
assert_close("V47_StudyD_S1_sole_fdr_2k",     fdr_diff_ge15$fdr_2k[1], 0.1021539, tol = 1e-6)
assert_close("V47_StudyD_S1_sole_fdr_10k",    fdr_diff_ge15$fdr_10k[1], 0.1028681, tol = 1e-6)
assert_close("V47_StudyD_S1_sole_fdr_diff",   fdr_diff_ge15$fdr_10k[1] - fdr_diff_ge15$fdr_2k[1], 1 / 1400, tol = 1e-9)
assert_close("V47_StudyD_S1_ge20_rec_invar",  max(abs(ge20$recall_10k - ge20$recall_2k)), 0, tol = 0)
assert_close("V47_StudyD_S1_ge20_fdr_invar",  max(abs(ge20$fdr_10k - ge20$fdr_2k)), 0, tol = 0)

v3_hist <- read.csv(file.path(sim_dir, "v3_matched_fdr_reps.csv"))
assert_close("V47_StudyD_v3_r30_Q3_t15_fdr",  mean(v3_hist$fdr[abs(v3_hist$rho - 0.3) < 1e-6 & v3_hist$stat == "Q3" & abs(v3_hist$tau - 0.15) < 1e-6]), 0.1028681, tol = 1e-6)
assert_close("V47_StudyD_v3_r30_Q3_t10_rec",  mean(v3_hist$recall[abs(v3_hist$rho - 0.3) < 1e-6 & v3_hist$stat == "Q3" & abs(v3_hist$tau - 0.10) < 1e-6]), 0.7112500, tol = 1e-6)

cu_reps <- read.csv(file.path(sim_dir, "v46_cu_controlled_reps.csv"))
cu_dm   <- cu_reps[cu_reps$condition == "param_diag_mismatch", ]
assert_close("V47_CU_dm_known_bh_0",         sum(cu_dm$known_pair_bh), 0, tol = 0)
assert_close("V47_CU_dm_rep454_lt1_n",       sum(cu_dm$p_known_pair < 1), 2, tol = 0)
assert_close("V47_CU_dm_rep454_p",           unique(round(cu_dm$p_known_pair[cu_dm$p_known_pair < 1], 8)), 0.99950025, tol = 1e-8)
assert_close("V47_CU_dm_hybQ3_mean_pk",      mean(cu_dm$p_known_pair[cu_dm$arm == "hybrid_Q3"]), 0.9999990, tol = 1e-7)
assert_close("V47_CU_dm_hybwTO_mean_pk",     mean(cu_dm$p_known_pair[cu_dm$arm == "hybrid_wTO"]), 0.9999990, tol = 1e-7)
assert_close("V47_CU_dm_poolQ3_mean_pk",     mean(cu_dm$p_known_pair[cu_dm$arm == "pooled_Q3"]), 1.0000000, tol = 1e-7)
assert_close("V47_CU_dm_poolwTO_mean_pk",    mean(cu_dm$p_known_pair[cu_dm$arm == "pooled_wTO"]), 1.0000000, tol = 1e-7)

# 17. Phase 6 Empirical Verifications & New PISA Bifactor Whole-School Bootstraps
vnm_ws_rep <- read.csv(file.path(emp_dir, "PISA_VNM_BF_wholeschool_boot_replications.csv"))
mc4_ws_rep <- read.csv(file.path(emp_dir, "PISA_MC4_BF_wholeschool_boot_replications.csv"))
assert_close("V45_PISA_VNM_BF_ws_200adm", sum(vnm_ws_rep$ok & vnm_ws_rep$converged & vnm_ws_rep$post_check), 200, tol = 0)
assert_close("V45_PISA_MC4_BF_ws_200adm", sum(mc4_ws_rep$ok & mc4_ws_rep$converged & mc4_ws_rep$post_check), 200, tol = 0)

vnm_ws_edge <- read.csv(file.path(emp_dir, "PISA_VNM_BF_wholeschool_boot_edge_stability.csv"))
mc4_ws_edge <- read.csv(file.path(emp_dir, "PISA_MC4_BF_wholeschool_boot_edge_stability.csv"))
assert_close("V45_PISA_VNM_BF_ws_Q02_Q03", vnm_ws_edge$final_frequency[vnm_ws_edge$item_i == "ST267Q02JA" & vnm_ws_edge$item_j == "ST267Q03JA"], 1.000)
assert_close("V45_PISA_VNM_BF_ws_Q02_Q06", vnm_ws_edge$final_frequency[vnm_ws_edge$item_i == "ST267Q02JA" & vnm_ws_edge$item_j == "ST267Q06JA"], 0.895)
assert_close("V45_PISA_MC4_BF_ws_Q02_Q03", mc4_ws_edge$final_frequency[mc4_ws_edge$item_i == "ST267Q02JA" & mc4_ws_edge$item_j == "ST267Q03JA"], 0.960)

vnm_split <- read.csv(file.path(emp_dir, "PISA_VNM_1F_hybrid_Q3_Q3wz_split_het.csv"))
vnm_pool  <- read.csv(file.path(emp_dir, "PISA_VNM_1F_pooled_Q3_Q3wz_in_het.csv"))
assert_close("V45_PISA_VNM_split_Q04_Q08_p", vnm_split$p_het[vnm_split$item_i == "ST267Q04JA" & vnm_split$item_j == "ST267Q08JA"], 0.0069965)
assert_close("V45_PISA_VNM_split_Q04_Q08_padj", vnm_split$p_het_adj[vnm_split$item_i == "ST267Q04JA" & vnm_split$item_j == "ST267Q08JA"], 0.0909545)
assert_close("V45_PISA_VNM_pool_Q04_Q08_p", vnm_pool$p_het[vnm_pool$item_i == "ST267Q04JA" & vnm_pool$item_j == "ST267Q08JA"], 0.0004998)
assert_close("V45_PISA_VNM_pool_Q04_Q08_padj", vnm_pool$p_het_adj[vnm_pool$item_i == "ST267Q04JA" & vnm_pool$item_j == "ST267Q08JA"], 0.0024988)

pisa_cs <- read.csv(file.path(emp_dir, "PISA_v4_common_split_summary.csv"))
assert_close("V45_PISA_2F_VNM_het", pisa_cs$n_het_BH[pisa_cs$dataset == "VNM" & pisa_cs$model == "2F_Wording"], 0, tol = 0)
assert_close("V45_PISA_2F_MC4_het", pisa_cs$n_het_BH[pisa_cs$dataset == "MC4_bal" & pisa_cs$model == "2F_Wording"], 8, tol = 0)

wgt <- read.csv(file.path(arch_dir, "PISA_VNM_WFSTUWT_sensitivity.csv"))
w1f <- wgt[wgt$model == "1F", ]
wbf <- wgt[wgt$model == "Bifactor_Neg", ]
assert_close("V45_PISA_wgt_1F_Q3", cor(w1f$Q3_unweighted, w1f$Q3_W_FSTUWT), 0.99854, tol = 1e-4)
assert_close("V45_PISA_wgt_BF_Q3", cor(wbf$Q3_unweighted, wbf$Q3_W_FSTUWT), 0.99559, tol = 1e-4)
assert_close("V46_PISA_wgt_1F_wTO", cor(w1f$wTO_unweighted, w1f$wTO_W_FSTUWT), 0.99668, tol = 1e-4)
assert_close("V46_PISA_wgt_BF_wTO", cor(wbf$wTO_unweighted, wbf$wTO_W_FSTUWT), 0.98917, tol = 1e-4)
wgt_new <- read.csv(file.path(emp_dir, "PISA_VNM_WFSTUWT_sensitivity.csv"))
wgt_cols <- c("wTO_unweighted", "wTO_W_FSTUWT", "Q3_unweighted", "Q3_W_FSTUWT")
assert_close("V46_PISA_wgt_portable_parity", max(abs(as.matrix(wgt[, wgt_cols]) - as.matrix(wgt_new[, wgt_cols]))) < 1e-12, 1, tol = 0)

res <- do.call(rbind, checks)
print(res, row.names = FALSE)
n_fail <- sum(!res$pass)
cat(sprintf("\nVerified %d checks: %d passed, %d failed.\n", nrow(res), sum(res$pass), n_fail))
if (n_fail > 0) quit(status = 1)
