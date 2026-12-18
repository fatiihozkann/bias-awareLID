#!/usr/bin/env Rscript
# Portable Publication-Grade APA 7 Figures for Group-Aware LID Screening (Version 4.8)
# Generates Main Fig1-Fig5 & Supplement FigS1-FigS8 (.pdf and .png at 300 DPI)
# Usage: Rscript make_figures_v4.8.R [--only=Fig1_pipeline,Fig2_wto_vs_q3,...] [--skip-impact]
args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])), winslash = "/", mustWork = FALSE))
} else getwd()
source(file.path(script_dir, "simulations", "sim_helpers_v4.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(dplyr)
  library(tidyr)
  library(grid)
  library(ragg)
})

arch_dir <- file.path(REV_ROOT, "analysis", "archived")
sim_dir  <- file.path(REV_ROOT, "analysis", "simulations")
emp_dir  <- file.path(REV_ROOT, "analysis", "empirical")
fig_dir  <- file.path(REV_ROOT, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

cli_args <- commandArgs(trailingOnly = TRUE)
only_arg <- grep("^--only=", cli_args, value = TRUE)
only_set <- if (length(only_arg)) strsplit(sub("^--only=", "", only_arg[1]), ",")[[1]] else NULL
skip_impact <- any(grepl("^--skip-impact$", cli_args))

oi_blue    <- "#0072B2"
oi_orange  <- "#D55E00"
oi_amber   <- "#E69F00"
oi_green   <- "#009E73"
oi_purple  <- "#CC79A7"
oi_skyblue <- "#56B4E9"
ink        <- "#1E293B"
muted      <- "#52606D"
grid_col   <- "#E2E8F0"
bg_tint    <- "#F8FAFC"
base_font  <- "Arial"

theme_apa <- function(base_size = 11.2) {
  theme_minimal(base_size = base_size, base_family = base_font) +
    theme(
      text               = element_text(color = ink, family = base_font),
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      axis.text          = element_text(size = base_size - 0.8, color = ink),
      axis.title         = element_text(size = base_size, color = ink),
      axis.line          = element_line(linewidth = 0.35, color = muted),
      axis.ticks         = element_line(linewidth = 0.3, color = muted),
      axis.ticks.length  = unit(2.5, "pt"),
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(linewidth = 0.25, color = grid_col),
      panel.grid.major.x = element_blank(),
      panel.spacing      = unit(12, "pt"),
      plot.title         = element_text(size = base_size + 1.0, face = "bold", hjust = 0, margin = margin(b = 5)),
      plot.subtitle      = element_text(size = base_size - 0.9, color = muted, hjust = 0, margin = margin(b = 6)),
      strip.text         = element_text(size = base_size - 0.4, face = "bold", color = ink, hjust = 0),
      strip.background   = element_rect(fill = bg_tint, color = NA),
      legend.position    = "bottom",
      legend.title       = element_blank(),
      legend.text        = element_text(size = base_size - 0.9),
      legend.key.width   = unit(16, "pt"),
      legend.key.height  = unit(10, "pt"),
      plot.margin        = margin(8, 12, 8, 10)
    )
}
theme_set(theme_apa(11.2))

fmt_prob <- function(x) {
  ifelse(is.na(x), "", ifelse(x == 0, "0", ifelse(x == 1, "1.00", sub("^0\\.", ".", sprintf("%.2f", x)))))
}
fmt_prob3 <- function(x) {
  ifelse(is.na(x), "", ifelse(x == 0, "0", ifelse(x == 1, "1.000", sub("^0\\.", ".", sprintf("%.3f", x)))))
}

save_fig <- function(plot_obj, name, width, height) {
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  ragg::agg_png(png_path, width = width, height = height, units = "in", res = 300, background = "white")
  print(plot_obj)
  dev.off()
  if (capabilities("aqua")) {
    quartz(type = "pdf", file = pdf_path, width = width, height = height, family = base_font, bg = "white")
  } else {
    cairo_pdf(pdf_path, width = width, height = height, family = base_font, bg = "white")
  }
  print(plot_obj)
  dev.off()
  cat(sprintf("Saved %s (.png & .pdf, %.1fx%.1f in)\n", name, width, height))
}

# ==============================================================================
# FIG 1: Group-Aware Screening & Split-Sample Confirmation Pipeline (v0.4.2)
# ==============================================================================
make_fig1 <- function() {
  boxes <- data.frame(
    xmin = c(0.2, 3.8, 7.6,  7.6, 12.0, 15.6, 19.6, 19.6,  0.2),
    xmax = c(3.4, 7.2, 11.5, 11.5, 15.1, 19.1, 23.6, 23.6, 23.6),
    ymin = c(3.35, 3.35, 4.55, 1.95, 3.35, 3.35, 4.55, 1.95, 0.15),
    ymax = c(6.35, 6.35, 6.95, 4.25, 6.35, 6.35, 6.95, 4.25, 1.62),
    fill = c("#EEF5FA", "#EEF5FA", "#F0F9F6", "#FFF8EB", "#EEF5FA", "#EEF5FA", "#EBF7F3", "#FDF0EB", "#F8FAFC"),
    col  = c(oi_blue, oi_blue, oi_green, oi_amber, oi_blue, oi_blue, oi_green, oi_orange, muted),
    lty  = c(rep("solid", 8), "dashed"),
    stringsAsFactors = FALSE
  )
  titles <- data.frame(
    x = c(1.8, 5.5, 9.55, 9.55, 13.55, 17.35, 21.6, 21.6, 11.9),
    y = c(5.98, 5.98, 6.58, 3.88, 5.98, 5.98, 6.58, 3.88, 1.34),
    txt = c(
      "1. Split & Disc. CFA (D)",
      "2. Centering on C\u2070_D",
      "3a. Screening Stats (T_ij -> S_ij)",
      "3b. Stage-1 Reference (B)",
      "4. Candidate Set (E\u2080)",
      "5a. Conf. CFA (C) & Stage 2",
      "5b. Het. Not Detected",
      "5c. Heterogeneous",
      "Exploratory vs. Confirmatory Inference, Estimands, & Exchangeability"
    ),
    col = c(oi_blue, oi_blue, oi_green, "#9A5B00", oi_blue, oi_blue, oi_green, oi_orange, ink),
    stringsAsFactors = FALSE
  )
  bodies <- data.frame(
    x = c(1.8, 5.5, 9.55, 9.55, 13.55, 17.35, 21.6, 21.6, 11.9),
    y = c(4.56, 4.56, 5.48, 2.90, 4.56, 4.56, 5.48, 2.90, 0.66),
    txt = c(
      "Stratified 50/50 split D / C;\nfit Discovery CFA on D only\n(MLR/FIML; OLS resid E_D).\n[Study E: WLSMV poly. proj.]",
      "Center D residual corr.\non baseline C\u2070_D:\nQ\u2083* = R_E \u2212 C\u2070_D.\nAllow \u0398 cov. if CU model.",
      "Pairwise T_ij (|Q\u2083*| or wTO):\n\u2022 pooled: S_ij = T_ij^(pool)\n\u2022 hybrid: S_ij = max(T_pool, max_g T^(g))",
      "B >= m/q \u2212 1 draws:\n\u2022 Within-group column perm.\n\u2022 Parametric LI / CU (0.4.2)",
      "Filter Stage-1 pairs\nfrom Discovery D:\nBH q <= .05 AND S_ij > \u03c4.",
      "Fit separate Conf. CFA\non C -> C\u2070_C & E_C;\npermute group labels across\nprespecified E\u2080 (Q3_weighted_z).",
      "Between-group null not\nrejected (p_het,BH > .05).\nReport p_het & p_het,adj.",
      "Group-varying or opp.-sign\nprojected residual corr.\n(p_het,BH <= .05). Verify MI.",
      "Separate D and C CFA fits prevent discovery-to-confirmation leakage (3.0%\u20133.8% null vs. 13.4%\u201317.2% in-sample exploratory).\nValid Stage-2 label permutations still require group exchangeability under H\u2080 (noninvariance, unequal distributions, or school clusters break exchangeability)."
    ),
    stringsAsFactors = FALSE
  )
  arrows_df <- data.frame(
    x    = c(3.4, 7.2, 7.2, 11.5, 11.5, 15.1, 19.1, 19.1),
    xend = c(3.8, 7.6, 7.6, 12.0, 12.0, 15.6, 19.6, 19.6),
    y    = c(4.85, 5.35, 4.25, 5.55, 3.35, 4.85, 5.35, 4.25),
    yend = c(4.85, 5.75, 3.25, 5.05, 4.55, 4.85, 5.75, 3.25),
    col  = c(ink, ink, ink, ink, ink, ink, oi_green, oi_orange)
  )
  ggplot() +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                                fill = fill, color = col, linetype = lty), linewidth = 0.82) +
    scale_fill_identity() + scale_color_identity() + scale_linetype_identity() +
    geom_segment(data = arrows_df, aes(x = x, xend = xend, y = y, yend = yend, color = col),
                 linewidth = 0.78, arrow = arrow(length = unit(6, "pt"), type = "closed")) +
    geom_text(data = titles, aes(x = x, y = y, label = txt, color = col),
              fontface = "bold", size = 3.00, family = base_font) +
    geom_text(data = bodies, aes(x = x, y = y, label = txt),
              color = ink, size = 2.70, lineheight = 1.20, family = base_font) +
    coord_cartesian(xlim = c(0, 23.8), ylim = c(0.02, 7.15), expand = FALSE) +
    labs(title = "Group-Aware Residual-Network Screening & Split-Sample Confirmation (biasawareLID v0.4.2)") +
    theme_void(base_family = base_font) +
    theme(plot.background = element_rect(fill = "white", color = NA),
          plot.title = element_text(size = 13.0, face = "bold", color = ink, hjust = 0, margin = margin(b = 8, l = 6)),
          plot.margin = margin(10, 10, 10, 10))
}

# ==============================================================================
# FIG 2: 108-Condition Resolution Comparison (A,B), Disjoint (C), & Study D (D)
# ==============================================================================
make_fig2 <- function() {
  mr <- read.csv(file.path(arch_dir, "main_replications.csv"))
  sum_hist <- function(col_val, mlbl, metric_lbl) {
    mr |>
      group_by(p, rho) |>
      summarise(est = mean(.data[[col_val]], na.rm = TRUE),
                se = sd(.data[[col_val]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[col_val]]))),
                .groups = "drop") |>
      mutate(lower = pmax(0, est - 1.96 * se), upper = pmin(1, est + 1.96 * se),
             method = mlbl, metric = metric_lbl)
  }
  gr <- read.csv(file.path(sim_dir, "v45_baseline_grid_B10000_summary.csv")) |>
    filter(B == 10000, method %in% c("Q3_nopenalty", "wTO_nopenalty"))
  gr_rows <- bind_rows(
    transmute(gr, p, rho, est = recall_mean, se = recall_se,
              lower = pmax(0, est - 1.96 * se), upper = pmin(1, est + 1.96 * se),
              method = ifelse(method == "Q3_nopenalty", "Reeval. 0.4.2 |Q3*| (B=10k)", "Reeval. 0.4.2 wTO (B=10k)"),
              metric = "Recall"),
    transmute(gr, p, rho, est = fdr_uncond_mean, se = fdr_uncond_se,
              lower = pmax(0, est - 1.96 * se), upper = pmin(1, est + 1.96 * se),
              method = ifelse(method == "Q3_nopenalty", "Reeval. 0.4.2 |Q3*| (B=10k)", "Reeval. 0.4.2 wTO (B=10k)"),
              metric = "FDR")
  )

  df_ab <- bind_rows(
    sum_hist("recall",       "Hist. 0.3.0 wTO (B=2k)",    "Recall"),
    sum_hist("q3_20_recall", "Centered |Q3*| > .20",      "Recall"),
    sum_hist("uva20_recall", "UVA > .20",                 "Recall"),
    sum_hist("fdr_uncond",   "Hist. 0.3.0 wTO (B=2k)",    "FDR"),
    sum_hist("q3_20_fdr",    "Centered |Q3*| > .20",      "FDR"),
    sum_hist("uva20_fdr",    "UVA > .20",                 "FDR"),
    gr_rows
  ) |>
    mutate(
      p_fac = factor(p, levels = c(10, 20, 30), labels = c("p = 10", "p = 20", "p = 30")),
      method = factor(method, levels = c(
        "Hist. 0.3.0 wTO (B=2k)",
        "Reeval. 0.4.2 wTO (B=10k)",
        "Reeval. 0.4.2 |Q3*| (B=10k)",
        "Centered |Q3*| > .20",
        "UVA > .20"
      ))
    )

  m_cols <- c(
    "Hist. 0.3.0 wTO (B=2k)"      = oi_skyblue,
    "Reeval. 0.4.2 wTO (B=10k)"   = oi_purple,
    "Reeval. 0.4.2 |Q3*| (B=10k)" = oi_blue,
    "Centered |Q3*| > .20"        = oi_green,
    "UVA > .20"                   = oi_orange
  )
  m_shps <- c(
    "Hist. 0.3.0 wTO (B=2k)"      = 1,
    "Reeval. 0.4.2 wTO (B=10k)"   = 15,
    "Reeval. 0.4.2 |Q3*| (B=10k)" = 16,
    "Centered |Q3*| > .20"        = 17,
    "UVA > .20"                   = 18
  )
  m_ltys <- c(
    "Hist. 0.3.0 wTO (B=2k)"      = "dashed",
    "Reeval. 0.4.2 wTO (B=10k)"   = "dotdash",
    "Reeval. 0.4.2 |Q3*| (B=10k)" = "solid",
    "Centered |Q3*| > .20"        = "dotted",
    "UVA > .20"                   = "longdash"
  )

  pA <- ggplot(filter(df_ab, metric == "Recall"), aes(rho, est, color = method, shape = method, linetype = method)) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.012, linewidth = 0.4) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.1) +
    facet_wrap(~p_fac, nrow = 1) +
    scale_color_manual(values = m_cols) + scale_shape_manual(values = m_shps) + scale_linetype_manual(values = m_ltys) +
    scale_x_continuous(breaks = c(.10, .30, .50), labels = c(".10", ".30", ".50"), limits = c(.06, .54)) +
    scale_y_continuous(limits = c(0, 1.03), breaks = c(0, .25, .50, .75, 1.00), labels = fmt_prob) +
    labs(title = "A   108-condition recall (Hist. B=2k vs. Reeval. B=10k)", x = NULL, y = "Mean recall") +
    theme(legend.position = "none", plot.title = element_text(size = 10.2))

  pB <- ggplot(filter(df_ab, metric == "FDR"), aes(rho, est, color = method, shape = method, linetype = method)) +
    geom_hline(yintercept = .05, linetype = "dashed", linewidth = 0.4, color = muted) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.012, linewidth = 0.4) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.1) +
    facet_wrap(~p_fac, nrow = 1) +
    scale_color_manual(values = m_cols) + scale_shape_manual(values = m_shps) + scale_linetype_manual(values = m_ltys) +
    scale_x_continuous(breaks = c(.10, .30, .50), labels = c(".10", ".30", ".50"), limits = c(.06, .54)) +
    scale_y_continuous(limits = c(0, 0.72), breaks = c(0, .20, .40, .60), labels = fmt_prob) +
    labs(title = "B   108-condition unconditional Stage-1 FDR by test length",
         x = expression("Planted dependence strength " * rho), y = "Unconditional FDR") +
    theme(strip.text = element_blank(), legend.position = "bottom") +
    guides(color = guide_legend(nrow = 2))

  e1a <- read.csv(file.path(arch_dir, "ext1a_disjoint_summary.csv"))
  df_c <- bind_rows(
    transmute(e1a, p, rho, stat, metric = "Recall", est = recall_mean, se = recall_se),
    transmute(e1a, p, rho, stat, metric = "FDR",    est = fdr_mean,    se = fdr_se)
  ) |>
    mutate(lower = pmax(0, est - 1.96 * se), upper = pmin(1, est + 1.96 * se),
           p_fac = factor(p, levels = c(10, 20), labels = c("italic(p) == 10", "italic(p) == 20")),
           stat_lbl = factor(stat, levels = c("Q3", "wTO"), labels = c("|Q3*|", "wTO")),
           metric = factor(metric, levels = c("Recall", "FDR")))

  stat_cols <- c("|Q3*|" = oi_blue, "wTO" = oi_orange)
  pC <- ggplot(df_c, aes(rho, est, color = stat_lbl, linetype = metric, shape = metric, group = interaction(stat_lbl, metric))) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.01, linewidth = 0.45) +
    geom_line(linewidth = 0.75) + geom_point(size = 2.3) +
    facet_wrap(~p_fac, nrow = 1, labeller = label_parsed) +
    scale_color_manual(values = stat_cols) +
    scale_linetype_manual(values = c("Recall" = "solid", "FDR" = "dashed")) +
    scale_shape_manual(values = c("Recall" = 16, "FDR" = 17)) +
    scale_x_continuous(breaks = c(.30, .50), labels = c(".30", ".50"), limits = c(.25, .55)) +
    scale_y_continuous(limits = c(0, 1.03), breaks = c(0, .25, .50, .75, 1.00), labels = fmt_prob) +
    labs(title = "C   Disjoint pairs (parametric null, R = 100/cell, B = 2,000)",
         x = expression("Planted dependence strength " * rho), y = "Proportion") +
    theme(legend.position = "bottom")

  mf <- read.csv(file.path(sim_dir, "v46_studyD_B10000_summary.csv")) |>
    filter(B == 10000, B_het == 10000, recall_mean > 0 | fdr_mean > 0) |>
    mutate(
      rho_fac = factor(rho, levels = c(0.3, 0.4), labels = c("italic(rho) == '.30'", "italic(rho) == '.40'")),
      stat_lbl = factor(stat, levels = c("Q3", "wTO"), labels = c("|Q3*|", "wTO")),
      tau_lbl = sprintf("%.2f", tau)
    )
  lbl_pts <- mf |>
    filter((stat == "Q3" & tau %in% c(0.10, 0.15, 0.20) & rho == 0.4) |
           (stat == "Q3" & tau %in% c(0.10, 0.15) & rho == 0.3) |
           (stat == "wTO" & tau %in% c(0.10, 0.15))) |>
    mutate(
      dx = dplyr::case_when(
        stat == "Q3"  & rho == 0.4 & tau == 0.20 ~  0.095,
        stat == "Q3"  & rho == 0.4               ~ -0.025,
        stat == "Q3"  & rho == 0.3 & tau == 0.15 ~ -0.020,
        stat == "Q3"  & rho == 0.3 & tau == 0.10 ~  0.030,
        stat == "Q3"  & rho == 0.3               ~ -0.035,
        stat == "wTO" & rho == 0.3 & tau == 0.15 ~  0.085,
        stat == "wTO" & rho == 0.4 & tau == 0.15 ~  0.075,
        TRUE                                      ~  0.065
      ),
      dy = dplyr::case_when(
        stat == "Q3"  & rho == 0.4 & tau == 0.20 ~ -0.015,
        stat == "Q3"  & rho == 0.3 & tau == 0.10 ~  0.075,
        stat == "Q3"                             ~  0.055,
        stat == "wTO" & rho == 0.3 & tau == 0.15 ~ -0.045,
        TRUE                                      ~ -0.060
      )
    )

  pD <- ggplot(mf, aes(fdr_mean, recall_mean, color = stat_lbl, group = stat_lbl)) +
    geom_path(linewidth = 0.85) +
    geom_point(aes(shape = stat_lbl), size = 2.3) +
    geom_text(data = lbl_pts,
              aes(x = fdr_mean + dx, y = recall_mean + dy, label = paste0("\u03c4=", tau_lbl)),
              size = 2.9, family = base_font, show.legend = FALSE) +
    facet_wrap(~rho_fac, nrow = 1, labeller = label_parsed) +
    scale_color_manual(values = stat_cols) + scale_shape_manual(values = c("|Q3*|" = 16, "wTO" = 17)) +
    scale_x_continuous(limits = c(-0.04, 0.88), breaks = c(0, .20, .40, .60, .80), labels = fmt_prob) +
    scale_y_continuous(limits = c(-0.02, 1.10), breaks = c(0, .25, .50, .75, 1.00), labels = fmt_prob) +
    labs(title = "D   Clustered cliques (Study D, p=20, B=B_het=10k): Sweep across \u03c4",
         x = "Empirical Stage-1 FDR", y = "Stage-1 clique recall") +
    theme(legend.position = "bottom", plot.title = element_text(size = 10.2))

  ((pA / pB + plot_layout(heights = c(1, 0.96))) | (pC / pD)) + plot_layout(widths = c(1.06, 1.02))
}

# ==============================================================================
# FIG 3: Genuine MG-CFA Covariance-Equality Benchmark (Continuous / Poly / Dich)
# ==============================================================================
make_fig3 <- function() {
  e4 <- read.csv(file.path(sim_dir, "v3_mgcfa_benchmark_summary.csv"))
  keep_m <- c(
    "mlr_pooled_Q3_wz",
    "mlr_hybrid_insample_Q3_wz",
    "mlr_hybrid_split_Q3_wz",
    "mgcfa_mlr_all45_wald_bh",
    "mgcfa_mlr_matchedE0_split_lrt_bh",
    "wlsmv_poly_pooled_Q3_wz",
    "wlsmv_poly_hybrid_split_Q3_wz",
    "mgcfa_wlsmv_all45_wald_bh",
    "mgcfa_wlsmv_matchedE0_split_lrt_bh"
  )
  m_lbls <- c(
    "mlr_pooled_Q3_wz"                   = "MLR Pooled |Q3*| (Weighted-z)",
    "mlr_hybrid_insample_Q3_wz"          = "MLR Hybrid In-Sample [Exploratory]",
    "mlr_hybrid_split_Q3_wz"             = "MLR Hybrid Split-Sample",
    "mgcfa_mlr_all45_wald_bh"            = "MG-CFA MLR All-45 Wald",
    "mgcfa_mlr_matchedE0_split_lrt_bh"   = "MG-CFA MLR Matched-E\u2080 Split-LRT",
    "wlsmv_poly_pooled_Q3_wz"            = "WLSMV/Poly Pooled |Q3*|",
    "wlsmv_poly_hybrid_split_Q3_wz"      = "WLSMV/Poly Hybrid Split-Sample",
    "mgcfa_wlsmv_all45_wald_bh"          = "MG-CFA WLSMV All-45 Wald",
    "mgcfa_wlsmv_matchedE0_split_lrt_bh" = "MG-CFA WLSMV Matched-E\u2080 Split Scaled-Diff."
  )
  df <- e4 |>
    filter(method %in% keep_m) |>
    mutate(
      dtype = factor(dtype, levels = c("continuous", "polytomous", "dichotomous"),
                     labels = c("Continuous (R = 300)", "Polytomous 5-Cat. (R = 200)", "Dichotomous (R = 200)")),
      method_f = factor(m_lbls[method], levels = rev(unname(m_lbls)))
    )

  df_long <- bind_rows(
    transmute(df, dtype, method_f, metric = "GS Heterogeneity Sensitivity", est = het_overall_gs_mean, se = het_overall_gs_se),
    transmute(df, dtype, method_f, metric = "Localization FDR",             est = het_fdr_mean,        se = het_fdr_se)
  ) |>
    mutate(
      lower = pmax(0, est - 1.96 * se),
      upper = pmin(1, est + 1.96 * se),
      metric = factor(metric, levels = c("GS Heterogeneity Sensitivity", "Localization FDR"))
    )

  ggplot(df_long, aes(est, method_f, color = metric, shape = metric)) +
    geom_vline(xintercept = .05, linetype = "dashed", color = muted, linewidth = 0.4) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0.25, linewidth = 0.45,
                  position = position_dodge(width = 0.45)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.45)) +
    facet_wrap(~dtype, nrow = 1, scales = "fixed") +
    scale_color_manual(values = c("GS Heterogeneity Sensitivity" = oi_blue, "Localization FDR" = oi_orange)) +
    scale_shape_manual(values = c("GS Heterogeneity Sensitivity" = 16, "Localization FDR" = 17)) +
    scale_x_continuous(limits = c(0, 1.05), breaks = c(0, .25, .50, .75, 1.00), labels = fmt_prob) +
    labs(title = "Group-Aware Screening vs. MG-CFA Residual-Covariance Equality Tests",
         x = "Mean proportion (95% MC error bars; dashed line = BH target of .05)", y = NULL) +
    theme(panel.grid.major.y = element_line(linewidth = 0.25, color = grid_col),
          panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col))
}

# ==============================================================================
# FIG 4: Disaggregated Global Null (A) & Split-Sample False Het. Control (B)
# ==============================================================================
make_fig4 <- function() {
  nr <- read.csv(file.path(arch_dir, "null_replications.csv"))
  mk_nr_row <- function(pv, col_nm, lbl_txt, design_grp) {
    sub <- nr[nr$p == pv, ]
    k <- sum(sub[[col_nm]] > 0); n <- nrow(sub)
    w <- wilson_ci(k, n)
    data.frame(design = design_grp, lbl = lbl_txt, est = k / n, lo = w[["lower"]], hi = w[["upper"]], grp = "Pooled", stringsAsFactors = FALSE)
  }

  bn <- read.csv(file.path(sim_dir, "v45_baseline_null_B5000_summary.csv")) |>
    filter(arm %in% c("pooled_wTO", "pooled_Q3"))
  bn_rows <- bn |>
    filter((B == 5000) | (p == 20 & B == 2000 & ref_method == "parametric" & arm == "pooled_wTO")) |>
    transmute(
      design = "18-Cell Null\n(R = 1,800/p)",
      lbl = sprintf("Matched p=%d (B=%s) %s %s", p, format(B, big.mark = ","),
                    ifelse(ref_method == "shuffled", "Shuf.", "Param."),
                    ifelse(arm == "pooled_Q3", "Pooled |Q3*|", "Pooled wTO")),
      est = any_sel_mean, lo = any_sel_ci_low, hi = any_sel_ci_high, grp = "Pooled"
    )

  gn10 <- read.csv(file.path(sim_dir, "v3_global_null_summary.csv")) |>
    filter(p == 10) |>
    transmute(
      design = "Targeted\n(R = 1,000)",
      lbl = paste0("p=10, 850/150 (B=2k, R=1k) ", ifelse(screen == "pooled", "Pooled ", "Hybrid "),
                   ifelse(stat == "Q3", "|Q3*|", "wTO")),
      est = any_sel_mean, lo = any_sel_ci_low, hi = any_sel_ci_high,
      grp = ifelse(screen == "pooled", "Pooled", "Hybrid")
    )

  gn30 <- read.csv(file.path(sim_dir, "v45_p30_global_null_summary.csv")) |>
    transmute(
      design = "Targeted\n(R = 1,000)",
      lbl = paste0("p=30, 250/250 (B=10k, R=1k) ", ifelse(screen == "pooled", "Pooled ", "Hybrid "),
                   ifelse(stat == "Q3", "|Q3*|", "wTO")),
      est = any_sel_mean, lo = any_sel_ci_low, hi = any_sel_ci_high,
      grp = ifelse(screen == "pooled", "Pooled", "Hybrid")
    )

  df_a <- bind_rows(
    mk_nr_row(10, "final_perm",  "Arch. 0.3.0 p=10 (B=2k) Shuf. Pooled wTO",  "18-Cell Null\n(R = 1,800/p)"),
    mk_nr_row(10, "final_param", "Arch. 0.3.0 p=10 (B=2k) Param. Pooled wTO", "18-Cell Null\n(R = 1,800/p)"),
    mk_nr_row(20, "final_perm",  "Arch. 0.3.0 p=20 (B=2k, Trunc.) Shuf.",     "18-Cell Null\n(R = 1,800/p)"),
    mk_nr_row(20, "final_param", "Arch. 0.3.0 p=20 (B=2k, Trunc.) Param.",    "18-Cell Null\n(R = 1,800/p)"),
    bn_rows,
    gn10,
    gn30
  )
  df_a$design <- factor(df_a$design, levels = c("18-Cell Null\n(R = 1,800/p)", "Targeted\n(R = 1,000)"))
  df_a$lbl <- factor(df_a$lbl, levels = rev(unique(df_a$lbl)))

  pA <- ggplot(df_a, aes(est, lbl, color = grp)) +
    geom_vline(xintercept = .05, linetype = "dashed", color = oi_orange, linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.5) +
    geom_point(size = 2.4) +
    geom_text(aes(x = hi + 0.003, label = fmt_prob3(est)), hjust = 0, size = 2.8, family = base_font, color = ink, show.legend = FALSE) +
    facet_grid(design ~ ., scales = "free_y", space = "free_y") +
    scale_color_manual(values = c("Pooled" = oi_blue, "Hybrid" = oi_purple)) +
    scale_x_continuous(limits = c(0, 0.115), breaks = c(0, .025, .05, .075, .10), labels = fmt_prob3) +
    labs(title = "A   Global-null selection rate by test length & resolution (95% CI)",
         x = "Probability of >= 1 selected pair", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col),
          panel.grid.major.y = element_line(linewidth = 0.25, color = grid_col))

  sn <- read.csv(file.path(sim_dir, "v3_split_null_summary.csv"))
  lbl_map <- c(
    "pooled_in_sample_wTO_wTO_dev"         = "Pooled In-Sample (wTO + wTO_dev)",
    "pooled_in_sample_Q3_Q3_weighted_z"   = "Pooled In-Sample (|Q3*| + Weighted-z)",
    "hybrid_in_sample_wTO_wTO_dev"        = "Hybrid In-Sample [Exploratory] (wTO)",
    "hybrid_in_sample_Q3_Q3_weighted_z"   = "Hybrid In-Sample [Exploratory] (|Q3*|)",
    "hybrid_split_sample_wTO_wTO_dev"     = "Hybrid Split-Sample [Confirmatory] (wTO)",
    "hybrid_split_sample_Q3_Q3_weighted_z"= "Hybrid Split-Sample [Confirmatory] (|Q3*|)"
  )
  df_b <- sn |>
    mutate(
      lbl = factor(lbl_map[arm], levels = rev(unname(lbl_map))),
      inf_grp = factor(ifelse(inference == "split_sample", "Split-Sample Confirmatory",
                              ifelse(screen == "pooled", "Pooled Baseline", "In-Sample Hybrid (Exploratory)")),
                       levels = c("Pooled Baseline", "In-Sample Hybrid (Exploratory)", "Split-Sample Confirmatory"))
    )

  pB <- ggplot(df_b, aes(het_false_any_mean, lbl, color = inf_grp)) +
    geom_vline(xintercept = .05, linetype = "dashed", color = oi_orange, linewidth = 0.5) +
    geom_errorbar(aes(xmin = het_false_any_ci_low, xmax = het_false_any_ci_high), orientation = "y", width = 0.25, linewidth = 0.55) +
    geom_point(size = 2.6) +
    geom_text(aes(x = het_false_any_ci_high + 0.006, label = fmt_prob3(het_false_any_mean)),
              hjust = 0, size = 3.0, family = base_font, color = ink, show.legend = FALSE) +
    scale_color_manual(values = c("Pooled Baseline" = oi_blue,
                                  "In-Sample Hybrid (Exploratory)" = oi_orange,
                                  "Split-Sample Confirmatory" = oi_green)) +
    scale_x_continuous(limits = c(0, 0.245), breaks = c(0, .05, .10, .15, .20), labels = fmt_prob) +
    labs(title = "B   Complete heterogeneity null (unequal n = 200/600, R = 500)",
         x = "Probability of >= 1 false heterogeneity flag", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col),
          panel.grid.major.y = element_line(linewidth = 0.25, color = grid_col))

  pA / pB + plot_layout(heights = c(1.65, 0.85))
}

# ==============================================================================
# FIG 5: Empirical Person-Level vs Whole-School Bootstrap Stability (All 5 Series)
# ==============================================================================
make_fig5 <- function() {
  prep_boot_pair <- function(fn_person, fn_cluster, ds_lbl, n_top = 5L) {
    dp <- read.csv(file.path(emp_dir, fn_person)) |>
      head(n_top) |>
      mutate(pair = gsub("--", "\u2013", gsub("BSBM19|ST267Q0|JA", "", paste(item_i, item_j, sep = "--"))),
             pct = 100 * final_frequency_admissible,
             dataset = ds_lbl,
             unit = "Person bootstrap")
    dc <- read.csv(file.path(emp_dir, fn_cluster)) |>
      mutate(pair = gsub("--", "\u2013", gsub("BSBM19|ST267Q0|JA", "", paste(item_i, item_j, sep = "--"))),
             pct = 100 * final_frequency_admissible,
             dataset = ds_lbl,
             unit = "Whole-school bootstrap") |>
      filter(pair %in% dp$pair)
    bind_rows(dp, dc)
  }
  df <- bind_rows(
    prep_boot_pair("TIMSS_Bifactor_person_boot_edge_stability.csv", "TIMSS_Bifactor_wholeschool_boot_edge_stability.csv",
                   "TIMSS 2019 Bifactor (268 sch.)", 5L),
    prep_boot_pair("PISA_VNM_1F_person_boot_edge_stability.csv", "PISA_VNM_1F_wholeschool_boot_edge_stability.csv",
                   "PISA Vietnam 1F (178 sch.)", 5L),
    prep_boot_pair("PISA_VNM_BF_person_boot_edge_stability.csv", "PISA_VNM_BF_wholeschool_boot_edge_stability.csv",
                   "PISA Vietnam Bifactor (178 sch.)", 5L),
    prep_boot_pair("PISA_MC4_1F_person_boot_edge_stability.csv", "PISA_MC4_1F_wholeschool_boot_edge_stability.csv",
                   "PISA 4-Country 1F (919 sch.)", 5L),
    prep_boot_pair("PISA_MC4_BF_person_boot_edge_stability.csv", "PISA_MC4_BF_wholeschool_boot_edge_stability.csv",
                   "PISA 4-Country Bifactor (919 sch.)", 5L)
  )
  df$dataset <- factor(df$dataset, levels = c(
    "TIMSS 2019 Bifactor (268 sch.)",
    "PISA Vietnam 1F (178 sch.)",
    "PISA Vietnam Bifactor (178 sch.)",
    "PISA 4-Country 1F (919 sch.)",
    "PISA 4-Country Bifactor (919 sch.)"
  ))
  df$unit <- factor(df$unit, levels = c("Person bootstrap", "Whole-school bootstrap"))
  ord <- df |> filter(unit == "Person bootstrap") |> arrange(dataset, pct)
  df$pair_u <- factor(paste(df$dataset, df$pair, sep = "||"),
                      levels = paste(ord$dataset, ord$pair, sep = "||"))
  df <- df |>
    mutate(
      lx = ifelse(pct >= 74 & pct < 80, pct - 3.0,
           ifelse(pct >= 80 & pct < 90, 92.2,
           ifelse(pct >= 90, pct + 2.6, pct + 2.8))),
      hj = ifelse(pct >= 74 & pct < 80, 1, 0)
    )

  ggplot(df, aes(pct, pair_u, color = unit, shape = unit)) +
    geom_vline(xintercept = 80, linetype = "dashed", color = muted, linewidth = 0.45) +
    geom_vline(xintercept = 90, linetype = "dotted", color = oi_green, linewidth = 0.55) +
    geom_point(size = 2.5, position = position_dodge(width = 0.52)) +
    geom_text(aes(label = sprintf("%.1f%%", pct), x = lx, hjust = hj),
              position = position_dodge(width = 0.52), size = 2.8, family = base_font, show.legend = FALSE) +
    facet_wrap(~dataset, ncol = 3, scales = "free_y") +
    scale_color_manual(values = c("Person bootstrap" = oi_blue, "Whole-school bootstrap" = oi_orange)) +
    scale_shape_manual(values = c("Person bootstrap" = 16, "Whole-school bootstrap" = 17)) +
    scale_y_discrete(labels = function(x) sub(".*\\|\\|", "", x)) +
    scale_x_continuous(limits = c(0, 128), breaks = c(0, 25, 50, 80, 100), labels = function(x) paste0(x, "%")) +
    labs(title = "Empirical Bootstrap Edge Stability: Person-Level vs. Whole-School Resampling (200/200 Admissible)",
         x = "Admissible selection frequency (%)", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col),
          panel.grid.major.y = element_line(linewidth = 0.25, color = grid_col))
}

# ==============================================================================
# SUPPLEMENT S1: FDR Sensitivity & Centering Equivalence
# ==============================================================================
make_figS1 <- function() {
  e1c <- read.csv(file.path(arch_dir, "ext1c_fdr_decomp_summary.csv")) |>
    mutate(
      arm = paste0(ifelse(centering_source == "fitted", "Fitted CFA", "True Params"), " | ",
                   stat, " | nearPD=", use_nearPD),
      lower = pmax(0, fdr_mean - 1.96 * fdr_se), upper = pmin(1, fdr_mean + 1.96 * fdr_se)
    )
  e1c$arm <- factor(e1c$arm, levels = rev(e1c$arm))
  p1 <- ggplot(e1c, aes(fdr_mean, arm, color = stat)) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y", width = 0.25, linewidth = 0.5) +
    geom_point(size = 2.5) +
    geom_text(aes(x = upper + 0.015, label = fmt_prob3(fdr_mean)), hjust = 0, size = 2.7, show.legend = FALSE) +
    scale_color_manual(values = c("Q3" = oi_blue, "wTO" = oi_orange)) +
    scale_x_continuous(limits = c(0, 0.88), breaks = c(0, .2, .4, .6, .8), labels = fmt_prob) +
    labs(title = "A   Short-scale (p = 10, rho = .50) FDR sensitivity", x = "Mean FDR", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col))

  ce <- read.csv(file.path(arch_dir, "centering_equivalence_summary.csv")) |>
    filter(N == 500, p %in% c(10, 20), rho %in% c(0, 0.3)) |>
    mutate(cond = paste0("p = ", p, ", rho = ", rho))
  p2 <- ggplot(ce, aes(factor(cond), jaccard_E0_mean)) +
    geom_col(fill = oi_green, width = 0.45) +
    geom_text(aes(label = fmt_prob3(jaccard_E0_mean)), vjust = -0.5, size = 2.9, show.legend = FALSE) +
    scale_y_continuous(limits = c(0, 1.15), breaks = c(0, .25, .5, .75, 1), labels = fmt_prob) +
    labs(title = "B   Jaccard agreement on E\u2080: Model vs. Mean centering (N = 500)",
         x = "Condition", y = "Mean Jaccard index")
  p1 / p2 + plot_layout(heights = c(1.2, 0.9))
}

# ==============================================================================
# SUPPLEMENT S2: Historical v0.3.0 Benchmark & Legacy Penalty Behavior
# ==============================================================================
make_figS2 <- function() {
  t4 <- read.csv(file.path(arch_dir, "table4_summary_with_se.csv"))
  df_a <- bind_rows(
    transmute(t4, dtype, method = "Group-aware (v0.3.0)", metric = "Overall GS Het.", est = het_flags_gs_mean / 2),
    transmute(t4, dtype, method = "MG-CFA |r|>.20",       metric = "Overall GS Het.", est = cmp_mag20_affected_recall_mean),
    transmute(t4, dtype, method = "MG-CFA |r|>.10",       metric = "Overall GS Het.", est = cmp_mag10_affected_recall_mean),
    transmute(t4, dtype, method = "MG-CFA z-FDR",         metric = "Overall GS Het.", est = cmp_zfdr_affected_recall_mean),
    transmute(t4, dtype, method = "Group-aware (v0.3.0)", metric = "Any-LID Recall",  est = recall_any_mean),
    transmute(t4, dtype, method = "MG-CFA |r|>.20",       metric = "Any-LID Recall",  est = cmp_mag20_recall_mean),
    transmute(t4, dtype, method = "MG-CFA |r|>.10",       metric = "Any-LID Recall",  est = cmp_mag10_recall_mean),
    transmute(t4, dtype, method = "MG-CFA z-FDR",         metric = "Any-LID Recall",  est = cmp_zfdr_recall_mean)
  ) |>
    mutate(dtype = factor(dtype, levels = c("continuous", "polytomous", "dichotomous"),
                          labels = c("Continuous", "Polytomous", "Dichotomous")))

  pA <- ggplot(df_a, aes(est, method, color = metric, shape = metric)) +
    geom_point(size = 2.6, position = position_dodge(width = 0.4)) +
    facet_wrap(~dtype, nrow = 1) +
    scale_color_manual(values = c("Overall GS Het." = oi_blue, "Any-LID Recall" = oi_green)) +
    scale_x_continuous(limits = c(0, 1.05), breaks = c(0, .25, .5, .75, 1), labels = fmt_prob) +
    labs(title = "A   Historical v0.3.0 benchmark summary (archived, R = 100/format; Dichotomous GS Het. = .125)",
         x = "Proportion", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col))

  mr <- read.csv(file.path(arch_dir, "main_replications.csv")) |>
    mutate(bin = ifelse(n_E0 < 10, "|E\u2080| <= 9 (96.8% of runs)", "|E\u2080| >= 10 (3.2% of runs)"),
           pruned = n_final < n_E0)
  pB_df <- mr |> group_by(bin) |> summarise(pct_pruned = 100 * mean(pruned), n = n(), k = sum(pruned), .groups = "drop")
  pB <- ggplot(pB_df, aes(bin, pct_pruned)) +
    geom_col(fill = c(oi_blue, oi_orange), width = 0.45) +
    geom_text(aes(label = sprintf("%d/%d (%.1f%%)", k, n, pct_pruned)), vjust = -0.5, size = 3.1) +
    scale_y_continuous(limits = c(0, 62), labels = function(x) paste0(x, "%")) +
    labs(title = "B   Legacy 90%-retention penalty pruning frequency across 10,800 main replications",
         x = NULL, y = "Replications with pruning (%)")
  pA / pB + plot_layout(heights = c(1.15, 0.9))
}

# ==============================================================================
# SUPPLEMENT S3: Split-Sample Power & Nonnormality / Noninvariance Robustness
# ==============================================================================
make_figS3 <- function() {
  sp <- read.csv(file.path(sim_dir, "v3_split_power_summary.csv")) |>
    filter(arm %in% c("pooled_in_sample_Q3_Q3_weighted_z", "hybrid_in_sample_Q3_Q3_weighted_z", "hybrid_split_sample_Q3_Q3_weighted_z")) |>
    mutate(
      ds = factor(design, levels = c("minority_800_200_rho40", "minority_800_200_rho50", "oppsign_500_500_pm35"),
                  labels = c("Minority 20% (rho=.40)", "Minority 20% (rho=.50)", "Opposite-Sign (+-.35)")),
      arm_lbl = factor(arm, levels = c("pooled_in_sample_Q3_Q3_weighted_z", "hybrid_in_sample_Q3_Q3_weighted_z", "hybrid_split_sample_Q3_Q3_weighted_z"),
                       labels = c("Pooled\n|Q3*|", "Hybrid\nIn-Sample*", "Hybrid\nSplit-Sample"))
    )
  sp_long <- bind_rows(
    transmute(sp, ds, arm_lbl, metric = "GS Het. Power", est = het_overall_gs_mean),
    transmute(sp, ds, arm_lbl, metric = "Loc. FDR",      est = het_fdr_mean)
  )
  pA <- ggplot(sp_long, aes(arm_lbl, est, fill = metric)) +
    geom_col(position = position_dodge(width = 0.65), width = 0.55) +
    geom_text(aes(label = fmt_prob(est)), position = position_dodge(width = 0.65), vjust = -0.4, size = 2.6, show.legend = FALSE) +
    facet_wrap(~ds, nrow = 1) +
    scale_fill_manual(values = c("GS Het. Power" = oi_blue, "Loc. FDR" = oi_orange)) +
    scale_y_continuous(limits = c(0, 1.12), breaks = c(0, .25, .5, .75, 1), labels = fmt_prob) +
    labs(title = "A   Minority-group and opposite-sign power and localization FDR (R = 500/design)",
         x = NULL, y = "Mean proportion")

  rb_v3 <- read.csv(file.path(sim_dir, "v3_robustness_summary.csv")) |>
    select(scenario, arm, het_false_any_mean, het_false_any_ci_low, het_false_any_ci_high)
  rb_v4 <- read.csv(file.path(sim_dir, "v4_unequal_theta_summary.csv")) |>
    select(scenario, arm, het_false_any_mean, het_false_any_ci_low, het_false_any_ci_high)
  rb <- bind_rows(rb_v3, rb_v4) |>
    mutate(
      sc = factor(scenario,
                  levels = c("skew_psi_unequal_ng", "unequal_theta_2x_null",
                             "comb_noninv_null_het", "comb_noninv_with_gs"),
                  labels = c("Skew chi2 + Unequal psi\n200/600 (Null)",
                             "2x Error variance\nEqual error correlations",
                             "Metric + Scalar Noninv.\nShared pairs",
                             "Metric + Scalar Noninv.\nOne GS pair")),
      arm_lbl = factor(arm, levels = c("pooled_insample_Q3_wz", "hybrid_insample_Q3_wz", "hybrid_split_Q3_wz"),
                       labels = c("Pooled\n|Q3*|", "Hybrid\nIn-Samp.*", "Hybrid\nSplit"))
    )
  pB <- ggplot(rb, aes(arm_lbl, het_false_any_mean, fill = arm_lbl)) +
    geom_hline(yintercept = .05, linetype = "dashed", color = muted) +
    geom_col(width = 0.52) +
    geom_errorbar(aes(ymin = het_false_any_ci_low, ymax = het_false_any_ci_high), width = 0.18, linewidth = 0.45) +
    geom_text(aes(y = het_false_any_ci_high + 0.025, label = fmt_prob3(het_false_any_mean)), size = 3.0) +
    facet_wrap(~sc, nrow = 1) +
    scale_fill_manual(values = c("Pooled\n|Q3*|" = oi_blue, "Hybrid\nIn-Samp.*" = oi_orange, "Hybrid\nSplit" = oi_green)) +
    scale_y_continuous(limits = c(0, 0.72), labels = fmt_prob) +
    labs(title = "B   Off-target flags under skewness, unequal residual variances and noninvariance (R = 300)",
         subtitle = "*Hybrid In-Samp. is exploratory only; Hybrid Split is confirmatory.",
         x = NULL, y = "Prob. >= 1 off-target flag") +
    theme(legend.position = "none")
  pA / pB + plot_layout(heights = c(1.0, 1.05))
}

# ==============================================================================
# SUPPLEMENT S4: PISA RELATST Wording Models (Common-Split CU vs Bifactor)
# ==============================================================================
make_figS4 <- function() {
  ps_pool <- read.csv(file.path(emp_dir, "PISA_v3_screening_summary.csv")) |>
    filter(variant == "pooled_Q3_Q3wz_in", model %in% c("1F", "2F_Wording", "Bifactor_Neg")) |>
    transmute(dataset, model, screen = "Pooled |Q3*|", n_E0, n_het_BH)
  ps_split <- read.csv(file.path(emp_dir, "PISA_v4_common_split_summary.csv")) |>
    transmute(dataset, model, screen = "Common-Split Hybrid |Q3*|", n_E0, n_het_BH)
  lvls <- c(
    "1F (Pooled |Q3*|)",
    "2F Wording (Pooled |Q3*|)",
    "Bifactor (Gen + Neg) (Pooled |Q3*|)",
    "1F (Common-Split Hybrid |Q3*|)",
    "2F Wording (Common-Split Hybrid |Q3*|)",
    "Bifactor (Gen + Neg) (Common-Split Hybrid |Q3*|)",
    "CU (1F + Q04\u2013Q08) (Common-Split Hybrid |Q3*|)"
  )
  ps <- bind_rows(ps_pool, ps_split) |>
    mutate(
      mod_clean = dplyr::recode(model,
                                "1F" = "1F",
                                "2F_Wording" = "2F Wording",
                                "Bifactor_Neg" = "Bifactor (Gen + Neg)",
                                "CU_1F_theta48" = "CU (1F + Q04\u2013Q08)"),
      mod_lbl = factor(paste0(mod_clean, " (", screen, ")"), levels = rev(lvls)),
      het_not_det = pmax(0L, n_E0 - n_het_BH)
    ) |>
    pivot_longer(cols = c("het_not_det", "n_het_BH"), names_to = "status", values_to = "count") |>
    mutate(status = ifelse(status == "n_het_BH", "Heterogeneous", "Heterogeneity not detected"),
           dataset = factor(dataset, levels = c("VNM", "MC4_bal"),
                            labels = c("PISA 2022 RELATST Vietnam (N = 5,901)", "PISA 2022 RELATST 4-Country (N = 16,000)")))

  ggplot(ps, aes(mod_lbl, count, fill = status)) +
    geom_col(width = 0.58) +
    coord_flip() +
    facet_wrap(~dataset, nrow = 1) +
    scale_fill_manual(values = c("Heterogeneity not detected" = oi_green, "Heterogeneous" = oi_orange)) +
    scale_y_continuous(limits = c(0, 16), breaks = c(0, 5, 10, 15)) +
    labs(title = "PISA 2022 (RELATST) Qualified & Heterogeneous Edges Across Wording Specifications",
         x = NULL, y = "Number of qualified edges (E\u2080)") +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col),
          plot.title.position = "plot")
}

# ==============================================================================
# SUPPLEMENT S5: TIMSS Split-Sample & School-Disjoint Downstream CFA + UVA
# ==============================================================================
make_figS5 <- function() {
  ds <- read.csv(file.path(emp_dir, "TIMSS_downstream_split_cv_v4.csv")) |>
    mutate(split = factor(split,
                          levels = c("Student_Discovery_1pair", "Student_HeldOut_1pair",
                                     "SchoolDisjoint_Discovery", "SchoolDisjoint_HeldOut",
                                     "Full_Sample_3pair_Exploratory"),
                          labels = c("Student Disc.\n1-Pair (E\u2013I)",
                                     "Student Held-Out\n1-Pair (E\u2013I)",
                                     "School-Disjoint Disc.\n2-Pair (134 sch.)",
                                     "School-Disjoint Held-Out\n2-Pair (134 sch.)",
                                     "Full Sample\n3-Pair (Expl.)")))
  df_s5 <- bind_rows(
    transmute(ds, split, mod = "Base Bifactor", CFI = base_cfi),
    transmute(ds, split, mod = "Freed Selected Residuals", CFI = free_cfi)
  )
  pA <- ggplot(df_s5, aes(split, CFI, fill = mod)) +
    geom_col(position = position_dodge(width = 0.55), width = 0.48) +
    geom_text(aes(label = fmt_prob3(CFI)), position = position_dodge(width = 0.55), vjust = -0.4, size = 2.9, show.legend = FALSE) +
    coord_cartesian(ylim = c(0.96, 1.00)) +
    scale_fill_manual(values = c("Base Bifactor" = oi_blue, "Freed Selected Residuals" = oi_green)) +
    labs(title = "A   TIMSS Split-Sample & School-Disjoint Downstream Bifactor Validation (Held-Out r_Gen = .9999)",
         x = NULL, y = "Robust CFI")

  uva <- read.csv(file.path(arch_dir, "TIMSS_uva_pairwise_wto.csv")) |> head(10) |>
    mutate(pair = factor(gsub("--", "\u2013", gsub("BSBM19", "", pair)), levels = rev(gsub("--", "\u2013", gsub("BSBM19", "", pair))))) |>
    pivot_longer(cols = c("wTO_pearson", "wTO_polychoric", "wTO_cor_auto"), names_to = "corr", values_to = "wto") |>
    mutate(corr = recode(corr, wTO_pearson = "Pearson", wTO_polychoric = "Polychoric", wTO_cor_auto = "cor_auto"))
  pB <- ggplot(uva, aes(wto, pair, color = corr, shape = corr)) +
    geom_vline(xintercept = .25, linetype = "dashed", color = oi_orange) +
    geom_point(size = 2.4) +
    scale_color_manual(values = c("Pearson" = oi_blue, "Polychoric" = oi_orange, "cor_auto" = oi_green)) +
    labs(title = "B   TIMSS Observed-Item UVA Sensitivity across Correlation Estimators",
         x = "EBICglasso wTO", y = "Item pair") +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col))
  pA / pB + plot_layout(heights = c(0.85, 1.15))
}

# ==============================================================================
# SUPPLEMENT S6: IMPACT Supplement (X11SK-Removed & 218 vs 216 MG-CFA)
# ==============================================================================
make_figS6 <- function() {
  imp_arch <- read.csv(file.path(arch_dir, "IMPACT_retention_check.csv")) |>
    transmute(pair = paste(item_i, item_j, sep = "\u2013"), spec = "Full p = 37 (157/200 adm.)", pct = 100 * frequency_admissible)
  imp_no11 <- read.csv(file.path(emp_dir, "IMPACT_noX11SK_boot_edge_stability.csv")) |>
    filter(paste(item_i, item_j, sep = "\u2013") %in% imp_arch$pair)
  n_adm_36 <- sum(read.csv(file.path(emp_dir, "IMPACT_noX11SK_boot_replications.csv"))$converged &
                  read.csv(file.path(emp_dir, "IMPACT_noX11SK_boot_replications.csv"))$post_check)
  imp_no11_df <- transmute(imp_no11, pair = paste(item_i, item_j, sep = "\u2013"),
                           spec = sprintf("X11SK Removed p = 36 (%d/200 adm.)", n_adm_36),
                           pct = 100 * final_frequency_admissible)
  df <- bind_rows(imp_arch, imp_no11_df)
  df$pair <- factor(df$pair, levels = rev(imp_arch$pair))

  df <- df |>
    mutate(
      lx = ifelse(pct >= 70 & pct < 80, pct - 2.6, pct + 2.5),
      hj = ifelse(pct >= 70 & pct < 80, 1, 0)
    )

  pA <- ggplot(df, aes(pct, pair, color = spec, shape = spec)) +
    geom_vline(xintercept = 80, linetype = "dashed", color = muted) +
    geom_point(size = 2.6, position = position_dodge(width = 0.45)) +
    geom_text(aes(x = lx, hjust = hj, label = sprintf("%.1f%%", pct)),
              position = position_dodge(width = 0.45), size = 2.7, show.legend = FALSE) +
    scale_color_manual(values = c(oi_blue, oi_green)) +
    scale_x_continuous(limits = c(0, 114), labels = function(x) paste0(x, "%")) +
    labs(title = "A   IMPACT Supplement: Admissible Bootstrap Retention (Full p = 37 vs. X11SK Removed p = 36)",
         x = "Admissible bootstrap selection frequency (%)", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col))

  mg <- read.csv(file.path(emp_dir, "IMPACT_mgcfa_218_vs_216.csv"))
  n_any <- if (mg$any_group_gt_10 > 0) mg$any_group_gt_10 else (mg$some_but_not_all_gt_10 + mg$all_groups_gt_10)
  mg_df <- data.frame(
    cat = factor(c("Any group |r| > .10", "Some-not-all |r| > .10\n(MG-CFA GS)", "All groups |r| > .10", "Some-not-all |r| > .20"),
                 levels = c("Any group |r| > .10", "Some-not-all |r| > .10\n(MG-CFA GS)", "All groups |r| > .10", "Some-not-all |r| > .20")),
    cnt = c(n_any, mg$some_but_not_all_gt_10, mg$all_groups_gt_10, mg$some_but_not_all_gt_20)
  )
  pB <- ggplot(mg_df, aes(cat, cnt)) +
    geom_col(fill = oi_orange, width = 0.5) +
    geom_text(aes(label = cnt), vjust = -0.5, size = 3.1) +
    scale_y_continuous(limits = c(0, 250)) +
    labs(title = "B   IMPACT MG-CFA Exceedance Breakdown across 666 Item Pairs (218 any-group vs. 216 group-specific)",
         x = NULL, y = "Number of pairs")
  pA / pB + plot_layout(heights = c(1, 0.9))
}

# ==============================================================================
# SUPPLEMENT S7: 5-Arm Factorial Ablation & Residual-Projection Spillover
# ==============================================================================
make_figS7 <- function() {
  ab <- read.csv(file.path(sim_dir, "v43_ablation_summary.csv")) |>
    filter(design != "null") |>
    mutate(
      ds = factor(design,
                  levels = c("minority_800_200_rho40", "minority_800_200_rho50", "oppsign_500_500_pm35"),
                  labels = c("Minority 20% (800/200, rho = .40)",
                             "Minority 20% (800/200, rho = .50)",
                             "Opposite-Sign (500/500, +- .35)")),
      arm_lbl = factor(arm,
                       levels = c("all45_full", "all45_confirm_half", "pooled_split_Q3",
                                  "hybrid_split_Q3", "hybrid_insample_Q3"),
                       labels = c("All-45\nFull", "All-45\nConfirm", "Split\nPooled",
                                  "Split\nHybrid", "In-Samp.\nHybrid*"))
    )
  ab_long <- bind_rows(
    transmute(ab, ds, arm_lbl, metric = "Planted GS Detection", est = gs_power),
    transmute(ab, ds, arm_lbl, metric = "Prob. >= 1 Off-Target Flag", est = het_false_any)
  ) |>
    mutate(metric = factor(metric, levels = c("Planted GS Detection", "Prob. >= 1 Off-Target Flag")))

  pA <- ggplot(ab_long, aes(arm_lbl, est, fill = metric)) +
    geom_col(position = position_dodge(width = 0.66), width = 0.56) +
    geom_text(aes(label = fmt_prob(est)), position = position_dodge(width = 0.66),
              vjust = -0.35, size = 2.6, show.legend = FALSE) +
    facet_wrap(~ds, nrow = 1) +
    scale_fill_manual(values = c("Planted GS Detection" = oi_blue, "Prob. >= 1 Off-Target Flag" = oi_orange)) +
    scale_y_continuous(limits = c(0, 1.14), breaks = c(0, .25, .5, .75, 1), labels = fmt_prob) +
    labs(title = "A   Five-arm comparison across shared Study B datasets (R = 500/design; |Q3*| & Eq. 5)",
         subtitle = "*In-Sample Hybrid is exploratory only; Confirm = confirmation half (N/2).",
         x = NULL, y = "Mean proportion")

  pr <- read.csv(file.path(sim_dir, "v43_projection_propagation.csv")) |>
    filter(pair_type != "GS") |>
    mutate(
      ds = factor(design,
                  levels = c("minority_800_200_rho40", "minority_800_200_rho50", "oppsign_500_500_pm35"),
                  labels = c("Min. (.40)", "Min. (.50)", "Opp. (+-.35)")),
      ptype = factor(pair_type, levels = c("adjacent", "other"),
                     labels = c("Adj.\n(16)", "Other\n(28)"))
    )

  pB1 <- ggplot(pr, aes(ptype, abs(delta_proj))) +
    geom_point(position = position_jitter(width = 0.14, height = 0, seed = 543L), size = 1.9, alpha = 0.85, color = ink) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.45, color = oi_orange) +
    facet_wrap(~ds, nrow = 1) +
    scale_y_continuous(limits = c(0, 0.085), labels = fmt_prob3) +
    labs(title = "B   Population projection shift across 44 off-target pairs",
         x = NULL, y = "|R1 - R2|") +
    theme(legend.position = "none")

  ab_sp <- ab |>
    filter(!is.na(adj_share_of_false), total_false_flags > 0) |>
    mutate(
      arm_short = factor(arm,
                         levels = c("all45_full", "all45_confirm_half", "pooled_split_Q3",
                                    "hybrid_split_Q3", "hybrid_insample_Q3"),
                         labels = c("All-45\nFull", "All-45\nConfirm", "Split\nPooled",
                                    "Split\nHybrid", "In-Samp.\nHybrid*")),
      ds_short = factor(design,
                        levels = c("minority_800_200_rho40", "minority_800_200_rho50", "oppsign_500_500_pm35"),
                        labels = c("Min. (.40)", "Min. (.50)", "Opp. (+-.35)"))
    )
  pB2 <- ggplot(ab_sp, aes(arm_short, 100 * adj_share_of_false, fill = ds_short)) +
    geom_hline(yintercept = 100 * 16 / 44, linetype = "dashed", color = muted) +
    geom_col(position = position_dodge(width = 0.65), width = 0.55) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * adj_share_of_false)),
              position = position_dodge(width = 0.65), vjust = -0.35, size = 2.6, show.legend = FALSE) +
    scale_fill_manual(values = c(oi_skyblue, oi_blue, oi_orange)) +
    scale_y_continuous(limits = c(0, 92), labels = function(x) paste0(x, "%")) +
    labs(title = "C   Off-target flags touching X3/X4 (dashed = 36.4%)",
         x = NULL, y = "Adjacent share (%)")

  pA / (pB1 | pB2) + plot_layout(heights = c(1.05, 0.95))
}

# ==============================================================================
# SUPPLEMENT S8: Phase 1 Stage-1 Reference Calibration Audit
# ==============================================================================
make_figS8 <- function() {
  sc <- read.csv(file.path(sim_dir, "v45_stage1_cal_summary.csv"))

  df_a <- sc |>
    filter(block == "1B_refit_null", arm %in% c("pooled_Q3", "hybrid_Q3")) |>
    mutate(
      cond = factor(paste0("p=", p, ", ", loadings, " (250/250)"),
                    levels = c("p=6, equal (250/250)", "p=6, spread (250/250)",
                               "p=10, equal (250/250)", "p=10, spread (250/250)")),
      ref_lbl = factor(ref_method, levels = c("shuffled", "param_norefit", "param_refit"),
                       labels = c("Shuffled Columns", "Parametric (refit=FALSE)", "Parametric (refit=TRUE)")),
      arm_lbl = ifelse(arm == "pooled_Q3", "Pooled |Q3*|", "Hybrid |Q3*|")
    )

  pA <- ggplot(df_a, aes(any_bh_mean, ref_lbl, color = arm_lbl, shape = arm_lbl)) +
    geom_vline(xintercept = .05, linetype = "dashed", color = oi_orange, linewidth = 0.45) +
    geom_errorbar(aes(xmin = any_bh_ci_low, xmax = any_bh_ci_high), orientation = "y",
                  width = 0.25, linewidth = 0.45, position = position_dodge(width = 0.45)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.45)) +
    facet_wrap(~cond, nrow = 1) +
    scale_color_manual(values = c("Pooled |Q3*|" = oi_blue, "Hybrid |Q3*|" = oi_purple)) +
    scale_shape_manual(values = c("Pooled |Q3*|" = 16, "Hybrid |Q3*|" = 17)) +
    scale_x_continuous(limits = c(0, 0.16), breaks = c(0, .05, .10, .15), labels = fmt_prob) +
    labs(title = "A   Stage-1 calibration across shuffled vs. parametric (refit FALSE / TRUE) on common seeds (R = 200)",
         x = "Probability of >= 1 Stage-1 BH rejection (95% Wilson CI)", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col),
          panel.grid.major.y = element_line(linewidth = 0.25, color = grid_col))

  # Panel B1: Controlled four-condition CU comparison (v46_cu_controlled_summary.csv) & Bifactor p=8 stress null
  cu <- read.csv(file.path(sim_dir, "v46_cu_controlled_summary.csv")) |>
    filter(arm %in% c("pooled_Q3", "hybrid_Q3")) |>
    mutate(
      sc_lbl = dplyr::case_when(
        condition == "li_baseline_omitted" ~ "CU omitted (allow_cu=F)\nRecon. diag. draw (p=10)",
        condition == "param_diag_mismatch" ~ "CU included (recon. diag.)\nDiag. Theta draw (p=10)",
        condition == "param_cu"            ~ "CU included (0.4.2 full)\nFull PD Theta draw (p=10)",
        condition == "shuffled_cu"         ~ "CU included (shuffled)\nWithin-grp perm. (p=10)",
        TRUE                               ~ as.character(condition)
      ),
      ord = dplyr::case_when(
        condition == "li_baseline_omitted" ~ 1L,
        condition == "param_diag_mismatch" ~ 2L,
        condition == "param_cu"            ~ 3L,
        condition == "shuffled_cu"         ~ 4L,
        TRUE                               ~ 9L
      )
    )
  bf <- sc |>
    filter(cell_id == "1C_bifactor_p8_250_250",
           arm %in% c("pooled_Q3", "hybrid_Q3")) |>
    mutate(
      sc_lbl = ifelse(ref_method == "param_norefit",
                      "Bifactor 2-Ind. (p=8)\nParam. (refit=FALSE)",
                      "Bifactor 2-Ind. (p=8)\nShuffled"),
      ord = ifelse(ref_method == "param_norefit", 5L, 6L)
    )
  df_b1 <- bind_rows(
    select(cu, ord, sc_lbl, arm, any_bh_mean, any_bh_ci_low, any_bh_ci_high),
    select(bf, ord, sc_lbl, arm, any_bh_mean, any_bh_ci_low, any_bh_ci_high)
  ) |>
    arrange(ord) |>
    mutate(
      arm_lbl = ifelse(arm == "pooled_Q3", "Pooled |Q3*|", "Hybrid |Q3*|"),
      sc_lbl = factor(sc_lbl, levels = rev(unique(sc_lbl)))
    )

  pB1 <- ggplot(df_b1, aes(any_bh_mean, sc_lbl, color = arm_lbl, shape = arm_lbl)) +
    geom_vline(xintercept = .05, linetype = "dashed", color = oi_orange, linewidth = 0.45) +
    geom_errorbar(aes(xmin = any_bh_ci_low, xmax = any_bh_ci_high), orientation = "y",
                  width = 0.22, linewidth = 0.45, position = position_dodge(width = 0.45)) +
    geom_point(size = 2.4, position = position_dodge(width = 0.45)) +
    geom_text(aes(x = pmin(0.95, any_bh_ci_high + 0.025), label = fmt_prob3(any_bh_mean)),
              position = position_dodge(width = 0.45), hjust = 0, size = 2.6, show.legend = FALSE) +
    scale_color_manual(values = c("Pooled |Q3*|" = oi_blue, "Hybrid |Q3*|" = oi_purple)) +
    scale_shape_manual(values = c("Pooled |Q3*|" = 16, "Hybrid |Q3*|" = 17)) +
    scale_x_continuous(limits = c(0, 1.12), breaks = c(0, .05, .25, .50, .75, 1.00), labels = fmt_prob) +
    labs(title = "B   Four-condition CU recon. & Bifactor (R=500)",
         x = "Prob. >= 1 BH rejection", y = NULL) +
    theme(panel.grid.major.x = element_line(linewidth = 0.25, color = grid_col),
          plot.title = element_text(size = 10.2),
          legend.position = "none")

  # Panel B2: Pair-level |C0| tertile BH rate under spread loadings (Block 1A, p=6 & 10)
  pr <- read.csv(file.path(sim_dir, "v45_stage1_cal_pair_rates.csv")) |>
    filter(block == "1A_null", loadings == "spread", p %in% c(6, 10), n1 == 250,
           arm %in% c("pooled_Q3", "hybrid_Q3"))
  pr$tertile <- ave(pr$abs_mean_C0, paste(pr$cell_id, pr$ref_method, pr$arm),
                    FUN = function(x) cut(rank(x, ties.method = "first"), breaks = 3,
                                          labels = c("Low", "Mid", "High")))
  pr_sum <- pr |>
    group_by(p, ref_method, arm, tertile) |>
    summarise(bh_rate = mean(bh_rate), abs_c0 = mean(abs_mean_C0), .groups = "drop") |>
    mutate(
      p_fac = factor(p, levels = c(6, 10), labels = c("p = 6 (spread .40-.85)", "p = 10 (spread .40-.85)")),
      method_lbl = paste0(ifelse(arm == "pooled_Q3", "Pooled ", "Hybrid "),
                          ifelse(ref_method == "shuffled", "Shuf.", "Param."))
    )

  pB2 <- ggplot(pr_sum, aes(as.numeric(tertile), 100 * bh_rate, color = method_lbl, group = method_lbl)) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.1) +
    facet_wrap(~p_fac, nrow = 1) +
    scale_color_manual(values = c("Pooled Shuf." = oi_skyblue, "Pooled Param." = oi_blue,
                                  "Hybrid Shuf." = oi_orange, "Hybrid Param." = oi_purple)) +
    scale_x_continuous(breaks = c(1, 2, 3), labels = c("Low", "Mid", "High")) +
    scale_y_continuous(limits = c(0, 0.55), labels = function(x) sprintf("%.2f%%", x)) +
    labs(title = "C   Pair BH rate by |C0| tertile (R=500)",
         x = "|C0_ij| tertile", y = "Mean pair BH rate (%)") +
    theme(plot.title = element_text(size = 10.2), legend.position = "bottom") +
    guides(color = guide_legend(nrow = 2))

  pA / (pB1 | pB2) + plot_layout(heights = c(0.95, 1.05))
}

figs <- list(
  "Fig1_pipeline"                    = list(fn = make_fig1,  w = 11.8, h = 4.9),
  "Fig2_wto_vs_q3"                   = list(fn = make_fig2,  w = 11.8, h = 7.6),
  "Fig3_mgcfa_benchmark"             = list(fn = make_fig3,  w = 11.5, h = 5.4),
  "Fig4_calibration_split"           = list(fn = make_fig4,  w = 10.2, h = 7.6),
  "Fig5_empirical_bootstrap"         = list(fn = make_fig5,  w = 11.8, h = 7.2),
  "FigS1_fdr_sensitivity"            = list(fn = make_figS1, w = 9.4,  h = 6.6),
  "FigS2_historical_and_penalty"     = list(fn = make_figS2, w = 10.2, h = 6.2),
  "FigS3_split_power_and_robustness" = list(fn = make_figS3, w = 11.4, h = 7.6),
  "FigS4_pisa_wording_models"        = list(fn = make_figS4, w = 11.2, h = 5.4),
  "FigS5_timss_downstream_uva"       = list(fn = make_figS5, w = 10.6, h = 7.0),
  "FigS6_impact_supplement"          = list(fn = make_figS6, w = 9.6,  h = 6.6),
  "FigS7_ablation_spillover"         = list(fn = make_figS7, w = 11.4, h = 7.4),
  "FigS8_stage1_calibration"         = list(fn = make_figS8, w = 11.6, h = 7.4)
)

targets <- if (!is.null(only_set)) intersect(names(figs), only_set) else names(figs)
if (skip_impact) targets <- setdiff(targets, "FigS6_impact_supplement")
for (nm in targets) {
  save_fig(figs[[nm]]$fn(), nm, figs[[nm]]$w, figs[[nm]]$h)
}
cat("Finished make_figures_v4.8.R.\n")
