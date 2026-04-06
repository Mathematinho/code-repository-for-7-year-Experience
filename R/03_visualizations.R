# =============================================================================
# 03_visualizations.R
# Manuscript figures for the ccLS study
#
# Manuscript: Management of Small Renal Masses Using the MRI Clear Cell
#             Likelihood Score: A 7-year Real-World Clinical Experience
#
# Figures:
#   Fig 1  – ccLS score distribution (all lesions)
#   Fig 2  – ccRCC rate by ccLS score (bar chart)
#   Fig 3  – ROC curves (ccRCC and malignancy)
#   Fig 4  – Stacked pathology by ccLS category
#   Fig 5  – Performance metrics across ccLS thresholds
#   Fig S1 – Kaplan–Meier curves (surveillance cohort, progression-free)
# =============================================================================

source(here::here("R", "00_utils.R"))

library(tidyverse)
library(pROC)
library(ggplot2)
library(ggpubr)
library(survival)
library(survminer)
library(scales)

# Load data -------------------------------------------------------------------
df <- readr::read_csv(here::here("data", "ccLS_dataset.csv"),
                      show_col_types = FALSE) |>
  dplyr::mutate(
    ccLS_score    = as.integer(ccLS_score),
    ccLS_category = assign_ccLS_category(ccLS_score),
    is_ccRCC      = as.logical(is_ccRCC),
    is_malignant  = as.logical(is_malignant),
    sex           = factor(sex, levels = c("M", "F"))
  )

df_path <- df |> dplyr::filter(pathology_available == TRUE)

output_fig <- here::here("output", "figures")
dir.create(output_fig, showWarnings = FALSE, recursive = TRUE)

save_fig <- function(p, filename, width = 8, height = 6, dpi = 300) {
  ggplot2::ggsave(
    filename = file.path(output_fig, filename),
    plot     = p,
    width    = width,
    height   = height,
    dpi      = dpi
  )
  message("Saved: ", filename)
}

# ── Figure 1: ccLS score distribution ────────────────────────────────────────
fig1 <- df |>
  dplyr::count(ccLS_score, ccLS_category) |>
  ggplot2::ggplot(ggplot2::aes(x = factor(ccLS_score), y = n,
                               fill = ccLS_category)) +
  ggplot2::geom_col(colour = "white", width = 0.7) +
  ggplot2::geom_text(ggplot2::aes(label = n), vjust = -0.4, size = 3.5) +
  ggplot2::scale_fill_manual(values = ccls_colours,
                             name = "ccLS category") +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
  ggplot2::labs(
    x     = "ccLS score",
    y     = "Number of lesions",
    title = "Distribution of ccLS Scores"
  ) +
  theme_manuscript()

save_fig(fig1, "fig1_ccLS_distribution.pdf")
save_fig(fig1, "fig1_ccLS_distribution.png")

# ── Figure 2: ccRCC rate by ccLS score ───────────────────────────────────────
ccRCC_rate <- df_path |>
  dplyr::group_by(ccLS_score, ccLS_category) |>
  dplyr::summarise(
    n         = dplyr::n(),
    n_ccRCC   = sum(is_ccRCC, na.rm = TRUE),
    rate      = mean(is_ccRCC, na.rm = TRUE),
    se        = sqrt(rate * (1 - rate) / n),
    lo        = pmax(0, rate - 1.96 * se),
    hi        = pmin(1, rate + 1.96 * se),
    .groups   = "drop"
  )

fig2 <- ggplot2::ggplot(
  ccRCC_rate,
  ggplot2::aes(x = factor(ccLS_score), y = rate, fill = ccLS_category)
) +
  ggplot2::geom_col(colour = "white", width = 0.7) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = lo, ymax = hi),
    width = 0.2, linewidth = 0.6
  ) +
  ggplot2::scale_fill_manual(values = ccls_colours, name = "ccLS category") +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = ggplot2::expansion(mult = c(0, 0.05))
  ) +
  ggplot2::labs(
    x     = "ccLS score",
    y     = "Proportion with clear cell RCC",
    title = "Clear Cell RCC Rate by ccLS Score"
  ) +
  theme_manuscript()

save_fig(fig2, "fig2_ccRCC_rate_by_score.pdf")
save_fig(fig2, "fig2_ccRCC_rate_by_score.png")

# ── Figure 3: ROC curves ─────────────────────────────────────────────────────
roc_ccRCC <- pROC::roc(df_path$is_ccRCC, df_path$ccLS_score,
                       direction = "<", quiet = TRUE)
roc_malig  <- pROC::roc(df_path$is_malignant, df_path$ccLS_score,
                        direction = "<", quiet = TRUE)

roc_df <- dplyr::bind_rows(
  tibble::tibble(
    FPR      = 1 - roc_ccRCC$specificities,
    TPR      = roc_ccRCC$sensitivities,
    Outcome  = sprintf("Clear cell RCC (AUC = %.2f)", pROC::auc(roc_ccRCC))
  ),
  tibble::tibble(
    FPR      = 1 - roc_malig$specificities,
    TPR      = roc_malig$sensitivities,
    Outcome  = sprintf("Any malignancy (AUC = %.2f)", pROC::auc(roc_malig))
  )
)

fig3 <- ggplot2::ggplot(
  roc_df,
  ggplot2::aes(x = FPR, y = TPR, colour = Outcome)
) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                       colour = "grey60") +
  ggplot2::scale_colour_manual(
    values = c("#1f78b4", "#e31a1c"), name = NULL
  ) +
  ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(
    x     = "1 \u2212 Specificity (False Positive Rate)",
    y     = "Sensitivity (True Positive Rate)",
    title = "ROC Curves for ccLS Score"
  ) +
  theme_manuscript()

save_fig(fig3, "fig3_ROC_curves.pdf")
save_fig(fig3, "fig3_ROC_curves.png")

# ── Figure 4: Stacked pathology proportions by ccLS category ─────────────────
path_by_cat <- df_path |>
  dplyr::filter(!is.na(pathology_result)) |>
  dplyr::count(ccLS_category, pathology_result) |>
  dplyr::group_by(ccLS_category) |>
  dplyr::mutate(pct = n / sum(n)) |>
  dplyr::ungroup()

path_colours <- c(
  "ccRCC"          = "#d01c8b",
  "pRCC"           = "#4dac26",
  "chRCC"          = "#b8e186",
  "AML"            = "#f1b300",
  "Oncocytoma"     = "#fdae61",
  "Other benign"   = "#abd9e9",
  "Other malignant"= "#74add1"
)

fig4 <- ggplot2::ggplot(
  path_by_cat,
  ggplot2::aes(x = ccLS_category, y = pct, fill = pathology_result)
) +
  ggplot2::geom_col(colour = "white", width = 0.7) +
  ggplot2::scale_fill_manual(values = path_colours,
                             name   = "Histopathological\ndiagnosis") +
  ggplot2::scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    expand = ggplot2::expansion(mult = c(0, 0.02))
  ) +
  ggplot2::labs(
    x     = "ccLS category",
    y     = "Proportion",
    title = "Histopathological Diagnoses by ccLS Category"
  ) +
  theme_manuscript()

save_fig(fig4, "fig4_pathology_by_category.pdf")
save_fig(fig4, "fig4_pathology_by_category.png")

# ── Figure 5: Performance metrics across thresholds ──────────────────────────
perf_long <- purrr::map_dfr(1:5, function(t) {
  pred  <- df_path$ccLS_score >= t
  perf  <- calc_performance(pred, df_path$is_ccRCC)
  perf$Threshold <- paste0("\u2265 ", t)
  perf
}) |>
  dplyr::filter(Metric %in% c("Sensitivity", "Specificity", "PPV", "NPV"))

fig5 <- ggplot2::ggplot(
  perf_long,
  ggplot2::aes(x = Threshold, y = Estimate,
               ymin = CI_lower, ymax = CI_upper,
               colour = Metric, group = Metric)
) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::geom_point(size = 3) +
  ggplot2::geom_errorbar(width = 0.15, linewidth = 0.5) +
  ggplot2::scale_colour_brewer(palette = "Set1", name = "Metric") +
  ggplot2::scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  ggplot2::labs(
    x     = "ccLS threshold",
    y     = "Value (95% CI)",
    title = "Diagnostic Performance Across ccLS Thresholds\n(outcome: clear cell RCC)"
  ) +
  theme_manuscript()

save_fig(fig5, "fig5_performance_thresholds.pdf")
save_fig(fig5, "fig5_performance_thresholds.png")

# ── Figure S1: Kaplan–Meier (active surveillance sub-cohort) ─────────────────
df_surv <- df |>
  dplyr::filter(management == "Active surveillance",
                !is.na(follow_up_months),
                !is.na(progression_event))

if (nrow(df_surv) >= 10) {
  surv_obj <- survival::Surv(time  = df_surv$follow_up_months,
                             event = df_surv$progression_event)

  km_fit <- survival::survfit(surv_obj ~ ccLS_category, data = df_surv)

  figS1 <- survminer::ggsurvplot(
    km_fit,
    data          = df_surv,
    pval          = TRUE,
    conf.int      = TRUE,
    risk.table    = TRUE,
    palette       = unname(ccls_colours),
    legend.title  = "ccLS category",
    legend.labs   = levels(df_surv$ccLS_category),
    xlab          = "Time (months)",
    ylab          = "Progression-free probability",
    title         = "Progression-free Survival by ccLS Category\n(Active Surveillance Cohort)",
    ggtheme       = theme_manuscript(),
    tables.theme  = theme_manuscript()
  )

  ggplot2::ggsave(
    file.path(output_fig, "figS1_KM_surveillance.pdf"),
    plot  = print(figS1),
    width = 9, height = 8, dpi = 300
  )
  ggplot2::ggsave(
    file.path(output_fig, "figS1_KM_surveillance.png"),
    plot  = print(figS1),
    width = 9, height = 8, dpi = 300
  )
  message("Saved: figS1_KM_surveillance.pdf / .png")
} else {
  message("Skipping KM plot: fewer than 10 patients in active surveillance cohort.")
}

message("\nAll figures saved to ", output_fig)
