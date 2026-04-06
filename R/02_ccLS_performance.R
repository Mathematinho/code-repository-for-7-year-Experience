# =============================================================================
# 02_ccLS_performance.R
# Diagnostic performance analysis for the ccLS manuscript
#
# Manuscript: Management of Small Renal Masses Using the MRI Clear Cell
#             Likelihood Score: A 7-year Real-World Clinical Experience
#
# Analyses:
#   1. ROC / AUC for ccLS score predicting ccRCC
#   2. Sensitivity, specificity, PPV, NPV by ccLS category threshold
#   3. Distribution of pathology outcomes by ccLS score/category
#   4. Ordered logistic regression (ccLS score ~ tumour characteristics)
#   5. Inter-reader agreement (weighted kappa)
# =============================================================================

source(here::here("R", "00_utils.R"))

library(tidyverse)
library(pROC)
library(epiR)
library(gtsummary)
library(flextable)

# Load and filter to pathology sub-cohort -------------------------------------
df <- readr::read_csv(here::here("data", "ccLS_dataset.csv"),
                      show_col_types = FALSE) |>
  dplyr::mutate(
    ccLS_score    = as.integer(ccLS_score),
    ccLS_category = assign_ccLS_category(ccLS_score),
    is_ccRCC      = as.logical(is_ccRCC),
    is_malignant  = as.logical(is_malignant)
  )

df_path <- df |> dplyr::filter(pathology_available == TRUE)

cat("Pathology sub-cohort: n =", nrow(df_path), "\n")
cat("ccRCC cases:          n =", sum(df_path$is_ccRCC, na.rm = TRUE), "\n")

# ── 1. ROC analysis (ccLS score → ccRCC) ─────────────────────────────────────
roc_ccRCC <- pROC::roc(
  response  = df_path$is_ccRCC,
  predictor = df_path$ccLS_score,
  direction = "<",
  ci        = TRUE,
  quiet     = TRUE
)

cat(sprintf("\nAUC for ccRCC: %.3f (95%% CI: %.3f\u2013%.3f)\n",
            pROC::auc(roc_ccRCC),
            pROC::ci(roc_ccRCC)[1],
            pROC::ci(roc_ccRCC)[3]))

# Optimal threshold by Youden's index
best_thresh_ccRCC <- pROC::coords(
  roc_ccRCC, "best",
  ret = c("threshold", "sensitivity", "specificity"),
  best.method = "youden"
)
cat("Optimal threshold (Youden):\n")
print(best_thresh_ccRCC)

# ROC for malignancy
roc_malignant <- pROC::roc(
  response  = df_path$is_malignant,
  predictor = df_path$ccLS_score,
  direction = "<",
  ci        = TRUE,
  quiet     = TRUE
)

cat(sprintf("\nAUC for malignancy: %.3f (95%% CI: %.3f\u2013%.3f)\n",
            pROC::auc(roc_malignant),
            pROC::ci(roc_malignant)[1],
            pROC::ci(roc_malignant)[3]))

# Compare AUCs (DeLong method)
roc_test <- pROC::roc.test(roc_ccRCC, roc_malignant, method = "delong")
cat(sprintf("\nDeLong AUC comparison: p = %s\n", fmt_p(roc_test$p.value)))

# ── 2. 2x2 Performance metrics by ccLS threshold ─────────────────────────────
# High ccLS (4–5) vs. Not high (1–3) → predicting ccRCC
df_path <- df_path |>
  dplyr::mutate(
    ccLS_high    = ccLS_score >= 4,
    ccLS_not_low = ccLS_score >= 3
  )

perf_high_ccRCC <- calc_performance(df_path$ccLS_high,    df_path$is_ccRCC)
perf_notlow_ccRCC <- calc_performance(df_path$ccLS_not_low, df_path$is_ccRCC)

cat("\n--- Performance: ccLS 4–5 (high) for ccRCC ---\n")
print(perf_high_ccRCC)

cat("\n--- Performance: ccLS 3–5 (not low) for ccRCC ---\n")
print(perf_notlow_ccRCC)

# Full table of metrics across all thresholds
thresholds <- 1:5
perf_by_thresh <- purrr::map_dfr(thresholds, function(t) {
  pred <- df_path$ccLS_score >= t
  perf <- calc_performance(pred, df_path$is_ccRCC)
  perf$Threshold <- paste0("\u2265 ", t)
  perf
})

cat("\n--- Performance across all ccLS thresholds (outcome = ccRCC) ---\n")
print(perf_by_thresh)

# ── 3. ccRCC rate by ccLS score ───────────────────────────────────────────────
ccRCC_by_score <- df_path |>
  dplyr::group_by(ccLS_score) |>
  dplyr::summarise(
    n       = dplyr::n(),
    n_ccRCC = sum(is_ccRCC, na.rm = TRUE),
    pct_ccRCC = round(100 * mean(is_ccRCC, na.rm = TRUE), 1),
    .groups = "drop"
  )

cat("\n--- ccRCC rate by ccLS score ---\n")
print(ccRCC_by_score)

ccRCC_by_cat <- df_path |>
  dplyr::group_by(ccLS_category) |>
  dplyr::summarise(
    n         = dplyr::n(),
    n_ccRCC   = sum(is_ccRCC, na.rm = TRUE),
    pct_ccRCC = round(100 * mean(is_ccRCC, na.rm = TRUE), 1),
    .groups   = "drop"
  )

cat("\n--- ccRCC rate by ccLS category ---\n")
print(ccRCC_by_cat)

# ── 4. Ordinal logistic regression ───────────────────────────────────────────
# Model: ccLS score predicted by tumour size (continuous),
#        enhancement pattern, and T2 signal
# Adjust variables to those available in your dataset.
df_model <- df |>
  dplyr::select(ccLS_score, mass_size_cm, t2_signal,
                enhancement_pattern, signal_dropout_opp, pseudocapsule) |>
  tidyr::drop_na()

df_model$ccLS_ordered <- factor(df_model$ccLS_score, ordered = TRUE)

fit_polr <- MASS::polr(
  ccLS_ordered ~ mass_size_cm + t2_signal + enhancement_pattern +
    signal_dropout_opp + pseudocapsule,
  data   = df_model,
  Hess   = TRUE,
  method = "logistic"
)

cat("\n--- Ordinal logistic regression (ccLS score ~ MRI features) ---\n")
print(summary(fit_polr))

# Odds ratios with 95% CI
or_table <- cbind(
  OR    = exp(coef(fit_polr)),
  exp(confint(fit_polr))
)
cat("\nOdds ratios:\n")
print(round(or_table, 3))

# ── 5. Inter-reader agreement (if radiologist_id available) ──────────────────
if ("radiologist_id" %in% names(df) && length(unique(df$radiologist_id)) > 1) {
  reader_wide <- df |>
    dplyr::select(patient_id, radiologist_id, ccLS_score) |>
    tidyr::pivot_wider(
      names_from  = radiologist_id,
      values_from = ccLS_score
    )

  reader_matrix <- reader_wide |>
    dplyr::select(-patient_id) |>
    as.matrix()

  n_readers <- ncol(reader_matrix)

  if (n_readers == 2) {
    # Two-reader study: use weighted kappa (quadratic weights)
    wkappa_result <- irr::wkappa(reader_matrix)
    cat(sprintf(
      "\nInter-reader agreement (weighted kappa, n = 2 readers): %.3f (95%% CI: %.3f\u2013%.3f)\n",
      wkappa_result$value,
      wkappa_result$conf.int[1],
      wkappa_result$conf.int[2]
    ))
  } else {
    # Three or more readers: use Fleiss' kappa
    kappa_result <- irr::kappam.fleiss(reader_matrix, detail = TRUE)
    cat("\n--- Inter-reader agreement (Fleiss' kappa, n =", n_readers, "readers) ---\n")
    print(kappa_result)
  }
}

# ── Export ────────────────────────────────────────────────────────────────────
output_dir <- here::here("output", "tables")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# AUC summary table
auc_summary <- tibble::tibble(
  Outcome   = c("Clear cell RCC", "Any malignancy"),
  AUC       = c(round(pROC::auc(roc_ccRCC), 3),
                round(pROC::auc(roc_malignant), 3)),
  CI_lower  = c(round(pROC::ci(roc_ccRCC)[1], 3),
                round(pROC::ci(roc_malignant)[1], 3)),
  CI_upper  = c(round(pROC::ci(roc_ccRCC)[3], 3),
                round(pROC::ci(roc_malignant)[3], 3))
) |>
  dplyr::mutate(`AUC (95% CI)` = fmt_ci(AUC, CI_lower, CI_upper))

readr::write_csv(auc_summary,
                 file.path(output_dir, "auc_summary.csv"))

readr::write_csv(perf_by_thresh,
                 file.path(output_dir, "performance_by_threshold.csv"))

readr::write_csv(ccRCC_by_score,
                 file.path(output_dir, "ccRCC_rate_by_score.csv"))

readr::write_csv(ccRCC_by_cat,
                 file.path(output_dir, "ccRCC_rate_by_category.csv"))

message("Performance tables saved to ", output_dir)
