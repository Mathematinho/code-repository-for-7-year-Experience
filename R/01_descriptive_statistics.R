# =============================================================================
# 01_descriptive_statistics.R
# Cohort description and Table 1 for the ccLS manuscript
#
# Manuscript: Management of Small Renal Masses Using the MRI Clear Cell
#             Likelihood Score: A 7-year Real-World Clinical Experience
# =============================================================================

source(here::here("R", "00_utils.R"))

library(tidyverse)
library(gtsummary)
library(gt)
library(flextable)

# Load data -------------------------------------------------------------------
# Replace the path below with the path to your de-identified dataset.
# The dataset must follow the variable structure defined in data/data_dictionary.csv.
df <- readr::read_csv(here::here("data", "ccLS_dataset.csv"),
                      show_col_types = FALSE)

# Data preparation ------------------------------------------------------------
df <- df |>
  dplyr::mutate(
    sex            = factor(sex, levels = c("M", "F")),
    laterality     = factor(laterality, levels = c("Left", "Right", "Bilateral")),
    ccLS_score     = as.integer(ccLS_score),
    ccLS_category  = assign_ccLS_category(ccLS_score),
    management     = factor(management,
                            levels = c("Active surveillance", "Biopsy",
                                       "Surgery", "Ablation")),
    pathology_result = factor(pathology_result,
                              levels = c("ccRCC", "pRCC", "chRCC",
                                         "AML", "Oncocytoma",
                                         "Other benign", "Other malignant")),
    mri_field_strength = factor(mri_field_strength, levels = c("1.5T", "3T"))
  )

# ── Table 1: Overall cohort characteristics ──────────────────────────────────
vars_table1 <- c(
  "age", "sex", "laterality",
  "mass_size_cm", "mri_field_strength", "mri_with_contrast",
  "ccLS_score", "ccLS_category",
  "management", "pathology_available",
  "follow_up_months"
)

tbl1 <- df |>
  dplyr::select(dplyr::all_of(vars_table1)) |>
  gtsummary::tbl_summary(
    label = list(
      age                ~ "Age, years",
      sex                ~ "Sex",
      laterality         ~ "Laterality",
      mass_size_cm       ~ "Mass size, cm",
      mri_field_strength ~ "MRI field strength",
      mri_with_contrast  ~ "Contrast-enhanced MRI",
      ccLS_score         ~ "ccLS score (median [IQR])",
      ccLS_category      ~ "ccLS category",
      management         ~ "Initial management",
      pathology_available~ "Histopathology available",
      follow_up_months   ~ "Follow-up, months"
    ),
    statistic = list(
      gtsummary::all_continuous() ~ "{median} ({p25}, {p75})",
      gtsummary::all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(
      gtsummary::all_continuous() ~ 1
    ),
    missing = "no"
  ) |>
  gtsummary::bold_labels() |>
  gtsummary::modify_caption("**Table 1.** Cohort characteristics")

print(tbl1)

# ── Table 1 stratified by ccLS category ──────────────────────────────────────
tbl1_strat <- df |>
  dplyr::select(dplyr::all_of(c(vars_table1, "ccLS_category"))) |>
  gtsummary::tbl_summary(
    by = "ccLS_category",
    label = list(
      age                ~ "Age, years",
      sex                ~ "Sex",
      laterality         ~ "Laterality",
      mass_size_cm       ~ "Mass size, cm",
      mri_field_strength ~ "MRI field strength",
      mri_with_contrast  ~ "Contrast-enhanced MRI",
      ccLS_score         ~ "ccLS score (median [IQR])",
      management         ~ "Initial management",
      pathology_available~ "Histopathology available",
      follow_up_months   ~ "Follow-up, months"
    ),
    statistic = list(
      gtsummary::all_continuous()  ~ "{median} ({p25}, {p75})",
      gtsummary::all_categorical() ~ "{n} ({p}%)"
    ),
    missing = "no"
  ) |>
  gtsummary::add_p(
    test = list(
      gtsummary::all_continuous()  ~ "kruskal.test",
      gtsummary::all_categorical() ~ "chisq.test"
    )
  ) |>
  gtsummary::bold_labels() |>
  gtsummary::modify_spanning_header(
    gtsummary::all_stat_cols() ~ "**ccLS Category**"
  ) |>
  gtsummary::modify_caption(
    "**Table S1.** Cohort characteristics stratified by ccLS category"
  )

print(tbl1_strat)

# ── Pathology sub-cohort summary ──────────────────────────────────────────────
df_path <- df |> dplyr::filter(pathology_available == TRUE)

cat("\n--- Pathology sub-cohort (n =", nrow(df_path), ") ---\n")

tbl_path <- df_path |>
  dplyr::select(pathology_result, ccLS_category, is_ccRCC, is_malignant) |>
  gtsummary::tbl_summary(
    label = list(
      pathology_result ~ "Histopathological diagnosis",
      ccLS_category    ~ "ccLS category",
      is_ccRCC         ~ "Clear cell RCC",
      is_malignant     ~ "Malignant"
    ),
    statistic = list(
      gtsummary::all_categorical() ~ "{n} ({p}%)"
    ),
    missing = "no"
  ) |>
  gtsummary::bold_labels() |>
  gtsummary::modify_caption(
    "**Table 2.** Histopathological outcomes in the sub-cohort with tissue diagnosis"
  )

print(tbl_path)

# ── Export tables to output/tables/ ──────────────────────────────────────────
output_dir <- here::here("output", "tables")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Save as Word-compatible flextable
tbl1        |> gtsummary::as_flex_table() |>
  flextable::save_as_docx(path = file.path(output_dir, "table1_overall.docx"))

tbl1_strat  |> gtsummary::as_flex_table() |>
  flextable::save_as_docx(path = file.path(output_dir, "table1_stratified.docx"))

tbl_path    |> gtsummary::as_flex_table() |>
  flextable::save_as_docx(path = file.path(output_dir, "table2_pathology.docx"))

message("Tables saved to ", output_dir)
