# =============================================================================
# 00_utils.R
# Utility functions for the ccLS manuscript analysis
#
# Manuscript: Management of Small Renal Masses Using the MRI Clear Cell
#             Likelihood Score: A 7-year Real-World Clinical Experience
# =============================================================================

# Required packages -----------------------------------------------------------
required_packages <- c(
  "tidyverse", "pROC", "ggplot2", "ggpubr",
  "survival", "survminer", "irr",
  "epiR", "MASS", "gt", "gtsummary", "flextable",
  "scales", "here"
)

install_if_missing <- function(pkgs) {
  missing <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
  if (length(missing) > 0) {
    message("Installing missing packages: ", paste(missing, collapse = ", "))
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

load_packages <- function(pkgs) {
  invisible(lapply(pkgs, library, character.only = TRUE))
}

# ccLS category helper --------------------------------------------------------
#' Assign ccLS category from numeric score
#'
#' @param score Integer vector of ccLS scores (1–5)
#' @return Factor vector with levels "Low (1-2)", "Intermediate (3)", "High (4-5)"
assign_ccLS_category <- function(score) {
  dplyr::case_when(
    score %in% 1:2 ~ "Low (1-2)",
    score == 3      ~ "Intermediate (3)",
    score %in% 4:5  ~ "High (4-5)",
    TRUE            ~ NA_character_
  ) |>
    factor(levels = c("Low (1-2)", "Intermediate (3)", "High (4-5)"))
}

# Diagnostic performance metrics ----------------------------------------------
#' Calculate sensitivity, specificity, PPV, NPV with 95% CI
#'
#' @param predicted Logical/binary predicted values (TRUE = positive test)
#' @param actual    Logical/binary true outcome (TRUE = disease present)
#' @return Data frame of performance metrics with 95% CIs
calc_performance <- function(predicted, actual) {
  stopifnot(length(predicted) == length(actual))
  tp <- sum(predicted  & actual)
  tn <- sum(!predicted & !actual)
  fp <- sum(predicted  & !actual)
  fn <- sum(!predicted & actual)
  n  <- tp + tn + fp + fn

  sens    <- tp / (tp + fn)
  spec    <- tn / (tn + fp)
  ppv     <- tp / (tp + fp)
  npv     <- tn / (tn + fn)
  acc     <- (tp + tn) / n

  # Wilson score intervals
  wilson_ci <- function(p, n, z = 1.96) {
    denom <- 1 + z^2 / n
    centre <- (p + z^2 / (2 * n)) / denom
    half   <- (z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / denom
    c(max(0, centre - half), min(1, centre + half))
  }

  metrics <- c("Sensitivity", "Specificity", "PPV", "NPV", "Accuracy")
  values  <- c(sens, spec, ppv, npv, acc)
  ns      <- c(tp + fn, tn + fp, tp + fp, tn + fn, n)

  data.frame(
    Metric   = metrics,
    Estimate = round(values, 3),
    CI_lower = mapply(function(p, n) round(wilson_ci(p, n)[1], 3), values, ns),
    CI_upper = mapply(function(p, n) round(wilson_ci(p, n)[2], 3), values, ns),
    stringsAsFactors = FALSE
  )
}

# Formatting helpers ----------------------------------------------------------
#' Format p-value for display
fmt_p <- function(p, digits = 3) {
  ifelse(p < 0.001, "< 0.001", formatC(p, digits = digits, format = "f"))
}

#' Format estimate with 95% CI
fmt_ci <- function(est, lo, hi, digits = 2) {
  sprintf("%.*f (%.*f\u2013%.*f)", digits, est, digits, lo, digits, hi)
}

# ggplot2 theme for manuscript figures ----------------------------------------
theme_manuscript <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.text        = ggplot2::element_text(colour = "black"),
      axis.title       = ggplot2::element_text(colour = "black"),
      legend.position  = "bottom",
      legend.title     = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      plot.title       = ggplot2::element_text(face = "bold", hjust = 0.5)
    )
}

# Colour palette (colour-blind safe) ------------------------------------------
ccls_colours <- c(
  "Low (1-2)"        = "#4dac26",
  "Intermediate (3)" = "#f1b300",
  "High (4-5)"       = "#d01c8b"
)
