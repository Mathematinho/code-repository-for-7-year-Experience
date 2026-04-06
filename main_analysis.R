# =============================================================================
# main_analysis.R
# Master script — runs the full analysis pipeline for the ccLS manuscript
#
# Manuscript: Management of Small Renal Masses Using the MRI Clear Cell
#             Likelihood Score: A 7-year Real-World Clinical Experience
#
# Usage:
#   Rscript main_analysis.R
#   or source("main_analysis.R") from an interactive R session
#
# Prerequisites:
#   1. Place de-identified data as data/ccLS_dataset.csv
#      (see data/data_dictionary.csv for the required variable structure)
#   2. Install required R packages (the script will prompt if any are missing)
# =============================================================================

# Working directory must be the repository root ------------------------------ #
if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
library(here)
here::i_am("main_analysis.R")

# Package installation --------------------------------------------------------
source(here::here("R", "00_utils.R"))

install_if_missing(required_packages)
load_packages(required_packages)

# Check that the data file exists ---------------------------------------------
data_path <- here::here("data", "ccLS_dataset.csv")
if (!file.exists(data_path)) {
  stop(
    "Data file not found: ", data_path, "\n",
    "Please place de-identified data in data/ccLS_dataset.csv.\n",
    "Refer to data/data_dictionary.csv for the required variable structure."
  )
}

# Create output directories ---------------------------------------------------
dir.create(here::here("output", "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(here::here("output", "tables"),  showWarnings = FALSE, recursive = TRUE)

# Run analysis scripts --------------------------------------------------------
cat("=== Step 1: Descriptive statistics ===\n")
source(here::here("R", "01_descriptive_statistics.R"))

cat("\n=== Step 2: ccLS diagnostic performance ===\n")
source(here::here("R", "02_ccLS_performance.R"))

cat("\n=== Step 3: Manuscript figures ===\n")
source(here::here("R", "03_visualizations.R"))

cat("\n========================================\n")
cat("Analysis complete.\n")
cat("  Tables : output/tables/\n")
cat("  Figures: output/figures/\n")
cat("========================================\n")
