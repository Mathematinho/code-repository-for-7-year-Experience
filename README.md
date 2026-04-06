# Code Repository — MRI ccLS 7-year Real-World Clinical Experience

**Manuscript:** Management of Small Renal Masses Using the MRI Clear Cell Likelihood Score: A 7-year Real-World Clinical Experience

This repository contains the statistical analysis code used for the manuscript. All analyses are written in **R**.

---

## Repository structure

```
.
├── main_analysis.R          # Master script – runs the full pipeline
├── R/
│   ├── 00_utils.R           # Shared utility functions and ggplot2 theme
│   ├── 01_descriptive_statistics.R   # Cohort description (Table 1)
│   ├── 02_ccLS_performance.R         # ROC/AUC, sensitivity/specificity, inter-reader agreement
│   └── 03_visualizations.R           # All manuscript figures
├── data/
│   ├── data_dictionary.csv  # Variable definitions (no patient data)
│   └── ccLS_dataset.csv     # De-identified data (not included; see below)
└── output/
    ├── figures/             # PDF and PNG figures (generated)
    └── tables/              # DOCX and CSV tables (generated)
```

---

## Requirements

- **R** ≥ 4.2.0
- The following R packages (installed automatically on first run if missing):

| Package | Purpose |
|---------|---------|
| `tidyverse` | Data wrangling |
| `gtsummary` | Table 1 / summary tables |
| `pROC` | ROC / AUC analysis |
| `epiR` | Diagnostic performance metrics |
| `MASS` | Ordinal logistic regression |
| `survival`, `survminer` | Kaplan–Meier curves |
| `ggplot2`, `ggpubr`, `scales` | Figures |
| `flextable` | Export tables to Word |
| `irr` | Inter-reader agreement (kappa) |
| `gt` | Table formatting |
| `here` | Reproducible file paths |

---

## Usage

### 1. Prepare the data

Place the de-identified dataset as `data/ccLS_dataset.csv`. The file must contain the variables described in `data/data_dictionary.csv`.

> **Note:** Patient data are not included in this repository in accordance with institutional data privacy policies.

### 2. Run the full analysis

From the repository root:

```r
# Option A – interactive R session
source("main_analysis.R")

# Option B – command line
Rscript main_analysis.R
```

The master script will:
1. Install any missing packages
2. Run all analysis modules in order
3. Write tables to `output/tables/` and figures to `output/figures/`

### 3. Run individual modules

```r
library(here)
source(here("R", "01_descriptive_statistics.R"))   # Table 1
source(here("R", "02_ccLS_performance.R"))          # ROC / performance
source(here("R", "03_visualizations.R"))            # Figures
```

---

## Analysis overview

| Module | Description | Key outputs |
|--------|-------------|-------------|
| `01_descriptive_statistics.R` | Patient cohort demographics, ccLS distribution, management and follow-up | Table 1 (overall and stratified) |
| `02_ccLS_performance.R` | AUC, sensitivity, specificity, PPV, NPV for ccRCC detection; inter-reader agreement (weighted κ) | Performance tables, AUC summary |
| `03_visualizations.R` | Score distribution, ccRCC rate by score, ROC curves, stacked pathology chart, Kaplan–Meier curves | Figures 1–5, Supplementary Figure S1 |

---

## Reproducibility

All randomisation seeds and software versions are recorded within each script. To reproduce results exactly, use the same R and package versions reported in the manuscript. A `sessionInfo()` snapshot is printed at the end of `main_analysis.R`.

---

## Citation

If you use this code, please cite the manuscript:

> *[Authors]. Management of Small Renal Masses Using the MRI Clear Cell Likelihood Score: A 7-year Real-World Clinical Experience. [Journal], [Year]. DOI: [pending]*

---

## License

This code is released for academic reproducibility purposes. See [LICENSE](LICENSE) for details.
