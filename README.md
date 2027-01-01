# Reproducible Analysis Code

**Study:** Joint sleep duration and sleep restlessness phenotypes and possible sarcopenia among older adults in China: a repeated cross-sectional and longitudinal analysis of CHARLS, 2011–2015  
**Data source:** China Health and Retirement Longitudinal Study (CHARLS), Waves 1–3 (2011, 2013, 2015), publicly available upon registration at <https://charls.pku.edu.cn/>. Raw CHARLS datasets are not redistributed in this repository in accordance with CHARLS data-use terms.

## Scripts Overview

### 1. Data Extraction and Harmonization
- `01_pipeline.R` — Main CHARLS 2011–2015 extraction and harmonization pipeline
- `aging_discover.R`, `aging_extract.R`, `aging_md5.R`, `aging_spec.R`, `aging_utils.R` — Data extraction helper modules

### 2. Core Statistical Analysis
- `01_data_prep.R` — Analytic dataset construction (modified possible sarcopenia, six joint sleep phenotypes, covariates, and CES-D-9)
- `02_descriptive.R` — Baseline characteristics (Table 1) and wave-specific prevalence
- `03_main_models.R` — Wave-specific modified Poisson regression and pooled GEE models (Models 1–3, trend score, exposure-by-wave heterogeneity)
- `03b_gee_sensitivity.R` — Balanced three-wave GEE and correlation-structure sensitivities (exchangeable, independence, AR[1])
- `04_model_comparison_interaction.R` — Model comparison (AIC, likelihood-ratio test, QIC) and additive interaction (RERI, AP; 2,000 cluster bootstrap replicates)
- `05_rcs_effectmod.R` — Restricted cubic splines (4-knot, 3-knot, truncated, restlessness-stratified) and exploratory subgroup analyses
- `06_components.R` — Component outcomes (low grip strength, slow 5-time chair stand, continuous outcomes, and complete-component sensitivity)
- `07_longitudinal.R` — Four-state longitudinal transitions (multinomial logistic regression, predicted probabilities, Benjamini–Hochberg adjustments, and baseline-stratified logistic sensitivity)
- `08_sensitivity.R` — Prespecified sensitivity analyses (CES-D-9, without ADL, raw measurements, alternative cutpoints, current smoking/drinking, excluding 2015 entrants, gait-inclusive definitions, six-category model)
- `08b_mi_evalue.R` & `08c_mi_fit.R` — Multiple imputation (`mice`, m = 20, maxit = 20, seed 20261103), pooled GEE via Rubin's rules, and E-values

### 3. Tables, Figures, and Shared Utilities
- `build_tables.R` — Publication-ready three-line main and supplementary tables
- `build_figures.R` — High-resolution publication figures (vector PDF and 600 dpi LZW TIFF)
- `mc_figure.R`, `mc_trace.R` — Shared plotting and execution utilities

## Software Environment

- **R:** 4.5.1
- **R packages:** `dplyr`, `tidyr`, `forcats`, `haven`, `geepack`, `sandwich`, `lmtest`, `rms`, `Hmisc`, `nnet`, `mice`, `EValue`, `gtsummary`, `flextable`, `officer`, `ggplot2`, `patchwork`

## Execution Order

1. Obtain raw CHARLS Waves 1–3 (2011, 2013, 2015) and Harmonized CHARLS data from <https://charls.pku.edu.cn/> and run `01_pipeline.R`.
2. Run core analysis scripts sequentially:
   `01_data_prep.R` → `02_descriptive.R` → `03_main_models.R` → `03b_gee_sensitivity.R` → `04_model_comparison_interaction.R` → `05_rcs_effectmod.R` → `06_components.R` → `07_longitudinal.R` → `08_sensitivity.R` → `08b_mi_evalue.R` → `08c_mi_fit.R`.
3. Run `build_tables.R` and `build_figures.R` to generate publication tables and high-resolution figures.
