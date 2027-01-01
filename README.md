# Sleep Duration, Sleep Restlessness, and Possible Sarcopenia in CHARLS (2011–2015)

Reproducible R analysis code for:

**Joint sleep duration and sleep restlessness phenotypes and possible sarcopenia among older adults in China: a repeated cross-sectional and longitudinal analysis of CHARLS, 2011–2015**

## Data Availability

Individual-level data from Waves 1–3 (2011, 2013, and 2015) of the China Health and Retirement Longitudinal Study (CHARLS) and the Gateway to Global Aging Harmonized CHARLS dataset are publicly available upon registration and application at <https://charls.pku.edu.cn/>. In accordance with CHARLS data-use agreements, raw data files are not redistributed in this repository.

## Repository Contents

### Core Analysis Pipeline
- `01_data_prep.R` — Constructs the analytic dataset for adults aged >=60 years (modified possible sarcopenia, six joint sleep duration and restlessness phenotypes, covariates, and CES-D-9) and exports sample flow counts.
- `02_descriptive.R` — Generates baseline characteristics (Table 1), wave-specific prevalence, phenotype distributions, and missingness summaries.
- `03_main_models.R` — Fits wave-specific modified Poisson regression and pooled exchangeable GEE models (Models 1–3), trend tests, and exposure-by-wave heterogeneity Wald tests.
- `03b_gee_sensitivity.R` — Evaluates the balanced three-wave GEE sample and alternative GEE correlation structures (independence and AR[1]).
- `04_model_comparison_interaction.R` — Compares the six-category joint model against a main-effects model (AIC, likelihood-ratio tests, QIC) and estimates additive interaction (RERI and AP via 2,000 cluster bootstrap replicates).
- `05_rcs_effectmod.R` — Fits restricted cubic splines (4-knot, 3-knot, truncated, and restlessness-stratified) and exploratory subgroup analyses.
- `06_components.R` — Evaluates component outcomes (low handgrip strength and slow 5-time chair stand), continuous outcomes, and complete-component sensitivity.
- `07_longitudinal.R` — Fits four-state multinomial transition models across 2011–2015, predicted probabilities, status-family and exposure-family Benjamini–Hochberg adjustments, and baseline-stratified logistic sensitivity models.
- `08_sensitivity.R` — Runs prespecified sensitivity analyses (gait-inclusive definitions, CES-D-9 adjustment, exclusion of ADL, unfiltered measurements, alternative cutpoints, current smoking/drinking, exclusion of 2015 new entrants, and six-category models).
- `08b_mi_evalue.R` — Performs multiple imputation (`mice`, m = 20, maxit = 20, seed = 20261103).
- `08c_mi_fit.R` — Pools GEE estimates across multiply imputed datasets via Rubin's rules and computes E-values.

### Tables and Figures
- `plot_helpers.R` — Shared ggplot2 theme, color palette, typography, and multi-panel layout utilities.
- `build_tables.R` — Exports editable three-line DOCX main and supplementary tables.
- `build_figures.R` — Exports vector PDF and 600 dpi LZW TIFF main and supplementary figures.

## Software Requirements

- **R:** 4.5.1
- **Packages:** `dplyr`, `tidyr`, `forcats`, `haven`, `geepack`, `sandwich`, `lmtest`, `rms`, `Hmisc`, `nnet`, `mice`, `EValue`, `gtsummary`, `flextable`, `officer`, `ggplot2`, `patchwork`, `systemfonts`

## Execution Order

1. Place the CHARLS 2011–2015 person-wave dataset, Harmonized CHARLS (`H_CHARLS_D_Data.dta`), and raw CHARLS `Health_Status_and_Functioning` files in the paths specified at the top of `01_data_prep.R`.
2. Run `01_data_prep.R` through `08c_mi_fit.R` sequentially.
3. Run `build_tables.R` and `build_figures.R` to generate all manuscript tables and figures in `output/`.
