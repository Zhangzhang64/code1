# Reproducible Analysis Code

**Study:** Joint sleep duration and sleep restlessness phenotypes and possible sarcopenia among older adults in China: a repeated cross-sectional and longitudinal analysis of CHARLS, 2011–2015  
**Data source:** China Health and Retirement Longitudinal Study (CHARLS), Waves 1–3 (2011, 2013, 2015), available upon registration at <https://charls.pku.edu.cn/>.

## Structure

- `01_data_extraction/` — Raw CHARLS 2011–2015 extraction and harmonization (`01_pipeline.R` + `R/aging_*.R`).
- `02_analysis/` — Core statistical analysis scripts (`01_data_prep.R` through `08c_mi_fit.R`).
- `03_tables_and_figures/` — Publication table and figure scripts (`build_jnha_tables.R`, `build_jnha_figures.R`, `build_sleep_breathing_tables.R`) and shared helper modules (`lib/mc_figure.R`, `lib/mc_trace.R`).

## Environment

- **R:** 4.5.1
- **Packages:** `dplyr`, `tidyr`, `forcats`, `haven`, `geepack`, `sandwich`, `lmtest`, `rms`, `Hmisc`, `nnet`, `mice`, `EValue`, `gtsummary`, `flextable`, `officer`, `ggplot2`, `patchwork`

## Execution Order

1. `01_data_extraction/01_pipeline.R`
2. `02_analysis/01_data_prep.R` → `02_descriptive.R` → `03_main_models.R` → `03b_gee_sensitivity.R` → `04_model_comparison_interaction.R` → `05_rcs_effectmod.R` → `06_components.R` → `07_longitudinal.R` → `08_sensitivity.R` → `08b_mi_evalue.R` → `08c_mi_fit.R`
3. `03_tables_and_figures/build_jnha_tables.R` + `build_jnha_figures.R` (JNHA) or `build_sleep_breathing_tables.R` (*Sleep and Breathing*)
