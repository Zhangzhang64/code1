suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(flextable); library(officer)
})
options(stringsAsFactors = FALSE)

dir_results <- "results/analysis"
dir_jnha    <- "submission_packages/2026-11-04/01_JNHA"
dir_sb      <- "submission_packages/2026-11-04/05_SleepAndBreathing"
dir_tables  <- file.path(dir_sb, "tables")
dir_supp    <- file.path(dir_sb, "supplementary")
dir_figs    <- file.path(dir_sb, "figures")
dir_sfigs   <- file.path(dir_supp, "figures")
for (d in c(dir_tables, dir_supp, dir_figs, dir_sfigs)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

file.copy(file.path(dir_jnha, "tables", "table1_baseline.docx"),
          file.path(dir_tables, "table1_baseline.docx"), overwrite = TRUE)
file.copy(file.path(dir_jnha, "references.md"),
          file.path(dir_sb, "references.md"), overwrite = TRUE)
file.copy(file.path(dir_jnha, "figure_specs.md"),
          file.path(dir_sb, "figure_specs.md"), overwrite = TRUE)
for (f in list.files(file.path(dir_jnha, "figures"), full.names = TRUE)) {
  file.copy(f, file.path(dir_figs, basename(f)), overwrite = TRUE)
}
for (f in list.files(file.path(dir_jnha, "supplementary", "figures"), full.names = TRUE)) {
  file.copy(f, file.path(dir_sfigs, basename(f)), overwrite = TRUE)
}
for (nf in c("noteS1_gait_4m.md", "noteS2_negative_control.md")) {
  file.copy(file.path(dir_jnha, "supplementary", nf),
            file.path(dir_supp, nf), overwrite = TRUE)
}

for (sf in c("tableS2_model_comparison.docx", "tableS3_missingness.docx", "tableS4_long_restless.docx",
             "tableS6_mi.docx", "tableS7_cesd9.docx", "tableS8_adl.docx", "tableS9_extreme.docx",
             "tableS10_alt_cutpoints.docx", "tableS11_bcomplete.docx", "tableS12_current.docx",
             "tableS13_exclude2015new.docx", "tableS14_evalue.docx", "tableS15_gee_three_wave.docx",
             "tableS16_gee_corstr.docx")) {
  file.copy(file.path(dir_jnha, "supplementary", sf),
            file.path(dir_supp, sf), overwrite = TRUE)
}

GE     <- "\u2265"
LE     <- "\u2264"
TIMES  <- "\u00d7"
NDASH  <- "\u2013"
MINUS  <- "\u2212"
EMDASH <- "\u2014"
CHI2   <- "\u03c7\u00b2"
DELTA  <- "\u0394"

fmt_ci       <- function(est, lo, hi, d = 3) ifelse(is.na(est), "", sprintf(paste0("%.", d, "f (%.", d, "f", NDASH, "%.", d, "f)"), est, lo, hi))
fmt_p        <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_num      <- function(x, d = 3) ifelse(is.na(x), "", sprintf(paste0("%.", d, "f"), x))
fmt_ci_comma <- function(est, lo, hi, d = 3) ifelse(is.na(est), "", sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), est, lo, hi))
fmt_int      <- function(x) ifelse(is.na(x), "", format(as.integer(round(x)), big.mark = ",", trim = TRUE))

clean_contrast <- function(x) {
  x <- gsub("Short\\+restless", "Short sleep + restless", x)
  x <- gsub("Long\\+restless", "Long sleep + restless", x)
  x <- gsub("^Short only$", "Short sleep only", x)
  x <- gsub("^Long$", "Long sleep", x)
  x
}

three_line <- function(df, caption, note = NULL, path, fontsize = 8) {
  ft <- flextable(df) %>%
    theme_booktabs() %>%
    fontsize(size = fontsize, part = "all") %>%
    font(fontname = "Arial", part = "all") %>%
    bold(part = "header") %>%
    align(align = "left", part = "all") %>%
    valign(valign = "top", part = "all") %>%
    autofit() %>%
    fit_to_width(max_width = 7.0)
  doc <- read_docx()
  doc <- body_add_fpar(doc, fpar(ftext(caption, fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
  doc <- body_add_flextable(doc, ft)
  if (!is.null(note)) {
    for (n in note) doc <- body_add_fpar(doc, fpar(ftext(n, fp_text(font.size = 8, font.family = "Arial"))))
  }
  print(doc, target = path)
}

t2 <- read.csv(file.path(dir_results, "table2_main.csv")) %>% filter(model == "Model 3")
lev <- c("Short only", "Restless only", "Short+restless", "Long")
lab <- c("Short sleep only (<6 h)",
         paste0("Restless only (CES-D dc015 ", GE, "3)"),
         "Short sleep + restless",
         "Long sleep (>8 h, with or without restlessness)")
t2w <- t2 %>%
  mutate(contrast = factor(contrast, levels = lev),
         cell = fmt_ci(aPR, ci_lo, ci_hi), pcell = fmt_p(p),
         pholm = ifelse(is.na(p_holm), EMDASH, fmt_p(p_holm))) %>%
  select(contrast, wave, cell, pcell, pholm)
wide <- t2w %>% pivot_wider(names_from = wave, values_from = c(cell, pcell, pholm), names_sep = "|")
out2 <- data.frame(
  Exposure = lab,
  `Wave 1 (2011)` = wide$`cell|1`[match(lev, as.character(wide$contrast))],
  `Wave 2 (2013)` = wide$`cell|2`[match(lev, as.character(wide$contrast))],
  `Wave 3 (2015)` = wide$`cell|3`[match(lev, as.character(wide$contrast))],
  `Pooled (GEE)` = wide$`cell|Pooled (GEE)`[match(lev, as.character(wide$contrast))],
  `P (pooled)` = wide$`pcell|Pooled (GEE)`[match(lev, as.character(wide$contrast))],
  `Holm P (pooled)` = wide$`pholm|Pooled (GEE)`[match(lev, as.character(wide$contrast))],
  check.names = FALSE
)
trend <- read.csv(file.path(dir_results, "table2d_trend.csv"))
het <- read.csv(file.path(dir_results, "table2c_wave_heterogeneity.csv"))
wave_meta <- t2 %>% filter(wave != "Pooled (GEE)") %>% distinct(wave, n, events) %>% arrange(wave)
pool_meta <- t2 %>% filter(wave == "Pooled (GEE)") %>% slice(1)
note2 <- c(
  "aPR, adjusted prevalence ratio; CES-D, Center for Epidemiologic Studies Depression Scale; CI, confidence interval; GEE, generalized estimating equations.",
  "Model 3 was adjusted for age, sex, education, marital status, hypertension, diabetes, heart disease, stroke, cancer, lung disease, arthritis, activities of daily living (ADL) limitations, ever smoking, and ever drinking.",
  sprintf("Wave-specific n = %s; events = %s. Pooled person-waves = %s; events = %s.",
          paste(format(wave_meta$n, big.mark = ","), collapse = " / "),
          paste(format(wave_meta$events, big.mark = ","), collapse = " / "),
          format(pool_meta$n, big.mark = ","), format(pool_meta$events, big.mark = ",")),
  sprintf("P for trend (0/1/2 abnormal-dimension score): Wave 1 %s, Wave 2 %s, Wave 3 %s, pooled %s.",
          fmt_p(trend$p_trend[1]), fmt_p(trend$p_trend[2]), fmt_p(trend$p_trend[3]), fmt_p(trend$p_trend[4])),
  sprintf("Joint Wald test for exposure %s wave: %s = %.2f, df = %d, P = %s.",
          TIMES, CHI2, het$chisq[1], het$df[1], fmt_p(het$p[1])),
  paste0("The primary contrast is short sleep + restless versus the reference phenotype (6", NDASH, "8 h without frequent restlessness). The confirmatory test for co-occurrence is the additive interaction (RERI/AP; Table 3C)."),
  "The other three contrasts are secondary and Holm-adjusted at the pooled level; wave-specific estimates are presented with 95% CIs.",
  "Estimates represent associations rather than causal effects."
)
three_line(out2, paste0("Table 2. Joint sleep phenotype and possible sarcopenia (modified definition) in CHARLS 2011", NDASH, "2015"),
           note2, file.path(dir_tables, "table2_main.docx"))

comp <- read.csv(file.path(dir_results, "table3_components.csv"))
comp$outcome_clean <- ifelse(grepl("grip", comp$outcome, ignore.case = TRUE),
                             "Low grip strength", "Slow 5-time chair stand")
compw <- comp %>%
  mutate(cell = fmt_ci(aPR, ci_lo, ci_hi), pcell = fmt_p(p), pbh = fmt_p(p_BH)) %>%
  select(outcome_clean, wave, cell, pcell, pbh) %>%
  pivot_wider(names_from = wave, values_from = c(cell, pcell, pbh), names_sep = "|")
out3a <- data.frame(
  Outcome = compw$outcome_clean,
  `Wave 1 (2011)` = compw$`cell|Wave 1`,
  `Wave 2 (2013)` = compw$`cell|Wave 2`,
  `Wave 3 (2015)` = compw$`cell|Wave 3`,
  `Pooled (GEE)` = compw$`cell|Pooled (GEE)`,
  `P (pooled)` = compw$`pcell|Pooled (GEE)`,
  `BH P (pooled)` = compw$`pbh|Pooled (GEE)`,
  check.names = FALSE
)
mc <- read.csv(file.path(dir_results, "table3_model_comparison.csv"))
mc <- mc[!grepl("QIC_joint", mc$note), ]
out3b <- data.frame(
  Sample = mc$sample, n = fmt_int(mc$n),
  `AIC (joint)` = fmt_num(mc$AIC_joint, 1), `AIC (main)` = fmt_num(mc$AIC_main, 1),
  `Delta AIC` = fmt_num(mc$delta_AIC, 2), `LR chi-square` = fmt_num(mc$LR_chisq, 2),
  df = mc$df, `P (LR)` = fmt_p(mc$p_LR), check.names = FALSE
)
names(out3b)[5] <- paste0(DELTA, "AIC")
names(out3b)[6] <- paste0("LR ", CHI2)

rt <- read.csv(file.path(dir_results, "table3_reri.csv"))
rt$sample_clean <- gsub("by uid", "by participant", rt$sample)
out3c <- data.frame(
  Sample = rt$sample_clean, n = fmt_int(rt$n), Events = fmt_int(rt$events),
  `RERI (95% CI)` = fmt_ci_comma(rt$RERI, rt$RERI_lo, rt$RERI_hi, 3),
  `AP (95% CI)` = fmt_ci_comma(rt$AP, rt$AP_lo, rt$AP_hi, 3),
  `Multiplicative RR (95% CI)` = fmt_ci_comma(rt$mult_RR, rt$mult_lo, rt$mult_hi, 3),
  `RR (short only)` = fmt_num(rt$RR_Short, 3),
  `RR (restless only)` = fmt_num(rt$RR_Restless, 3),
  `RR (both)` = fmt_num(rt$RR_Both, 3), check.names = FALSE
)
doc3 <- read_docx()
doc3 <- body_add_fpar(doc3, fpar(ftext("Table 3. Component outcomes, model comparison, and additive interaction",
                                       fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
doc3 <- body_add_fpar(doc3, fpar(ftext("A. Component outcomes (primary contrast: short sleep + restless vs. reference)",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc3 <- body_add_flextable(doc3, flextable(out3a) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7))
doc3 <- body_add_fpar(doc3, fpar(ftext(
  paste0("Low grip strength (<28 kg for men; <18 kg for women) aligns with the handgrip-anchored possible sarcopenia criterion in AWGS 2025. Adjusted prevalence ratios (aPRs) were adjusted for Model 3 covariates; pooled GEE models used an exchangeable correlation structure and robust standard errors. BH P (pooled) indicates Benjamini", NDASH, "Hochberg-adjusted P values across the two component outcomes at the pooled level."),
  fp_text(font.size = 8, font.family = "Arial"))))
doc3 <- body_add_fpar(doc3, fpar(ftext("B. Model comparison: six-category joint model vs. main-effects model",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc3 <- body_add_flextable(doc3, flextable(out3b) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7))
doc3 <- body_add_fpar(doc3, fpar(ftext(
  paste0("Poisson models were fitted for likelihood-ratio (LR) and Akaike information criterion (AIC) comparison; main effect estimates used modified Poisson regression with robust standard errors. ", DELTA, "AIC = AIC(joint) ", MINUS, " AIC(main); ", DELTA, "AIC ", LE, " 0 supports the joint model. For pooled GEE models, QIC (joint) = 25,979.91, QIC (main-effects) = 25,978.33, and ", DELTA, "QIC = 1.58. Model comparison is supporting evidence rather than the confirmatory criterion."),
  fp_text(font.size = 8, font.family = "Arial"))))
doc3 <- body_add_fpar(doc3, fpar(ftext("C. Additive interaction: RERI and AP (risk-ratio scale)",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc3 <- body_add_flextable(doc3, flextable(out3c) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7))
doc3 <- body_add_fpar(doc3, fpar(ftext(
  "AP, attributable proportion; CI, confidence interval; RERI, relative excess risk due to interaction; RR, risk ratio. Bootstrap 95% CIs used 2,000 replicates (clustered by participant for pooled estimates). A RERI 95% CI including 0 indicates no evidence of additive interaction. Wave-specific estimates are secondary. The wave-adjusted pooled sensitivity adds a wave indicator to the four-category model and does not alter the confirmatory criterion.",
  fp_text(font.size = 8, font.family = "Arial"))))
print(doc3, target = file.path(dir_tables, "table3_components.docx"))

flow <- read.csv(file.path(dir_results, "tableS1_sample_flow.csv"))
n3 <- flow$n[flow$step == "persons_3waves"]
cnt <- read.csv(file.path(dir_results, "table4_transition_counts.csv"))
cnt_clean <- data.frame(`Transition state` = cnt$status, n = fmt_int(cnt$n),
                        `Percentage (%)` = sprintf("%.1f", cnt$pct), check.names = FALSE)
rrr <- read.csv(file.path(dir_results, "table4_transitions.csv"))
pp  <- read.csv(file.path(dir_results, "table4_predicted_probs.csv"))
rrrw <- rrr %>%
  mutate(cell = paste0(fmt_ci(RRR, ci_lo, ci_hi, 3), "; P = ", fmt_p(p)), cell_bh = fmt_p(p_BH_status)) %>%
  select(outcome, contrast, cell, cell_bh) %>%
  pivot_wider(names_from = outcome, values_from = c(cell, cell_bh), names_sep = "|")
rrr_exp <- rrr %>%
  mutate(cell_bh_exp = fmt_p(p_BH_exposure)) %>%
  select(outcome, contrast, cell_bh_exp) %>%
  pivot_wider(names_from = outcome, values_from = cell_bh_exp)
lev4 <- c("Short only", "Restless only", "Short+restless", "Long")
lab4 <- c("Short sleep only", "Restless only", "Short sleep + restless", "Long sleep")
out4b <- data.frame(
  `Baseline exposure` = lab4,
  Incident = rrrw$`cell|Incident`[match(lev4, rrrw$contrast)],
  Reversal = rrrw$`cell|Reversal`[match(lev4, rrrw$contrast)],
  `Stable positive` = rrrw$`cell|Stable positive`[match(lev4, rrrw$contrast)],
  `BH P (status, incident)` = rrrw$`cell_bh|Incident`[match(lev4, rrrw$contrast)],
  `BH P (status, reversal)` = rrrw$`cell_bh|Reversal`[match(lev4, rrrw$contrast)],
  `BH P (status, stable positive)` = rrrw$`cell_bh|Stable positive`[match(lev4, rrrw$contrast)],
  check.names = FALSE
)
out4d <- data.frame(
  `Baseline exposure` = lab4,
  `BH P (exposure, incident)` = rrr_exp$Incident[match(lev4, rrr_exp$contrast)],
  `BH P (exposure, reversal)` = rrr_exp$Reversal[match(lev4, rrr_exp$contrast)],
  `BH P (exposure, stable positive)` = rrr_exp$`Stable positive`[match(lev4, rrr_exp$contrast)],
  check.names = FALSE
)
pp_ref <- pp %>% filter(type == "Reference profile") %>%
  mutate(cell = sprintf("%.1f%%", 100 * prob)) %>%
  select(joint_phenotype_main, status, cell) %>%
  pivot_wider(names_from = status, values_from = cell)
out4c <- data.frame(
  `Baseline exposure` = c("Reference", "Short sleep only", "Restless only", "Short sleep + restless", "Long sleep"),
  `Stable negative` = pp_ref$`Stable negative`, Incident = pp_ref$Incident,
  Reversal = pp_ref$Reversal, `Stable positive` = pp_ref$`Stable positive`, check.names = FALSE
)
doc4 <- read_docx()
doc4 <- body_add_fpar(doc4, fpar(ftext(paste0("Table 4. Baseline joint sleep phenotype and four-state transitions across 2011", NDASH, "2015"),
                                       fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
doc4 <- body_add_fpar(doc4, fpar(ftext("A. State distribution in the longitudinal analytic sample",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc4 <- body_add_flextable(doc4, flextable(cnt_clean) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit())
doc4 <- body_add_fpar(doc4, fpar(ftext(
  sprintf("Participants with three waves of measurable modified possible sarcopenia and joint sleep phenotype: %s; participants with complete baseline covariates entered into the multinomial model: %s.",
          format(n3, big.mark = ","), format(sum(cnt$n), big.mark = ",")),
  fp_text(font.size = 8, font.family = "Arial"))))
doc4 <- body_add_fpar(doc4, fpar(ftext("B. Relative risk ratios (RRRs) from multinomial logistic regression (reference outcome: stable negative)",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc4 <- body_add_flextable(doc4, flextable(out4b) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7))
doc4 <- body_add_fpar(doc4, fpar(ftext(
  paste0("Each cell shows RRR (95% CI); unadjusted P. Reference outcome = stable negative; reference exposure = 6", NDASH, "8 h without frequent restlessness. Adjusted for baseline age, sex, education, marital status, seven chronic conditions, ADL limitations, ever smoking, and ever drinking. Panel B reports the prespecified primary Benjamini", NDASH, "Hochberg (BH) family across the three status contrasts within each exposure; Panel D reports the sensitivity BH family across the four exposure contrasts within each outcome."),
  fp_text(font.size = 8, font.family = "Arial"))))
doc4 <- body_add_fpar(doc4, fpar(ftext("C. Predicted probabilities at the reference covariate profile",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc4 <- body_add_flextable(doc4, flextable(out4c) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7))
doc4 <- body_add_fpar(doc4, fpar(ftext(
  "Probabilities were predicted for each baseline joint sleep phenotype at the reference covariate profile: baseline median age, male, primary education or below, unmarried, no chronic conditions, no ADL limitation, never smoking, and never drinking.",
  fp_text(font.size = 8, font.family = "Arial"))))
doc4 <- body_add_fpar(doc4, fpar(ftext("D. Sensitivity BH family: within each outcome across four exposure contrasts",
                                       fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
doc4 <- body_add_flextable(doc4, flextable(out4d) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
                             font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7))
doc4 <- body_add_fpar(doc4, fpar(ftext(
  "The status-family BH adjustment in Panel B is the prespecified primary multiplicity family; Panel D presents the more conservative exposure-family BH sensitivity adjustment.",
  fp_text(font.size = 8, font.family = "Arial"))))
print(doc4, target = file.path(dir_tables, "table4_transitions.docx"))

d5 <- read.csv(file.path(dir_results, "tableS4_definitions.csv"))
d5$sensitivity <- ifelse(grepl("^S1", d5$sensitivity),
                         "Definition A (grip, chair, or gait <1.0 m/s, 2.5 m)",
                         "Definition F (grip, chair, or gait <0.8 m/s, 2.5 m; descriptive)")
d5$contrast <- clean_contrast(d5$contrast)
d5 <- d5 %>% mutate(cell = fmt_ci(aPR, ci_lo, ci_hi), pcell = fmt_p(p)) %>%
  select(sensitivity, wave, contrast, cell, pcell)
w5 <- d5 %>% pivot_wider(names_from = wave, values_from = c(cell, pcell), names_sep = "|")
outS5 <- data.frame(
  Sensitivity = w5$sensitivity, `Exposure contrast` = w5$contrast,
  `Wave 1` = w5$`cell|Wave 1`, `Wave 2` = w5$`cell|Wave 2`, `Wave 3` = w5$`cell|Wave 3`,
  `Pooled (GEE)` = w5$`cell|Pooled (GEE)`, `P (pooled)` = w5$`pcell|Pooled (GEE)`, check.names = FALSE
)
three_line(outS5, "Table S5. Alternative gait-inclusive outcome definitions (Definition A and Definition F)",
           c("Definition A adds gait speed <1.0 m/s (2.5 m timed segment); Definition F adds gait speed <0.8 m/s (2.5 m timed segment) and is descriptive only.",
             "Low grip strength alone is reported in Table 3A and is not repeated here. See Supplementary Note S1 regarding walking distance."),
           file.path(dir_supp, "tableS5_definitions.docx"))

file.copy(file.path(dir_jnha, "supplementary", "tableS1_key_values.docx"),
          file.path(dir_supp, "tableS1_key_values.docx"), overwrite = TRUE)
file.copy(file.path(dir_jnha, "supplementary", "tableS17_key_estimates.docx"),
          file.path(dir_supp, "tableS17_key_estimates.docx"), overwrite = TRUE)

cat("=== Sleep and Breathing tables & figures assembled ===\n")
