suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(flextable); library(officer)
})
options(stringsAsFactors = FALSE)

dir_results <- "results/analysis"
dir_jnha    <- "submission_packages/2026-11-04/01_JNHA"
dir_tables  <- file.path(dir_jnha, "tables")
dir_supp    <- file.path(dir_jnha, "supplementary")
dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_supp, recursive = TRUE, showWarnings = FALSE)

GE    <- "\u2265"
LE    <- "\u2264"
TIMES <- "\u00d7"
NDASH <- "\u2013"
MINUS <- "\u2212"
EMDASH <- "\u2014"
CHI2  <- "\u03c7\u00b2"
DELTA <- "\u0394"

fmt_ci <- function(est, lo, hi, d = 3) {
  ifelse(is.na(est), "", sprintf(paste0("%.", d, "f (%.", d, "f", NDASH, "%.", d, "f)"), est, lo, hi))
}
fmt_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}
fmt_num <- function(x, d = 3) ifelse(is.na(x), "", sprintf(paste0("%.", d, "f"), x))
fmt_ci_comma <- function(est, lo, hi, d = 3) {
  ifelse(is.na(est), "", sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), est, lo, hi))
}
fmt_int <- function(x) ifelse(is.na(x), "", format(as.integer(round(x)), big.mark = ",", trim = TRUE))

clean_contrast <- function(x) {
  x <- gsub("Short\\+restless", "Short sleep + restless", x)
  x <- gsub("Long\\+restless", "Long sleep + restless", x)
  x <- gsub("^Short only$", "Short sleep only", x)
  x <- gsub("^Long$", "Long sleep", x)
  x
}

three_line <- function(df, caption, note = NULL, path, fontsize = 8, widths = NULL) {
  ft <- flextable(df) %>%
    theme_booktabs() %>%
    fontsize(size = fontsize, part = "all") %>%
    font(fontname = "Arial", part = "all") %>%
    bold(part = "header") %>%
    align(align = "left", part = "all") %>%
    valign(valign = "top", part = "all") %>%
    autofit()
  if (!is.null(widths)) ft <- width(ft, width = widths)
  ft <- fit_to_width(ft, max_width = 7.0)
  doc <- read_docx()
  doc <- body_add_fpar(doc, fpar(ftext(caption, fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
  doc <- body_add_flextable(doc, ft)
  if (!is.null(note)) {
    for (n in note) doc <- body_add_fpar(doc, fpar(ftext(n, fp_text(font.size = 8, font.family = "Arial"))))
  }
  print(doc, target = path)
  invisible(path)
}

t2 <- read.csv(file.path(dir_results, "table2_main.csv")) %>% filter(model == "Model 3")
lev <- c("Short only", "Restless only", "Short+restless", "Long")
lab <- c("Short sleep only (<6 h)",
         paste0("Restless only (CES-D dc015 ", GE, "3)"),
         "Short sleep + restless",
         "Long sleep (>8 h, with or without restlessness)")
t2w <- t2 %>%
  mutate(contrast = factor(contrast, levels = lev),
         cell = fmt_ci(aPR, ci_lo, ci_hi),
         pcell = fmt_p(p),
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
  check.names = FALSE, stringsAsFactors = FALSE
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
  "The primary contrast is short sleep + restless versus the reference phenotype (6-8 h without frequent restlessness). The confirmatory test for co-occurrence is the additive interaction (RERI/AP; Table S18C).",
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
out18a <- data.frame(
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
out18b <- data.frame(
  Sample = mc$sample,
  n = fmt_int(mc$n),
  `AIC (joint)` = fmt_num(mc$AIC_joint, 1),
  `AIC (main)` = fmt_num(mc$AIC_main, 1),
  `Delta AIC` = fmt_num(mc$delta_AIC, 2),
  `LR chi-square` = fmt_num(mc$LR_chisq, 2),
  df = mc$df,
  `P (LR)` = fmt_p(mc$p_LR),
  check.names = FALSE
)
names(out18b)[5] <- paste0(DELTA, "AIC")
names(out18b)[6] <- paste0("LR ", CHI2)

rt <- read.csv(file.path(dir_results, "table3_reri.csv"))
rt$sample_clean <- gsub("by uid", "by participant", rt$sample)
out18c <- data.frame(
  Sample = rt$sample_clean,
  n = fmt_int(rt$n),
  Events = fmt_int(rt$events),
  `RERI (95% CI)` = fmt_ci_comma(rt$RERI, rt$RERI_lo, rt$RERI_hi, 3),
  `AP (95% CI)` = fmt_ci_comma(rt$AP, rt$AP_lo, rt$AP_hi, 3),
  `Multiplicative RR (95% CI)` = fmt_ci_comma(rt$mult_RR, rt$mult_lo, rt$mult_hi, 3),
  `RR (short only)` = fmt_num(rt$RR_Short, 3),
  `RR (restless only)` = fmt_num(rt$RR_Restless, 3),
  `RR (both)` = fmt_num(rt$RR_Both, 3),
  check.names = FALSE
)

doc18 <- read_docx()
doc18 <- body_add_fpar(doc18, fpar(ftext("Table S18. Component outcomes, model comparison, and additive interaction",
                                         fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
doc18 <- body_add_fpar(doc18, fpar(ftext("A. Component outcomes (primary contrast: short sleep + restless vs. reference)",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftA <- flextable(out18a) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
doc18 <- body_add_flextable(doc18, ftA)
doc18 <- body_add_fpar(doc18, fpar(ftext(
  paste0("Low grip strength (<28 kg for men; <18 kg for women) aligns with the handgrip-anchored possible sarcopenia criterion in AWGS 2025 and is reported once here. Adjusted prevalence ratios (aPRs) were adjusted for Model 3 covariates; pooled GEE models used an exchangeable correlation structure and robust standard errors. BH P (pooled) indicates Benjamini", NDASH, "Hochberg-adjusted P values across the two component outcomes at the pooled level."),
  fp_text(font.size = 8, font.family = "Arial"))))
doc18 <- body_add_fpar(doc18, fpar(ftext("B. Model comparison: six-category joint model vs. main-effects model",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftB <- flextable(out18b) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
doc18 <- body_add_flextable(doc18, ftB)
doc18 <- body_add_fpar(doc18, fpar(ftext(
  paste0("Poisson models were fitted for likelihood-ratio (LR) and Akaike information criterion (AIC) comparison; main effect estimates used modified Poisson regression with robust standard errors. ", DELTA, "AIC = AIC(joint) ", MINUS, " AIC(main); ", DELTA, "AIC ", LE, " 0 supports the joint model. For pooled GEE models, QIC (joint) = 25,979.91, QIC (main-effects) = 25,978.33, and ", DELTA, "QIC = 1.58. Model comparison is supporting evidence rather than the confirmatory criterion."),
  fp_text(font.size = 8, font.family = "Arial"))))
doc18 <- body_add_fpar(doc18, fpar(ftext("C. Additive interaction: RERI and AP (risk-ratio scale)",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftC <- flextable(out18c) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
doc18 <- body_add_flextable(doc18, ftC)
doc18 <- body_add_fpar(doc18, fpar(ftext(
  "AP, attributable proportion; CI, confidence interval; RERI, relative excess risk due to interaction; RR, risk ratio. Bootstrap 95% CIs used 2,000 replicates (clustered by participant for pooled estimates). A RERI 95% CI including 0 indicates no evidence of additive interaction. Wave-specific estimates are secondary. The wave-adjusted pooled sensitivity adds a wave indicator to the four-category model and does not alter the confirmatory criterion.",
  fp_text(font.size = 8, font.family = "Arial"))))
print(doc18, target = file.path(dir_supp, "tableS18_components.docx"))

flow <- read.csv(file.path(dir_results, "tableS1_sample_flow.csv"))
n3 <- flow$n[flow$step == "persons_3waves"]
cnt <- read.csv(file.path(dir_results, "table4_transition_counts.csv"))
cnt_clean <- data.frame(
  `Transition state` = cnt$status,
  n = fmt_int(cnt$n),
  `Percentage (%)` = sprintf("%.1f", cnt$pct),
  check.names = FALSE
)
rrr <- read.csv(file.path(dir_results, "table4_transitions.csv"))
pp <- read.csv(file.path(dir_results, "table4_predicted_probs.csv"))
rrrw <- rrr %>%
  mutate(cell = paste0(fmt_ci(RRR, ci_lo, ci_hi, 3), "; P = ", fmt_p(p)),
         cell_bh = fmt_p(p_BH_status)) %>%
  select(outcome, contrast, cell, cell_bh) %>%
  pivot_wider(names_from = outcome, values_from = c(cell, cell_bh), names_sep = "|")
rrr_exp <- rrr %>%
  mutate(cell_bh_exp = fmt_p(p_BH_exposure)) %>%
  select(outcome, contrast, cell_bh_exp) %>%
  pivot_wider(names_from = outcome, values_from = cell_bh_exp)
lev4 <- c("Short only", "Restless only", "Short+restless", "Long")
lab4 <- c("Short sleep only", "Restless only", "Short sleep + restless", "Long sleep")
out19b <- data.frame(
  `Baseline exposure` = lab4,
  Incident = rrrw$`cell|Incident`[match(lev4, rrrw$contrast)],
  Reversal = rrrw$`cell|Reversal`[match(lev4, rrrw$contrast)],
  `Stable positive` = rrrw$`cell|Stable positive`[match(lev4, rrrw$contrast)],
  `BH P (status, incident)` = rrrw$`cell_bh|Incident`[match(lev4, rrrw$contrast)],
  `BH P (status, reversal)` = rrrw$`cell_bh|Reversal`[match(lev4, rrrw$contrast)],
  `BH P (status, stable positive)` = rrrw$`cell_bh|Stable positive`[match(lev4, rrrw$contrast)],
  check.names = FALSE
)
out19d <- data.frame(
  `Baseline exposure` = lab4,
  `BH P (exposure, incident)` = rrr_exp$Incident[match(lev4, rrr_exp$contrast)],
  `BH P (exposure, reversal)` = rrr_exp$Reversal[match(lev4, rrr_exp$contrast)],
  `BH P (exposure, stable positive)` = rrr_exp$`Stable positive`[match(lev4, rrr_exp$contrast)],
  check.names = FALSE
)
pp_ref <- pp %>%
  filter(type == "Reference profile") %>%
  mutate(cell = sprintf("%.1f%%", 100 * prob)) %>%
  select(joint_phenotype_main, status, cell) %>%
  pivot_wider(names_from = status, values_from = cell)
out19c <- data.frame(
  `Baseline exposure` = c("Reference", "Short sleep only", "Restless only", "Short sleep + restless", "Long sleep"),
  `Stable negative` = pp_ref$`Stable negative`,
  Incident = pp_ref$Incident,
  Reversal = pp_ref$Reversal,
  `Stable positive` = pp_ref$`Stable positive`,
  check.names = FALSE
)

doc19 <- read_docx()
doc19 <- body_add_fpar(doc19, fpar(ftext(paste0("Table S19. Baseline joint sleep phenotype and four-state transitions across 2011", NDASH, "2015"),
                                         fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
doc19 <- body_add_fpar(doc19, fpar(ftext("A. State distribution in the longitudinal analytic sample",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftA19 <- flextable(cnt_clean) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit()
doc19 <- body_add_flextable(doc19, ftA19)
doc19 <- body_add_fpar(doc19, fpar(ftext(
  sprintf("Participants with three waves of measurable modified possible sarcopenia and joint sleep phenotype: %s; participants with complete baseline covariates entered into the multinomial model: %s.",
          format(n3, big.mark = ","), format(sum(cnt$n), big.mark = ",")),
  fp_text(font.size = 8, font.family = "Arial"))))
doc19 <- body_add_fpar(doc19, fpar(ftext("B. Relative risk ratios (RRRs) from multinomial logistic regression (reference outcome: stable negative)",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftB19 <- flextable(out19b) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
doc19 <- body_add_flextable(doc19, ftB19)
doc19 <- body_add_fpar(doc19, fpar(ftext(
  paste0("Each cell shows RRR (95% CI); unadjusted P. Reference outcome = stable negative; reference exposure = 6", NDASH, "8 h without frequent restlessness. Adjusted for baseline age, sex, education, marital status, seven chronic conditions, ADL limitations, ever smoking, and ever drinking. Panel B reports the prespecified primary Benjamini", NDASH, "Hochberg (BH) family across the three status contrasts within each exposure; Panel D reports the sensitivity BH family across the four exposure contrasts within each outcome."),
  fp_text(font.size = 8, font.family = "Arial"))))
doc19 <- body_add_fpar(doc19, fpar(ftext("C. Predicted probabilities at the reference covariate profile",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftC19 <- flextable(out19c) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
doc19 <- body_add_flextable(doc19, ftC19)
doc19 <- body_add_fpar(doc19, fpar(ftext(
  "Probabilities were predicted for each baseline joint sleep phenotype at the reference covariate profile: baseline median age, male, primary education or below, unmarried, no chronic conditions, no ADL limitation, never smoking, and never drinking.",
  fp_text(font.size = 8, font.family = "Arial"))))
doc19 <- body_add_fpar(doc19, fpar(ftext("D. Sensitivity BH family: within each outcome across four exposure contrasts",
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftD19 <- flextable(out19d) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
doc19 <- body_add_flextable(doc19, ftD19)
doc19 <- body_add_fpar(doc19, fpar(ftext(
  "The status-family BH adjustment in Panel B is the prespecified primary multiplicity family; Panel D presents the more conservative exposure-family BH sensitivity adjustment.",
  fp_text(font.size = 8, font.family = "Arial"))))
print(doc19, target = file.path(dir_supp, "tableS19_transitions.docx"))

three_line(out18b, "Table S2. Model comparison: six-category joint model vs. main-effects model",
           c(paste0("Poisson models were fitted for likelihood-ratio (LR) and AIC comparison; main effect estimates used modified Poisson regression with robust standard errors."),
             paste0(DELTA, "AIC = AIC(joint) ", MINUS, " AIC(main); ", DELTA, "AIC ", LE, " 0 supports the joint model. For pooled GEE models, QIC (joint) = 25,979.91, QIC (main-effects) = 25,978.33, and ", DELTA, "QIC = 1.58 (descriptive).")),
           file.path(dir_supp, "tableS2_model_comparison.docx"))

miss <- read.csv(file.path(dir_results, "tableS1_missingness.csv"))
lab_map <- c(
  possible_sarcopenia_B = "Possible sarcopenia (modified)",
  low_grip = "Low grip strength",
  low_chair = "Slow 5-time chair stand",
  sleep_hours = "Sleep duration",
  restless = "Sleep restlessness",
  joint_phenotype_main = "Joint sleep phenotype",
  bmi = "Body mass index (BMI)",
  waist_cm = "Waist circumference",
  cesd9 = "CES-D-9 score",
  diabe = "Diabetes",
  hearte = "Heart disease",
  hibpe = "Hypertension",
  cancre = "Cancer",
  lunge = "Lung disease",
  stroke = "Stroke",
  arthre = "Arthritis",
  adl4 = "ADL limitations",
  drink_ever = "Ever drinking",
  smoke_ever = "Ever smoking",
  marital = "Marital status",
  female = "Sex",
  education = "Education",
  age = "Age"
)
miss$Variable <- ifelse(miss$variable %in% names(lab_map), lab_map[miss$variable], miss$variable)
missw <- miss %>%
  mutate(pct = sprintf("%.1f", pct_missing)) %>%
  select(Variable, wave, pct) %>%
  pivot_wider(names_from = wave, values_from = pct)
names(missw) <- c("Variable", "Wave 1 (2011), %", "Wave 2 (2013), %", "Wave 3 (2015), %")

cmp <- read.csv(file.path(dir_results, "tableS1d_complete_vs_excluded.csv"))
cmp_clean <- data.frame(
  Wave = c("2011", "2013", "2015")[match(as.integer(cmp$wave), 1:3)],
  `Included (n)` = fmt_int(cmp$included_n),
  `Excluded (n)` = fmt_int(cmp$excluded_n),
  `Median age, incl.` = sprintf("%.1f", cmp$age_med_inc),
  `Median age, excl.` = sprintf("%.1f", cmp$age_med_exc),
  `Women %, incl.` = sprintf("%.1f", cmp$female_pct_inc),
  `Women %, excl.` = sprintf("%.1f", cmp$female_pct_exc),
  `Possible sarcopenia %, incl.` = sprintf("%.1f", cmp$sarc_pct_inc),
  `Possible sarcopenia %, excl.` = sprintf("%.1f", cmp$sarc_pct_exc),
  `Short sleep %, incl.` = sprintf("%.1f", cmp$short_pct_inc),
  `Short sleep %, excl.` = sprintf("%.1f", cmp$short_pct_exc),
  `Restlessness %, incl.` = sprintf("%.1f", cmp$restless_pct_inc),
  `Restlessness %, excl.` = sprintf("%.1f", cmp$restless_pct_exc),
  check.names = FALSE
)

docS3 <- read_docx()
docS3 <- body_add_fpar(docS3, fpar(ftext("Table S3. Missingness by variable and wave, and complete cases vs. excluded participants",
                                         fp_text(bold = TRUE, font.size = 10, font.family = "Arial"))))
docS3 <- body_add_fpar(docS3, fpar(ftext(paste0("A. Percentage missing among participants aged ", GE, "60 years"),
                                         fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftS3a <- flextable(missw) %>% theme_booktabs() %>% fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
docS3 <- body_add_flextable(docS3, ftS3a)
docS3 <- body_add_fpar(docS3, fpar(ftext(
  "B. Complete cases vs. excluded participants among those with both modified possible sarcopenia and the joint sleep phenotype measurable",
  fp_text(bold = TRUE, font.size = 9, font.family = "Arial"))))
ftS3b <- flextable(cmp_clean) %>% theme_booktabs() %>% fontsize(size = 7.5, part = "all") %>%
  font(fontname = "Arial", part = "all") %>% bold(part = "header") %>% autofit() %>% fit_to_width(7)
docS3 <- body_add_flextable(docS3, ftS3b)
docS3 <- body_add_fpar(docS3, fpar(ftext(
  "Percentages are column percentages within each wave among included (incl.) and excluded (excl.) participants. CES-D-9 was used only in sensitivity analyses and was not required for the main complete-case sample.",
  fp_text(font.size = 8, font.family = "Arial"))))
print(docS3, target = file.path(dir_supp, "tableS3_missingness.docx"))

pivot_sens_clean <- function(path, caption, note = NULL, out_path, sens_label_fn = NULL) {
  d <- read.csv(path)
  if (!"sensitivity" %in% names(d)) d$sensitivity <- ""
  if (!is.null(sens_label_fn)) d$sensitivity <- sens_label_fn(d$sensitivity)
  d$contrast <- clean_contrast(d$contrast)
  d <- d %>% mutate(cell = fmt_ci(aPR, ci_lo, ci_hi), pcell = fmt_p(p)) %>%
    select(sensitivity, wave, contrast, cell, pcell)
  w <- d %>% pivot_wider(names_from = wave, values_from = c(cell, pcell), names_sep = "|")
  waves <- grep("^cell\\|", names(w), value = TRUE)
  out <- data.frame(
    Sensitivity = w$sensitivity,
    `Exposure contrast` = w$contrast,
    check.names = FALSE
  )
  for (wv in sub("^cell\\|", "", waves)) out[[wv]] <- w[[paste0("cell|", wv)]]
  out$`P (pooled)` <- w[[grep("^pcell\\|Pooled", names(w), value = TRUE)[1]]]
  three_line(out, caption, note, out_path)
}

d4 <- read.csv(file.path(dir_results, "tableS3_long_restless.csv"))
d4$model_clean <- ifelse(grepl("^S8a", d4$sensitivity),
                         "Six-category model (long sleep + restless separate)",
                         "Excluding long sleep + restless")
d4$contrast <- clean_contrast(d4$contrast)
d4w <- d4 %>% mutate(cell = fmt_ci(aPR, ci_lo, ci_hi), pcell = fmt_p(p)) %>%
  select(model_clean, wave, contrast, cell, pcell) %>%
  pivot_wider(names_from = wave, values_from = c(cell, pcell), names_sep = "|")
outS4 <- data.frame(
  Model = d4w$model_clean,
  `Exposure contrast` = d4w$contrast,
  `Wave 1 (2011)` = d4w$`cell|Wave 1`,
  `Wave 2 (2013)` = d4w$`cell|Wave 2`,
  `Wave 3 (2015)` = d4w$`cell|Wave 3`,
  `Pooled (GEE)` = d4w$`cell|Pooled (GEE)`,
  `P (pooled)` = d4w$`pcell|Pooled (GEE)`,
  check.names = FALSE
)
three_line(outS4, "Table S4. Six-category model and exclusion of long sleep + restless",
           c("The main analysis merges long sleep with and without restlessness; this table lists long sleep + restless separately and evaluates excluding that category.",
             "Long sleep + restless is a small, exploratory category; no confirmatory claim is made."),
           file.path(dir_supp, "tableS4_long_restless.docx"))

pivot_sens_clean(
  file.path(dir_results, "tableS4_definitions.csv"),
  "Table S5. Alternative gait-inclusive outcome definitions (Definition A and Definition F)",
  c("Definition A adds gait speed <1.0 m/s (2.5 m timed segment); Definition F adds gait speed <0.8 m/s (2.5 m timed segment) and is descriptive only.",
    "Low grip strength alone is reported in Table S18A and is not repeated here. See Supplementary Note S1 regarding walking distance."),
  file.path(dir_supp, "tableS5_definitions.docx"),
  sens_label_fn = function(s) ifelse(grepl("^S1", s),
    "Definition A (grip, chair, or gait <1.0 m/s, 2.5 m)",
    paste0("Definition F (grip, chair, or gait <0.8 m/s, 2.5 m; descriptive)"))
)

dmi <- read.csv(file.path(dir_results, "tableS5_mi.csv"))
dmi$contrast <- clean_contrast(dmi$contrast)
dmiw <- dmi %>% mutate(cell = fmt_ci(aPR, ci_lo, ci_hi)) %>%
  select(wave, contrast, cell) %>% pivot_wider(names_from = wave, values_from = cell)
outS6 <- data.frame(
  `Exposure contrast` = dmiw$contrast,
  `Wave 1 (2011)` = dmiw$`Wave 1`,
  `Wave 2 (2013)` = dmiw$`Wave 2`,
  `Wave 3 (2015)` = dmiw$`Wave 3`,
  `Pooled (GEE)` = dmiw$`Pooled (GEE)`,
  check.names = FALSE
)
three_line(outS6, "Table S6. Multiple imputation sensitivity analysis (m = 20, maxit = 20)",
           c("The imputation model included outcome, exposure, wave, all main covariates, and auxiliary variables (BMI, waist circumference, sleep duration, sleep restlessness, grip strength, 5-time chair stand, and gait speed).",
             "Exposure and outcome were not imputed; Rubin's rules combined estimates and robust covariance matrices."),
           file.path(dir_supp, "tableS6_mi.docx"))

pivot_sens_clean(
  file.path(dir_results, "tableS6_cesd9.csv"),
  "Table S7. Additional adjustment for CES-D-9 (excluding sleep-restlessness item dc015)",
  c(paste0("CES-D-9 = dc009", NDASH, "dc014 + dc016", NDASH, "dc018 (0", NDASH, "3 scoring; positively worded items dc013 and dc016 reverse-scored)."),
    "CES-D-9 was a sensitivity covariate only and was not required for the main complete-case sample."),
  file.path(dir_supp, "tableS7_cesd9.docx"),
  sens_label_fn = function(s) rep("Model 3 + CES-D-9", length(s))
)

pivot_sens_clean(
  file.path(dir_results, "tableS7_adl.csv"),
  "Table S8. Main model without adjustment for ADL limitations",
  "ADL limitations may lie on the causal pathway; this sensitivity analysis removes ADL limitations from the Model 3 adjustment set.",
  file.path(dir_supp, "tableS8_adl.docx"),
  sens_label_fn = function(s) rep("Model 3 without ADL limitations", length(s))
)

pivot_sens_clean(
  file.path(dir_results, "tableS8_extreme.csv"),
  "Table S9. Analysis before extreme-value cleaning (raw grip strength and chair-stand values)",
  paste0("The main analysis excludes implausible values (grip strength = 0 kg, 5-time chair stand ", LE, "1 s, gait speed >3 m/s, BMI >60 or <12 kg/m\u00b2, height <1.2 m, waist circumference <20 cm set to missing)."),
  file.path(dir_supp, "tableS9_extreme.docx"),
  sens_label_fn = function(s) rep("Unfiltered raw measurements", length(s))
)

pivot_sens_clean(
  file.path(dir_results, "tableS9_alt_cutpoints.csv"),
  paste0("Table S10. Alternative exposure cutpoints (short ", LE, "6 h, long ", GE, "8 h, restlessness ", GE, "2)"),
  paste0("The main analysis uses short sleep <6 h, long sleep >8 h, and frequent restlessness ", GE, "3."),
  file.path(dir_supp, "tableS10_alt_cutpoints.docx"),
  sens_label_fn = function(s) rep(paste0("Alternative cutpoints (", LE, "6 h, ", GE, "8 h, restlessness ", GE, "2)"), length(s))
)

pivot_sens_clean(
  file.path(dir_results, "table3_components_bcomplete.csv"),
  "Table S11. Complete-component sensitivity (both grip strength and 5-time chair stand measured)",
  "Restricted to participants with both handgrip strength and 5-time chair stand measured; outcome remains modified possible sarcopenia.",
  file.path(dir_supp, "tableS11_bcomplete.docx"),
  sens_label_fn = function(s) rep("Both grip strength and chair stand measured", length(s))
)

pivot_sens_clean(
  file.path(dir_results, "tableS11_current.csv"),
  "Table S12. Current smoking and drinking instead of ever smoking and drinking",
  "Current smoking was defined as currently smoking at the interview wave; current drinking was defined as any alcohol consumption in the past year; never users of the corresponding behavior were coded as 0.",
  file.path(dir_supp, "tableS12_current.docx"),
  sens_label_fn = function(s) rep("Current smoking and drinking", length(s))
)

pivot_sens_clean(
  file.path(dir_results, "tableS12_exclude2015new.csv"),
  "Table S13. Excluding participants first observed in 2015 (no 2011 or 2013 interview)",
  "Participants first observed in Wave 3 (2015) were excluded to evaluate whether refresher sample composition influenced the 2015 or pooled estimates.",
  file.path(dir_supp, "tableS13_exclude2015new.docx"),
  sens_label_fn = function(s) rep("Excluding participants first observed in 2015", length(s))
)

ev <- read.csv(file.path(dir_results, "tableS14_evalue.csv"))
outS14 <- data.frame(
  `Primary aPR (95% CI)` = fmt_ci(ev$estimate, ev$ci_lo, ev$ci_hi, 3),
  `E-value (point estimate)` = fmt_num(ev$evalue_point, 2),
  `E-value (CI limit)` = fmt_num(ev$evalue_ci, 2),
  check.names = FALSE
)
three_line(outS14, "Table S14. E-value for unmeasured confounding of the primary pooled association",
           "The E-value represents the minimum strength of association on the risk-ratio scale that an unmeasured confounder would need with both the exposure and the outcome to fully explain away the observed association, conditional on measured covariates.",
           file.path(dir_supp, "tableS14_evalue.docx"))

th <- read.csv(file.path(dir_results, "tableS16_gee_three_wave.csv"))
outS15 <- data.frame(
  `Exposure contrast` = clean_contrast(th$contrast),
  `aPR (95% CI)` = fmt_ci(th$aPR, th$ci_lo, th$ci_hi),
  P = fmt_p(th$p),
  check.names = FALSE
)
three_line(outS15, "Table S15. GEE sensitivity restricted to participants with all three waves",
           c(sprintf("Balanced three-wave sample: %s participants %s 3 waves = %s person-waves; all three waves had complete main covariates.",
                     format(th$n[1] / 3, big.mark = ","), TIMES, format(th$n[1], big.mark = ",")),
             "Adjusted for Model 3 covariates using an exchangeable correlation structure and robust standard errors. This sensitivity examines whether the person-wave union estimate was driven by single-wave participants."),
           file.path(dir_supp, "tableS15_gee_three_wave.docx"))

cs <- read.csv(file.path(dir_results, "table2m_gee_corstr.csv"))
cs$contrast <- clean_contrast(cs$contrast)
csw <- cs %>% mutate(cell = fmt_ci(aPR, ci_lo, ci_hi)) %>%
  select(correlation, contrast, cell) %>%
  pivot_wider(names_from = correlation, values_from = cell)
outS16 <- data.frame(
  `Exposure contrast` = csw$contrast,
  Exchangeable = csw$exchangeable,
  Independence = csw$independence,
  `AR(1)` = csw$ar1,
  check.names = FALSE
)
three_line(outS16, "Table S16. GEE correlation-structure sensitivity analysis",
           "Exchangeable is the primary GEE correlation structure; independence and first-order autoregressive (AR[1]) structures are prespecified sensitivity analyses. All models used Model 3 covariates and robust standard errors.",
           file.path(dir_supp, "tableS16_gee_corstr.docx"))

s1_df <- data.frame(
  Item = c(
    paste0("Aged ", GE, "60 years, 2011 / 2013 / 2015"),
    "Modified possible sarcopenia + joint phenotype measurable, 2011 / 2013 / 2015",
    "Complete main covariates, 2011 / 2013 / 2015",
    "Retention among those measurable, 2011 / 2013 / 2015",
    "Pooled GEE person-waves / unique participants",
    "Three-wave measurable / three-wave complete covariates",
    "Possible sarcopenia prevalence 2011, % (95% CI)",
    "Possible sarcopenia prevalence 2013, % (95% CI)",
    "Possible sarcopenia prevalence 2015, % (95% CI)",
    "Primary aPR, Wave 1 (2011)",
    "Primary aPR, Wave 2 (2013)",
    "Primary aPR, Wave 3 (2015)",
    "Primary aPR, pooled GEE",
    "Primary aPR, balanced three-wave sample",
    paste0("Exposure ", TIMES, " wave joint Wald test"),
    "Model 1 pooled aPR (unadjusted)",
    "Model 2 pooled aPR (sociodemographic-adjusted)",
    "Model 3 pooled aPR (fully adjusted primary)",
    "Trend aPR per point, Wave 1 (2011)",
    "Trend aPR per point, Wave 2 (2013)",
    "Trend aPR per point, Wave 3 (2015)",
    "Trend aPR per point, pooled GEE",
    "Continuous grip strength, beta (kg)",
    "Continuous 5-time chair stand, beta (s)",
    paste0("Age 60", NDASH, "69 years, aPR"),
    paste0("Age ", GE, "70 years, aPR"),
    "Age interaction P",
    "Sex interaction P",
    "Education interaction P",
    "ADL limitations interaction P",
    "Chronic conditions interaction P",
    paste0("Age 60", NDASH, "69 years, reduced adjustment"),
    paste0("Age ", GE, "70 years, reduced adjustment"),
    "Age interaction P, reduced adjustment",
    paste0("Chronic conditions 0", NDASH, "1, reduced adjustment"),
    paste0("Chronic conditions ", GE, "2, reduced adjustment"),
    "Chronic conditions interaction P, reduced adjustment",
    paste0("RERI 2", TIMES, "2 non-long subset / events"),
    paste0("RERI 2", TIMES, "2 cell sizes (reference / short / restless / both)"),
    "Baseline-stratified logistic incident OR",
    "Baseline-stratified logistic reversal OR",
    "Baseline-stratified logistic stable-positive OR",
    "Current smoking/drinking sensitivity, Wave 2 n",
    "RCS pooled nonlinear test",
    "RCS wave-specific nonlinear P (2011 / 2013 / 2015)",
    "RCS 3-knot nonlinear P",
    "RCS truncated nonlinear P",
    paste0("Spline ", TIMES, " restlessness interaction"),
    "Definition A pooled aPR (gait <1.0 m/s)",
    "Definition F pooled aPR (gait <0.8 m/s; descriptive)",
    "Long sleep + restless separate pooled aPR",
    "Excluding long sleep + restless pooled aPR",
    "Both grip and chair stand measured pooled aPR",
    "GEE independence correlation pooled aPR",
    "GEE AR(1) correlation pooled aPR",
    "CES-D-9 adjusted pooled aPR",
    "Multiple imputation pooled aPR",
    "Without ADL adjustment pooled aPR",
    "Before extreme-value cleaning pooled aPR",
    "Alternative cutpoints pooled aPR",
    "Current smoking/drinking pooled aPR",
    "Excluding participants first observed in 2015 pooled aPR",
    "Phenotype-measurable denominators, 2011 / 2013 / 2015",
    "Reference phenotype, % of phenotype-measurable sample",
    "Short sleep + restlessness, % of phenotype-measurable sample",
    "Long sleep + restlessness, % of phenotype-measurable sample",
    "RCS reference sleep duration"
  ),
  `Estimate or count` = c(
    "7,290 / 8,524 / 9,845",
    "5,618 / 5,636 / 7,471",
    "5,478 / 5,353 / 6,623",
    "97.5% / 95.0% / 88.6%",
    "17,454 / 9,144",
    "2,872 / 2,632",
    paste0("47.4% (46.1", NDASH, "48.7), n = 5,819"),
    paste0("42.3% (41.1", NDASH, "43.6), n = 6,173"),
    paste0("38.8% (37.7", NDASH, "39.9), n = 7,948"),
    paste0("1.130 (1.053", NDASH, "1.212), P < 0.001"),
    paste0("1.041 (0.957", NDASH, "1.133), P = 0.348"),
    paste0("1.116 (1.026", NDASH, "1.213), P = 0.010"),
    paste0("1.096 (1.046", NDASH, "1.148), P < 0.001"),
    paste0("1.070 (0.996", NDASH, "1.150), P = 0.066"),
    paste0(CHI2, " = 14.95, df = 8, P = 0.060"),
    paste0("1.258 (1.200", NDASH, "1.318)"),
    paste0("1.158 (1.106", NDASH, "1.212)"),
    paste0("1.096 (1.046", NDASH, "1.148)"),
    paste0("1.068 (1.032", NDASH, "1.106)"),
    paste0("1.023 (0.982", NDASH, "1.066)"),
    paste0("1.068 (1.027", NDASH, "1.111)"),
    paste0("1.052 (1.029", NDASH, "1.076)"),
    paste0(MINUS, "0.714 (", MINUS, "1.013 to ", MINUS, "0.416), P < 0.001"),
    paste0("0.242 (0.058", NDASH, "0.426), P = 0.010"),
    paste0("1.174 (1.099", NDASH, "1.254)"),
    paste0("1.013 (0.954", NDASH, "1.076)"),
    "0.001", "0.540", "0.111", "0.146", "0.055",
    paste0("1.194 (1.118", NDASH, "1.274)"),
    paste0("1.025 (0.966", NDASH, "1.088)"),
    "<0.001",
    paste0("1.150 (1.082", NDASH, "1.222)"),
    paste0("1.054 (0.987", NDASH, "1.125)"),
    "0.025",
    "15,785 / 6,372",
    "7,425 / 2,454 / 2,179 / 3,727",
    paste0("1.33 (1.006", NDASH, "1.757)"),
    paste0("1.05 (0.76", NDASH, "1.45)"),
    paste0("0.95 (0.69", NDASH, "1.31)"),
    "4,019",
    paste0(CHI2, " = 18.07, df = 2, P < 0.001"),
    "0.054 / 0.002 / 0.056",
    "<0.001", "<0.001",
    paste0(CHI2, " = 6.24, df = 3, P = 0.100"),
    paste0("1.019 (1.005", NDASH, "1.032)"),
    paste0("1.042 (1.019", NDASH, "1.066)"),
    paste0("1.173 (1.058", NDASH, "1.301)"),
    paste0("1.095 (1.045", NDASH, "1.147)"),
    paste0("1.080 (1.028", NDASH, "1.135)"),
    paste0("1.099 (1.047", NDASH, "1.153)"),
    paste0("1.092 (1.042", NDASH, "1.144)"),
    paste0("1.037 (0.986", NDASH, "1.091)"),
    paste0("1.100 (1.051", NDASH, "1.150)"),
    paste0("1.129 (1.079", NDASH, "1.182)"),
    paste0("1.088 (1.040", NDASH, "1.139)"),
    paste0("1.080 (1.011", NDASH, "1.154)"),
    paste0("1.102 (1.050", NDASH, "1.156)"),
    paste0("1.092 (1.043", NDASH, "1.144)"),
    "6,599 / 7,266 / 8,825",
    "43.9 / 42.5 / 41.5",
    "23.1 / 20.8 / 21.2",
    "1.4 / 1.5 / 1.9",
    "7 h"
  ),
  Section = c(
    rep("Section 3.1; Figure 1A", 6),
    rep("Section 3.1; Figure 1D", 3),
    rep("Section 3.2; Table 2", 4),
    "Section 3.2; Table S15",
    "Section 3.2; Table 2",
    rep("Section 3.2", 7),
    rep("Section 3.4", 2),
    rep("Section 3.4; Figure 2C", 7),
    rep("Section 3.4", 6),
    rep("Section 3.3; Table S18C", 2),
    rep("Section 3.5", 3),
    "Section 3.6; Table S12",
    rep("Section 3.4; Figure 2A-B", 5),
    rep("Section 3.6; Table S5", 2),
    rep("Section 3.6; Table S4", 2),
    "Section 3.6; Table S11",
    rep("Section 3.6; Table S16", 2),
    "Section 3.6; Table S7",
    "Section 3.6; Table S6",
    "Section 3.6; Table S8",
    "Section 3.6; Table S9",
    "Section 3.6; Table S10",
    "Section 3.6; Table S12",
    "Section 3.6; Table S13",
    rep("Section 3.1; Figure 1B", 4),
    "Section 3.4; Figure 2A"
  ),
  check.names = FALSE
)
three_line(s1_df, "Table S1. Selected estimates and sample-flow values reported in the main text",
           c("Values are shown at the precision reported in the main text; all estimates correspond to the primary and sensitivity models described in Sections 2 and 3.",
             "aPR, adjusted prevalence ratio; AR(1), first-order autoregressive; CI, confidence interval; df, degrees of freedom; GEE, generalized estimating equations; OR, odds ratio; RCS, restricted cubic spline; RERI, relative excess risk due to interaction."),
           file.path(dir_supp, "tableS1_key_values.docx"), fontsize = 7.5)

s17_df <- data.frame(
  Measure = c(
    "Primary aPR, pooled GEE",
    "Primary aPR, balanced three-wave sample",
    paste0("Exposure ", TIMES, " wave heterogeneity (", CHI2, ")"),
    "RERI, pooled",
    "AP, pooled",
    "Multiplicative RR",
    "RERI, wave-adjusted",
    "AP, wave-adjusted",
    "RERI, Wave 3 (2015)",
    "CES-D-9 adjusted aPR, pooled",
    paste0("Age 60", NDASH, "69 years, aPR"),
    paste0("Age ", GE, "70 years, aPR"),
    "Age interaction P",
    "Incident RRR (short sleep + restless)",
    "Reversal RRR (short sleep + restless)",
    "Stable positive RRR (short sleep + restless)",
    "Reversal RRR (restless only)",
    "Continuous 5-time chair stand beta (s)",
    paste0("Spline ", TIMES, " restlessness interaction (", CHI2, ")"),
    "Chronic conditions interaction P (reduced adjustment)",
    "Primary 2011 analytic sample (n)",
    "2011 prevalence denominator (n)",
    "Current smoking/drinking Wave 2 sample (n)",
    "CES-D-9 missing, 2011 (%)",
    "CES-D-9 missing, 2013 (%)",
    "CES-D-9 missing, 2015 (%)",
    "Predicted probability, reference: stable negative (%)",
    "Predicted probability, reference: incident (%)",
    "Predicted probability, reference: reversal (%)",
    "Predicted probability, reference: stable positive (%)",
    "Predicted probability, short sleep + restless: stable negative (%)",
    "Predicted probability, short sleep + restless: incident (%)",
    "Predicted probability, short sleep + restless: reversal (%)",
    "Predicted probability, short sleep + restless: stable positive (%)",
    "2015 chronic condition missingness, upper bound (%)",
    "2015 chronic condition missingness, lower bound (%)"
  ),
  Estimate = c("1.096","1.070","14.95", paste0(MINUS,"0.060"), paste0(MINUS,"0.054"), "0.944",
               paste0(MINUS,"0.078"), paste0(MINUS,"0.071"), paste0(MINUS,"0.190"), "1.037",
               "1.174","1.013","","1.32","1.52","1.48","1.41","0.242","6.24","",
               "5,478","5,819","4,019","13.7","19.5","18.1","33.9","33.8","21.6","10.7",
               "26.6","35.1","25.9","12.4","8.9","7.8"),
  Lower = c("1.046","0.996","", paste0(MINUS,"0.147"), paste0(MINUS,"0.133"), "0.872",
            paste0(MINUS,"0.171"), paste0(MINUS,"0.157"), paste0(MINUS,"0.348"), "0.986",
            "1.099","0.954","","1.00","1.16","1.07","1.03","0.058","", "",
            rep("", 16)),
  Upper = c("1.148","1.150","", "0.025", "0.022", "1.021",
            "0.007", "0.007", paste0(MINUS,"0.039"), "1.091",
            "1.254","1.076","","1.74","2.00","2.04","1.93","0.426","", "",
            rep("", 16)),
  P = c("<0.001","0.066","0.060","","","","","","","0.159","","","0.001",
        "0.047","0.002","0.017","0.033","0.010","0.100","0.025",
        rep("", 16)),
  check.names = FALSE
)
three_line(s17_df, "Table S17. Consolidated summary of key estimates with 95% confidence intervals and P values",
           c("Values are shown at the precision reported in the main text and correspond to Tables 1-2 and Tables S1-S19.",
             "aPR, adjusted prevalence ratio; AP, attributable proportion; CI, confidence interval; RERI, relative excess risk due to interaction; RR, risk ratio; RRR, relative risk ratio. Empty cells indicate quantities not applicable."),
           file.path(dir_supp, "tableS17_key_estimates.docx"), fontsize = 7.5)

cat("=== JNHA tables rebuilt cleanly ===\n")
