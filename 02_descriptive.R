set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(gtsummary); library(flextable)
  library(officer)
})
source("scripts/mc_trace.R")
options(stringsAsFactors = FALSE, gtsummary.theme_pkg_msg = FALSE)

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"
dir_tables   <- "manuscript/tables"
dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)

b  <- readRDS(file.path(dir_analysis, "analysis_base.rds"))
ms <- readRDS(file.path(dir_analysis, "main_sample.rds"))
b60 <- b %>% filter(age60 == 1)
ms <- mc_checkpoint(ms, "纳入：Table 1 与描述性分析样本（主分析完整病例）", id = "uid")

wilson <- function(x, n) {
  if (n == 0) return(c(NA, NA))
  z <- qnorm(0.975); p <- x / n
  den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  hw  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  c(ctr - hw, ctr + hw)
}
prev <- b60 %>% filter(!is.na(possible_sarcopenia_B)) %>%
  group_by(wave) %>%
  summarise(n = n(), events = sum(possible_sarcopenia_B), .groups = "drop") %>%
  rowwise() %>%
  mutate(prev = 100 * events / n,
         ci_lo = 100 * wilson(events, n)[1],
         ci_hi = 100 * wilson(events, n)[2]) %>%
  ungroup()
write.csv(prev, file.path(dir_results, "table1b_prevalence.csv"), row.names = FALSE)

pheno_dist <- b60 %>% filter(!is.na(joint_phenotype)) %>%
  count(wave, joint_phenotype, name = "n") %>%
  group_by(wave) %>% mutate(den = sum(n), pct = 100 * n / den) %>% ungroup()
write.csv(pheno_dist, file.path(dir_results, "fig1b_phenotype_distribution.csv"), row.names = FALSE)

t1_vars <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
             "cancre","lunge","arthre","adl4","smoke_ever","drink_ever","bmi","waist_cm")
t1_dat <- ms %>% filter(wave == 1) %>% select(all_of(t1_vars), joint_phenotype)
t1_dat$female   <- factor(t1_dat$female, levels = c(0,1), labels = c("Male","Female"))
t1_dat$married  <- factor(t1_dat$married, levels = c(0,1), labels = c("Other","Married/partnered"))
for (v in c("hibpe","diabe","hearte","stroke","cancre","lunge","arthre","smoke_ever","drink_ever")) {
  t1_dat[[v]] <- factor(t1_dat[[v]], levels = c(0,1), labels = c("No","Yes"))
}
t1_dat$adl4 <- factor(t1_dat$adl4, levels = 0:4)

tbl <- t1_dat %>%
  tbl_summary(
    by = joint_phenotype,
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})",
                     all_categorical() ~ "{n} ({p}%)"),
    digits = list(all_continuous() ~ 1),
    label = list(
      age ~ "Age, years", female ~ "Sex", edu3 ~ "Education",
      married ~ "Marital status", hibpe ~ "Hypertension", diabe ~ "Diabetes",
      hearte ~ "Heart disease", stroke ~ "Stroke", cancre ~ "Cancer",
      lunge ~ "Lung disease", arthre ~ "Arthritis", adl4 ~ "ADL limitations (0–4)",
      smoke_ever ~ "Ever smoking", drink_ever ~ "Ever drinking",
      bmi ~ "BMI, kg/m²", waist_cm ~ "Waist circumference, cm"),
    missing_text = "Missing",
    percent = "column"
  ) %>%
  add_overall() %>%
  add_p(test = list(all_continuous() ~ "kruskal.test",
                    all_categorical() ~ "chisq.test")) %>%
  modify_header(label = "**Characteristic**") %>%
  bold_labels()

t1_df <- as_tibble(tbl)
write.csv(t1_df, file.path(dir_results, "table1_baseline.csv"), row.names = FALSE)

ft <- as_flex_table(tbl) %>%
  theme_booktabs() %>%
  fontsize(size = 8, part = "all") %>%
  font(fontname = "Arial", part = "all") %>%
  autofit()
doc_t1 <- read_docx()
doc_t1 <- body_add_fpar(doc_t1, fpar(ftext(
  "Table 1. Baseline (2011) characteristics of the main analytic sample by joint sleep phenotype",
  fp_text(bold = TRUE, font.size = 10))))
doc_t1 <- body_add_flextable(doc_t1, ft)
doc_t1 <- body_add_fpar(doc_t1, fpar(ftext(
  paste0("Values are median (Q1, Q3) for continuous variables or n (%) for categorical variables; ",
         "percentages are column percentages within each phenotype group. Overall N = ",
         format(nrow(t1_dat), big.mark = ","), " participants in the 2011 baseline wave; ",
         "group sizes are shown in the column headers. BMI, body mass index; ADL, activities of daily living. ",
         "P values are from the Kruskal–Wallis rank sum test or Pearson chi-squared test (independent ",
         "participants within the 2011 wave). The long sleep + restless group is small and is shown for ",
         "description only."),
  fp_text(font.size = 8))))
print(doc_t1, target = file.path(dir_tables, "table1_baseline.docx"))

miss_vars <- c("possible_sarcopenia_B","low_grip","low_chair","sleep_hours","restless",
               "joint_phenotype_main","age","female","education","marital","hibpe","diabe",
               "hearte","stroke","cancre","lunge","arthre","adl4","smoke_ever","drink_ever",
               "cesd9","bmi","waist_cm")
miss_tab <- bind_rows(lapply(1:3, function(w) {
  d <- b60 %>% filter(wave == w)
  data.frame(wave = w, variable = miss_vars,
             n = nrow(d),
             n_missing = sapply(miss_vars, function(v) sum(is.na(d[[v]]))),
             pct_missing = round(100 * sapply(miss_vars, function(v) mean(is.na(d[[v]]))), 1))
}))
write.csv(miss_tab, file.path(dir_results, "tableS1_missingness.csv"), row.names = FALSE)

both <- b60 %>% filter(!is.na(possible_sarcopenia_B), !is.na(joint_phenotype_main))
both$included <- as.integer(paste(both$uid, both$wave) %in% paste(ms$uid, ms$wave))
cmp <- bind_rows(lapply(1:3, function(w) {
  d <- both %>% filter(wave == w)
  data.frame(
    wave = w,
    included_n = sum(d$included == 1), excluded_n = sum(d$included == 0),
    age_med_inc = median(d$age[d$included == 1], na.rm = TRUE),
    age_med_exc = median(d$age[d$included == 0], na.rm = TRUE),
    female_pct_inc = round(100 * mean(d$female[d$included == 1], na.rm = TRUE), 1),
    female_pct_exc = round(100 * mean(d$female[d$included == 0], na.rm = TRUE), 1),
    sarc_pct_inc = round(100 * mean(d$possible_sarcopenia_B[d$included == 1], na.rm = TRUE), 1),
    sarc_pct_exc = round(100 * mean(d$possible_sarcopenia_B[d$included == 0], na.rm = TRUE), 1),
    short_pct_inc = round(100 * mean(d$sleep_short[d$included == 1], na.rm = TRUE), 1),
    short_pct_exc = round(100 * mean(d$sleep_short[d$included == 0], na.rm = TRUE), 1),
    restless_pct_inc = round(100 * mean(d$restless_often[d$included == 1], na.rm = TRUE), 1),
    restless_pct_exc = round(100 * mean(d$restless_often[d$included == 0], na.rm = TRUE), 1)
  )
}))
write.csv(cmp, file.path(dir_results, "tableS1d_complete_vs_excluded.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_02_descriptive.txt"))
cat("=== 02 完成 ===\n"); print(prev); print(pheno_dist); print(cmp)
