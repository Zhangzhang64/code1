set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(geepack); library(sandwich); library(lmtest)
  library(haven); library(mice); library(EValue)
})
options(stringsAsFactors = FALSE)
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"
ms <- readRDS(file.path(dir_analysis, "main_sample.rds"))
ms <- mc_checkpoint(ms, "纳入：敏感性分析读入主分析完整病例（与上游一致）", id = "uid")
base_all <- readRDS(file.path(dir_analysis, "analysis_base.rds"))
base_all <- mc_checkpoint(base_all, "旁表：全分析数据（用于 A/F 与极端值敏感性样本）", id = "uid", side = TRUE)

covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")
sec <- c("Short only","Restless only","Long")

prep <- function(d, expo = "joint_phenotype_main", covs = covs_full) {
  d <- d %>% mutate(
    edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
    .expo = factor(.data[[expo]]),
    uid_int = as.integer(factor(uid))
  ) %>% arrange(uid, wave)
  d <- d[complete.cases(d[, c(".expo", "y", covs)]), ]
  d
}

run_models <- function(d, expo = "joint_phenotype_main", covs = covs_full,
                       label, outcome_label = "Possible sarcopenia (B, modified)") {
  d <- d %>% mutate(y = as.integer(y))
  d <- prep(d, expo, covs)
  out <- list()
  for (w in 1:3) {
    dw <- d %>% filter(wave == w)
    if (nrow(dw) < 50) next
    fit <- glm(as.formula(paste("y ~ .expo +", paste(covs, collapse = " + "))),
               data = dw, family = quasipoisson(link = "log"))
    ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC1"))
    ex <- grep("^\\.expo", rownames(ct), value = TRUE)
    out[[paste0("w", w)]] <- data.frame(
      sensitivity = label, outcome = outcome_label, wave = paste0("Wave ", w),
      contrast = sub("^\\.expo", "", ex), n = nrow(dw), events = sum(dw$y),
      aPR = exp(ct[ex, 1]), ci_lo = exp(ct[ex, 1] - 1.96 * ct[ex, 2]),
      ci_hi = exp(ct[ex, 1] + 1.96 * ct[ex, 2]), p = ct[ex, 4], row.names = NULL)
  }
  fitg <- geeglm(as.formula(paste("y ~ .expo + factor(wave) +", paste(covs, collapse = " + "))),
                 data = d, id = uid_int, waves = wave, family = poisson(link = "log"),
                 corstr = "exchangeable", std.err = "san.se")
  s <- summary(fitg)$coefficients
  ex <- grep("^\\.expo", rownames(s), value = TRUE)
  out[["gee"]] <- data.frame(
    sensitivity = label, outcome = outcome_label, wave = "Pooled (GEE)",
    contrast = sub("^\\.expo", "", ex), n = nrow(d), events = sum(d$y),
    aPR = exp(s[ex, 1]), ci_lo = exp(s[ex, 1] - 1.96 * s[ex, 2]),
    ci_hi = exp(s[ex, 1] + 1.96 * s[ex, 2]), p = s[ex, 4], row.names = NULL)
  bind_rows(out)
}

for (def in list(list(var = "possible_sarcopenia_A", lab = "S1: A definition (grip, chair, or gait <1.0 m/s, 2.5 m)"),
                 list(var = "possible_sarcopenia_F", lab = "S3: F definition (grip, chair, or gait <0.8 m/s) — supplementary descriptive"))) {
  d <- base_all %>% filter(age60 == 1, !is.na(.data[[def$var]]), !is.na(joint_phenotype_main)) %>%
    mutate(y = .data[[def$var]])
  d <- mc_checkpoint(d, paste0("纳入：", def$lab, " 可判且主协变量完整"), id = "uid")
  assign(paste0("res_", def$var), run_models(d, label = def$lab,
    outcome_label = ifelse(def$var == "possible_sarcopenia_A", "Possible sarcopenia (A)", "Possible sarcopenia (F)")))
}
defs <- bind_rows(res_possible_sarcopenia_A, res_possible_sarcopenia_F) %>%
  mutate(note = ifelse(grepl("^S3", sensitivity), "supplementary description only; not in formal sensitivity set", ""))
write.csv(defs, file.path(dir_results, "tableS4_definitions.csv"), row.names = FALSE)

d5 <- ms %>% filter(!is.na(cesd9)) %>% mutate(y = possible_sarcopenia_B)
d5 <- mc_checkpoint(d5, "纳入：S5 CES-D-9 敏感性样本（主样本中 CES-D-9 非缺失）", id = "uid")
s5 <- run_models(d5, label = "S5: additionally adjusted for CES-D-9 (dc009-dc018 excluding dc015)",
                 covs = c(covs_full, "cesd9"))
write.csv(s5, file.path(dir_results, "tableS6_cesd9.csv"), row.names = FALSE)

d6 <- ms %>% mutate(y = possible_sarcopenia_B)
s6 <- run_models(d6, label = "S6: without adjustment for ADL", covs = setdiff(covs_full, "adl4"))
write.csv(s6, file.path(dir_results, "tableS7_adl.csv"), row.names = FALSE)

raw <- read.csv("data/processed/charls_sarc_sleep_20261103/deliverables/data/charls_sarc_sleep_2011_2015.csv",
                stringsAsFactors = FALSE, fileEncoding = "UTF-8")
raw <- raw %>% select(uid, wave, grip_raw = grip_kg, chair_raw = chair5_sec, female)
raw <- raw %>% mutate(
  low_grip_raw = case_when(is.na(grip_raw) ~ NA_integer_,
    female == 1 & grip_raw < 18 ~ 1L, female == 0 & grip_raw < 28 ~ 1L, TRUE ~ 0L),
  low_chair_raw = case_when(is.na(chair_raw) ~ NA_integer_,
    chair_raw >= 12 ~ 1L, TRUE ~ 0L))
any_pos <- function(...) {
  m <- cbind(...)
  ifelse(rowSums(m == 1, na.rm = TRUE) > 0, 1L,
         ifelse(rowSums(!is.na(m)) == 0, NA_integer_, 0L))
}
raw$y_raw <- any_pos(raw$low_grip_raw, raw$low_chair_raw)
d7 <- base_all %>% select(-any_of("y")) %>% left_join(raw %>% select(uid, wave, y = y_raw),
  by = c("uid", "wave")) %>%
  filter(age60 == 1, !is.na(y), !is.na(joint_phenotype_main))
d7 <- mc_checkpoint(d7, "纳入：S7 极端值清理前样本（用原始握力/起坐派生 B 口径）", id = "uid")
s7 <- run_models(d7, label = "S7: before extreme-value cleaning (raw grip and chair values)",
                 outcome_label = "Possible sarcopenia (B, raw values)")
write.csv(s7, file.path(dir_results, "tableS8_extreme.csv"), row.names = FALSE)

d8 <- ms %>% mutate(joint_phenotype = factor(joint_phenotype,
  levels = c("Reference","Short only","Restless only","Short+restless","Long only","Long+restless")),
  y = possible_sarcopenia_B)
s8_split <- run_models(d8, expo = "joint_phenotype",
  label = "S8a: six-category model (Long+restless listed separately)")
d8_ex <- d8 %>% filter(joint_phenotype != "Long+restless") %>%
  mutate(joint_phenotype = droplevels(joint_phenotype))
s8_ex <- run_models(d8_ex, expo = "joint_phenotype",
  label = "S8b: excluding Long+restless")
s8 <- bind_rows(s8_split, s8_ex)
write.csv(s8, file.path(dir_results, "tableS3_long_restless.csv"), row.names = FALSE)

d10 <- ms %>% mutate(
  sleep_short_alt = as.integer(sleep_hours <= 6),
  sleep_long_alt  = as.integer(sleep_hours >= 8),
  restless_alt    = as.integer(restless >= 2),
  expo_alt = case_when(
    sleep_short_alt == 0 & sleep_long_alt == 0 & restless_alt == 0 ~ "Reference",
    sleep_short_alt == 1 & restless_alt == 0 ~ "Short only",
    sleep_short_alt == 0 & sleep_long_alt == 0 & restless_alt == 1 ~ "Restless only",
    sleep_short_alt == 1 & restless_alt == 1 ~ "Short+restless",
    sleep_long_alt == 1 ~ "Long",
    TRUE ~ NA_character_),
  expo_alt = factor(expo_alt, levels = c("Reference","Short only","Restless only","Short+restless","Long")),
  y = possible_sarcopenia_B)
d10 <- mc_checkpoint(d10, "纳入：S10 替代切点样本（主分析样本，暴露重新分类）", id = "uid")
s10 <- run_models(d10, expo = "expo_alt",
  label = "S10: alternative cutpoints (short <=6 h, long >=8 h, restless >=2)")
write.csv(s10, file.path(dir_results, "tableS9_alt_cutpoints.csv"), row.names = FALSE)

h <- read_dta("data/aging_root/harmonized/H_CHARLS_D_Data.dta",
  col_select = any_of(c("ID", "r1smoken","r2smoken","r3smoken",
                        "r1drinkn_c","r2drinkn_c","r3drinkn_c",
                        "r1smokev","r2smokev","r3smokev",
                        "r1drinkev","r2drinkev","r3drinkev")))
cur <- bind_rows(lapply(1:3, function(w) {
  data.frame(uid = paste0("CHARLS_", h$ID), wave = w,
    smoken = as.numeric(zap_labels(h[[paste0("r", w, "smoken")]])),
    drinkn = as.numeric(zap_labels(h[[paste0("r", w, "drinkn_c")]])),
    smokev = as.numeric(zap_labels(h[[paste0("r", w, "smokev")]])),
    drinkev = as.numeric(zap_labels(h[[paste0("r", w, "drinkev")]])))
})) %>%
  mutate(
    smoke_current = case_when(smoken == 1 ~ 1L, smoken == 0 ~ 0L, smokev == 0 ~ 0L, TRUE ~ NA_integer_),
    drink_current = case_when(drinkn >= 1 ~ 1L, drinkn == 0 ~ 0L, drinkev == 0 ~ 0L, TRUE ~ NA_integer_)
  )
d11 <- ms %>% select(-any_of(c("smoke_current","drink_current"))) %>%
  left_join(cur %>% select(uid, wave, smoke_current, drink_current), by = c("uid","wave")) %>%
  filter(!is.na(smoke_current), !is.na(drink_current)) %>% mutate(y = possible_sarcopenia_B)
d11 <- mc_checkpoint(d11, "纳入：S11 current 吸烟/饮酒完整者", id = "uid")
covs_cur <- c(setdiff(covs_full, c("smoke_ever","drink_ever")), "smoke_current","drink_current")
s11 <- run_models(d11, label = "S11: current smoking/drinking instead of ever", covs = covs_cur)
write.csv(s11, file.path(dir_results, "tableS11_current.csv"), row.names = FALSE)

first_wave <- base_all %>% group_by(uid) %>% summarise(first_wave = min(wave), .groups = "drop")
d12 <- ms %>% left_join(first_wave, by = "uid") %>%
  filter(first_wave != 3) %>% mutate(y = possible_sarcopenia_B)
d12 <- mc_checkpoint(d12, "排除：S12 排除 2015 新样本（无 2011/2013 本人问卷）", id = "uid")
s12 <- run_models(d12, label = "S12: excluding 2015 new sample (no 2011/2013 interview)")
write.csv(s12, file.path(dir_results, "tableS12_exclude2015new.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_08_sensitivity.txt"))
cat("=== 08 完成 ===\n"); print(defs); print(s5); print(s6); print(s7); print(s8)
print(s10); print(s11); print(s12)
