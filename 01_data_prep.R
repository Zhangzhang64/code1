set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(haven)
})
options(stringsAsFactors = FALSE)

source("scripts/mc_trace.R")

proj <- "."
csv_main <- file.path(proj, "data/processed/charls_sarc_sleep_20261103/deliverables/data/charls_sarc_sleep_2011_2015.csv")
f_harm   <- file.path(proj, "data/aging_root/harmonized/H_CHARLS_D_Data.dta")
f_raw <- c(
  "1" = file.path(proj, "data/aging_root/CHARLS/2011charls/health_status_and_functioning.dta"),
  "2" = file.path(proj, "data/aging_root/CHARLS/2013charls/Health_Status_and_Functioning.dta"),
  "3" = file.path(proj, "data/aging_root/CHARLS/2015charls/Health_Status_and_Functioning.dta")
)
dir_analysis <- file.path(proj, "data/processed/charls_sarc_sleep_20261103/analysis")
dir_results  <- file.path(proj, "results/analysis")
dir.create(dir_analysis, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_results,  recursive = TRUE, showWarnings = FALSE)

df <- read.csv(csv_main, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
stopifnot(nrow(df) == 57417)
df <- mc_checkpoint(df, "纳入：交付主表 2011/2013/2015 全部行（全年龄）", id = "uid")

h <- read_dta(f_harm, col_select = any_of(c("ID",
      "r1smokev","r2smokev","r3smokev","r1drinkev","r2drinkev","r3drinkev",
      "r1cesd10","r2cesd10","r3cesd10")))
stopifnot(!anyDuplicated(h$ID))

tag_rows <- list()
for (v in c("r1smokev","r2smokev","r3smokev","r1drinkev","r2drinkev","r3drinkev",
            "r1cesd10","r2cesd10","r3cesd10")) {
  tg <- table(na_tag(h[[v]]))
  tag_rows[[v]] <- data.frame(
    variable = v,
    n_d = sum(tg[names(tg) == ".d"]), n_m = sum(tg[names(tg) == ".m"]),
    n_p = sum(tg[names(tg) == ".p"]), n_r = sum(tg[names(tg) == ".r"]),
    n_other = sum(tg[!names(tg) %in% c(".d",".m",".p",".r")]),
    n_plain_na = sum(is.na(h[[v]]) & is.na(na_tag(h[[v]])))
  )
}
tag_tab <- bind_rows(tag_rows)
write.csv(tag_tab, file.path(dir_results, "tableS1c_missing_tags.csv"), row.names = FALSE)
smoke_long <- bind_rows(lapply(1:3, function(w) {
  data.frame(
    uid         = paste0("CHARLS_", h$ID),
    wave        = w,
    smoke_ever  = as.numeric(zap_labels(h[[paste0("r", w, "smokev")]])),
    drink_ever  = as.numeric(zap_labels(h[[paste0("r", w, "drinkev")]]))
  )
}))
n0 <- nrow(df)
df <- left_join(df, smoke_long, by = c("uid", "wave"))
stopifnot(nrow(df) == n0)
df <- mc_checkpoint(df, "并入吸烟/饮酒（ever，harmonized r{w}smokev / r{w}drinkev）", id = "uid")

items <- sprintf("dc0%02d", 9:18)
items9 <- setdiff(items, "dc015")
cesd_list <- list()
cesd_check <- list()
for (w in c("1","2","3")) {
  d <- read_dta(f_raw[[w]], col_select = any_of(c("ID", items)))
  d <- d %>% mutate(across(all_of(items), ~ as.numeric(zap_labels(.))))

  d <- d %>% mutate(across(all_of(items),
        ~ if (cur_column() %in% c("dc013", "dc016")) 4 - .x else .x - 1))
  d$cesd10_constructed <- rowSums(d[, items])
  d$cesd9 <- rowSums(d[, items9])
  if (w == "1") {

    h_id <- read_dta(f_harm, col_select = any_of(c("ID", "ID_w1"))) %>%
      filter(!is.na(ID_w1))
    m <- merge(d[, c("ID", items, "cesd9","cesd10_constructed")],
               h_id[, c("ID","ID_w1")], by.x = "ID", by.y = "ID_w1", all.x = TRUE)
    m$uid <- paste0("CHARLS_", m$ID.y)
  } else {
    m <- d[, c("ID", items, "cesd9","cesd10_constructed")]
    m$uid <- paste0("CHARLS_", m$ID)
  }
  m$wave <- as.integer(w)

  wv <- paste0("r", w, "cesd10")
  hh <- h %>% select(ID, all_of(wv))
  m <- merge(m, hh, by.x = if (w == "1") "ID.y" else "ID", by.y = "ID", all.x = TRUE)
  ok <- !is.na(m$cesd10_constructed) & !is.na(m[[wv]])
  cesd_check[[w]] <- data.frame(
    wave = as.integer(w),
    n_raw = nrow(m),
    n_cesd10_complete = sum(!is.na(m$cesd10_constructed)),
    n_harmonized_nonmissing = sum(!is.na(m[[wv]])),
    n_both = sum(ok),
    pearson_r = if (sum(ok) > 2) round(cor(m$cesd10_constructed[ok], m[[wv]][ok]), 6) else NA_real_,
    max_abs_diff = if (any(ok)) max(abs(m$cesd10_constructed[ok] - m[[wv]][ok])) else NA_real_,
    mean_diff = if (any(ok)) round(mean(m$cesd10_constructed[ok] - m[[wv]][ok]), 6) else NA_real_,
    cesd9_nonmissing = sum(!is.na(m$cesd9)),
    cesd9_min = min(m$cesd9, na.rm = TRUE),
    cesd9_max = max(m$cesd9, na.rm = TRUE)
  )
  cesd_list[[w]] <- m[, c("uid","wave","cesd9", items)]
}
cesd_long <- bind_rows(cesd_list) %>%
  filter(!is.na(uid)) %>%
  filter(!duplicated(paste(uid, wave)))
cesd_long <- mc_checkpoint(cesd_long, "旁表：CES-D 条目逐人逐波（dc009–dc018，0–3 计分）", id = "uid", side = TRUE)
cesd_long <- cesd_long[, c("uid","wave","cesd9")]
cesd_check <- bind_rows(cesd_check)
write.csv(cesd_check, file.path(dir_results, "tableS1b_cesd_check.csv"), row.names = FALSE)
if (any(abs(cesd_check$mean_diff) > 1e-8) || any(cesd_check$pearson_r < 0.999999)) {
  stop("CES-D 对拍失败：10 条 0–3 总分与 harmonized r{w}cesd10 不一致，停止并按方案核查码本")
}
n0 <- nrow(df)
df <- left_join(df, cesd_long, by = c("uid", "wave"))
stopifnot(nrow(df) == n0)
df <- mc_checkpoint(df, "并入 CES-D-9（敏感性协变量，dc009–dc018 剔除 dc015）", id = "uid")

df <- df %>% mutate(
  grip_kg        = ifelse(!is.na(grip_kg)        & grip_kg == 0,        NA_real_, grip_kg),
  chair5_sec     = ifelse(!is.na(chair5_sec)     & chair5_sec <= 1,     NA_real_, chair5_sec),
  walk_speed_mps = ifelse(!is.na(walk_speed_mps) & walk_speed_mps > 3,  NA_real_, walk_speed_mps),
  bmi            = ifelse(!is.na(bmi)            & (bmi > 60 | bmi < 12), NA_real_, bmi),
  height_m       = ifelse(!is.na(height_m)       & height_m < 1.2,      NA_real_, height_m),
  waist_cm       = ifelse(!is.na(waist_cm)       & waist_cm < 20,       NA_real_, waist_cm)
)
df <- mc_checkpoint(df, "极端值按预设规则置缺失（握力=0、起坐<=1s、步速>3m/s、BMI>60或<12、身高<1.2m、腰围<20cm）", id = "uid")

any_pos <- function(...) {
  m <- cbind(...)
  ifelse(rowSums(m == 1, na.rm = TRUE) > 0, 1L,
         ifelse(rowSums(!is.na(m)) == 0, NA_integer_, 0L))
}

df <- df %>% mutate(
  low_grip = case_when(
    is.na(grip_kg) ~ NA_integer_,
    female == 1 & grip_kg < 18 ~ 1L,
    female == 0 & grip_kg < 28 ~ 1L,
    TRUE ~ 0L),
  low_chair = case_when(
    is.na(chair5_sec) ~ NA_integer_,
    chair5_sec >= 12 ~ 1L,
    TRUE ~ 0L),
  low_walk_1 = case_when(
    is.na(walk_speed_mps) ~ NA_integer_,
    walk_speed_mps < 1.0 ~ 1L,
    TRUE ~ 0L),
  low_walk_08 = case_when(
    is.na(walk_speed_mps) ~ NA_integer_,
    walk_speed_mps < 0.8 ~ 1L,
    TRUE ~ 0L)
)
df$possible_sarcopenia_B <- any_pos(df$low_grip, df$low_chair)
df$possible_sarcopenia_A <- any_pos(df$low_grip, df$low_chair, df$low_walk_1)
df$possible_sarcopenia_F <- any_pos(df$low_grip, df$low_chair, df$low_walk_08)
df$possible_sarcopenia_C <- df$low_grip
df$B_complete <- as.integer(!is.na(df$low_grip) & !is.na(df$low_chair))

df <- df %>% mutate(
  sleep_short    = ifelse(is.na(sleep_hours), NA_integer_, as.integer(sleep_hours < 6)),
  sleep_long     = ifelse(is.na(sleep_hours), NA_integer_, as.integer(sleep_hours > 8)),
  restless_often = ifelse(is.na(restless),    NA_integer_, as.integer(restless >= 3)),
  edu3 = case_when(is.na(education) ~ NA_character_,
                   education %in% 1:4 ~ "Primary or below",
                   education == 5     ~ "Middle school",
                   education %in% 6:10 ~ "High school or above"),
  married = case_when(is.na(marital) ~ NA_integer_,
                      marital %in% c(1,3) ~ 1L,
                      TRUE ~ 0L)
)
df$edu3 <- factor(df$edu3, levels = c("Primary or below","Middle school","High school or above"))

df <- df %>% mutate(
  joint_phenotype = case_when(
    is.na(sleep_short) | is.na(restless_often) ~ NA_character_,
    sleep_short == 0 & sleep_long == 0 & restless_often == 0 ~ "Reference",
    sleep_short == 1 & restless_often == 0 ~ "Short only",
    sleep_short == 1 & restless_often == 1 ~ "Short+restless",
    sleep_long  == 1 & restless_often == 0 ~ "Long only",
    sleep_long  == 1 & restless_often == 1 ~ "Long+restless",
    sleep_short == 0 & sleep_long == 0 & restless_often == 1 ~ "Restless only",
    TRUE ~ NA_character_),
  joint_phenotype_main = case_when(
    is.na(sleep_short) | is.na(restless_often) ~ NA_character_,
    sleep_short == 0 & sleep_long == 0 & restless_often == 0 ~ "Reference",
    sleep_short == 1 & restless_often == 0 ~ "Short only",
    sleep_short == 1 & restless_often == 1 ~ "Short+restless",
    sleep_long  == 1 ~ "Long",
    sleep_short == 0 & sleep_long == 0 & restless_often == 1 ~ "Restless only",
    TRUE ~ NA_character_)
)
df$joint_phenotype <- factor(df$joint_phenotype,
  levels = c("Reference","Short only","Restless only","Short+restless","Long only","Long+restless"))
df$joint_phenotype_main <- factor(df$joint_phenotype_main,
  levels = c("Reference","Short only","Restless only","Short+restless","Long"))

df$age60 <- as.integer(!is.na(df$age) & df$age >= 60)
df <- df %>% mutate(wave = as.integer(wave))

df <- mc_checkpoint(df, "纳入：派生分析变量（B/C/A/F 口径、联合表型、协变量重编码）", id = "uid")

covs_main <- c("age","female","education","marital","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")
d60 <- df %>% filter(age60 == 1)
flow <- list()
for (w in 1:3) {
  dw <- d60 %>% filter(wave == w)
  n_all  <- nrow(dw)
  n_B    <- sum(!is.na(dw$possible_sarcopenia_B))
  n_phen <- sum(!is.na(dw$joint_phenotype_main))
  n_both <- sum(!is.na(dw$possible_sarcopenia_B) & !is.na(dw$joint_phenotype_main))
  dbb <- dw %>% filter(!is.na(possible_sarcopenia_B), !is.na(joint_phenotype_main))
  n_cov <- sum(complete.cases(dbb[, covs_main]))
  flow[[length(flow)+1]] <- data.frame(
    wave = w, step = c("age_ge60","B_measurable","phenotype_measurable","both_measurable","complete_main_covariates"),
    n = c(n_all, n_B, n_phen, n_both, n_cov),
    denominator = c(NA, n_all, n_all, n_all, n_both)
  )
}
flow <- bind_rows(flow) %>%
  group_by(wave) %>%
  mutate(pct = round(100 * n / denominator, 1)) %>% ungroup()

sum_both <- sum(flow$n[flow$step == "both_measurable"])
sum_cov  <- sum(flow$n[flow$step == "complete_main_covariates"])
global_retention <- round(100 * sum_cov / sum_both, 1)
wave_min_below4k <- paste(flow$wave[flow$step == "complete_main_covariates" & flow$n < 4000], collapse = ",")
switch_rule <- if (global_retention < 85) {
  "Global retention <85%: multiple imputation for all waves (complete-case sensitivity)"
} else if (nzchar(wave_min_below4k)) {
  paste0("Global retention >=85% but wave(s) ", wave_min_below4k, " <4,000: MI for those wave(s) only")
} else {
  "Global retention >=85% and all waves >=4,000: complete-case main analysis; MI as sensitivity"
}

d_both <- d60 %>% filter(!is.na(possible_sarcopenia_B), !is.na(joint_phenotype_main))
persons_any <- n_distinct(d_both$uid)
nwaves <- d_both %>% count(uid, name = "k")
n3 <- sum(nwaves$k == 3)
d3 <- d_both %>% filter(uid %in% nwaves$uid[nwaves$k == 3])
d3_ok <- d3 %>% group_by(uid) %>%
  summarise(ok = all(stats::complete.cases(pick(all_of(covs_main)))), .groups = "drop")
n3_cov <- sum(d3_ok$ok)
d_cov <- d_both[stats::complete.cases(d_both[, covs_main]), ]
gee_personwave <- nrow(d_cov)
gee_persons <- n_distinct(d_cov$uid)

extra <- data.frame(
  wave = NA_integer_,
  step = c("persons_any_wave_both","persons_3waves","persons_3waves_cov_complete",
           "gee_person_wave_union","gee_unique_persons","global_retention_pct",
           "wave_below_4000","switch_rule"),
  n = c(persons_any, n3, n3_cov, gee_personwave, gee_persons, NA, NA, NA),
  denominator = c(NA, persons_any, n3, NA, NA, sum_both, NA, NA),
  pct = c(NA, round(100*n3/persons_any,1), round(100*n3_cov/n3,1), NA, NA,
          global_retention, NA, NA),
  note = c("≥60 岁，任一波 B+联合表型双可判的唯一个体",
           "三波 B+联合表型均可判", "三波齐全且三波主分析协变量完整",
           "任一波双可判且该波主分析协变量完整的 person-wave 并集",
           "上述并集的唯一个体数", "三波完整病例合计 / 三波双可判合计",
           if (nzchar(wave_min_below4k)) paste0("波次 ", wave_min_below4k) else "无",
           switch_rule)
)
flow_out <- bind_rows(
  flow %>% mutate(note = "", .before = 1) %>% select(wave, step, n, denominator, pct, note),
  extra
)
write.csv(flow_out, file.path(dir_results, "tableS1_sample_flow.csv"), row.names = FALSE, fileEncoding = "UTF-8")

keep_cols <- c("uid","wave","year","age","female","education","marital","edu3","married",
  "hibpe","diabe","hearte","stroke","cancre","lunge","arthre","adl4",
  "smoke_ever","drink_ever","cesd9","grip_kg","chair5_sec","walk_speed_mps",
  "height_m","weight_kg","bmi","waist_cm","sleep_hours","restless",
  "low_grip","low_chair","low_walk_1","low_walk_08",
  "possible_sarcopenia_B","possible_sarcopenia_A","possible_sarcopenia_C","possible_sarcopenia_F",
  "B_complete","sleep_short","sleep_long","restless_often",
  "joint_phenotype","joint_phenotype_main","age60")
analysis_base <- df %>% select(all_of(keep_cols))
saveRDS(analysis_base, file.path(dir_analysis, "analysis_base.rds"))

main_sample <- d_cov
saveRDS(main_sample, file.path(dir_analysis, "main_sample.rds"))
main_sample <- mc_checkpoint(main_sample, "纳入：主分析完整病例样本（≥60，B+联合表型双可判，主协变量完整）", id = "uid")

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_01_data_prep.txt"))

cat("\n=== S1 完成 ===\n")
print(flow_out)
cat("\nGlobal retention:", global_retention, "% | switch:", switch_rule, "\n")
cat("GEE person-wave:", gee_personwave, " unique persons:", gee_persons, "\n")
