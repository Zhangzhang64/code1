set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(geepack); library(sandwich); library(lmtest)
})
options(stringsAsFactors = FALSE)
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"
b <- readRDS(file.path(dir_analysis, "main_sample.rds"))
b <- mc_checkpoint(b, "纳入：组分结局分析读入主分析完整病例（与上游一致）", id = "uid")

covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")
sec <- c("Short only","Restless only","Long")

prep <- function(d, outcome) {
  d <- d %>% filter(age60 == 1, !is.na(.data[[outcome]]), !is.na(joint_phenotype_main)) %>%
    mutate(edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
           joint_phenotype_main = factor(joint_phenotype_main,
             levels = c("Reference","Short only","Restless only","Short+restless","Long")),
           y = as.integer(.data[[outcome]]))
  d <- d[complete.cases(d[, covs_full]), ]
  d %>% mutate(uid_int = as.integer(factor(uid))) %>% arrange(uid, wave)
}

run_wave <- function(d, outcome_label) {
  out <- list()
  for (w in 1:3) {
    dw <- d %>% filter(wave == w)
    fit <- glm(as.formula(paste("y ~ joint_phenotype_main +", paste(covs_full, collapse=" + "))),
               data = dw, family = quasipoisson(link = "log"))
    ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC1"))
    ex <- grep("^joint_phenotype_main", rownames(ct), value = TRUE)
    out[[as.character(w)]] <- data.frame(
      outcome = outcome_label, wave = paste0("Wave ", w),
      contrast = sub("^joint_phenotype_main", "", ex),
      n = nrow(dw), events = sum(dw$y),
      aPR = exp(ct[ex, 1]), ci_lo = exp(ct[ex, 1] - 1.96 * ct[ex, 2]),
      ci_hi = exp(ct[ex, 1] + 1.96 * ct[ex, 2]), p = ct[ex, 4],
      row.names = NULL
    )
  }
  bind_rows(out)
}

run_gee <- function(d, outcome_label) {
  fit <- geeglm(as.formula(paste("y ~ joint_phenotype_main + factor(wave) +",
                                 paste(covs_full, collapse = " + "))),
                data = d, id = uid_int, waves = wave, family = poisson(link = "log"),
                corstr = "exchangeable", std.err = "san.se")
  s <- summary(fit)$coefficients
  ex <- grep("^joint_phenotype_main", rownames(s), value = TRUE)
  data.frame(
    outcome = outcome_label, wave = "Pooled (GEE)",
    contrast = sub("^joint_phenotype_main", "", ex),
    n = nrow(d), events = sum(d$y),
    aPR = exp(s[ex, 1]), ci_lo = exp(s[ex, 1] - 1.96 * s[ex, 2]),
    ci_hi = exp(s[ex, 1] + 1.96 * s[ex, 2]), p = s[ex, 4],
    row.names = NULL
  )
}

comp_defs <- list(list(var = "low_grip", label = "Low grip strength (C definition)"),
                  list(var = "low_chair", label = "Slow 5-time chair stand"))
comp_list <- list()
for (cd in comp_defs) {
  d <- prep(b, cd$var)
  d <- mc_checkpoint(d, paste0("纳入：", cd$label, " 可判且主协变量完整"), id = "uid")
  comp_list[[cd$var]] <- bind_rows(run_wave(d, cd$label), run_gee(d, cd$label))
}
comp <- bind_rows(comp_list)

comp <- comp %>% group_by(outcome, wave) %>%
  group_modify(function(d, key) {
    d$p_holm <- NA_real_
    ii <- d$contrast %in% sec
    d$p_holm[ii] <- p.adjust(d$p[ii], method = "holm")
    d
  }) %>% ungroup()
write.csv(comp, file.path(dir_results, "table3_components_full.csv"), row.names = FALSE)

comp_primary <- comp %>% filter(contrast == "Short+restless") %>%
  group_by(wave) %>% mutate(p_BH = p.adjust(p, method = "BH")) %>% ungroup()
write.csv(comp_primary %>% select(-p_holm), file.path(dir_results, "table3_components.csv"), row.names = FALSE)
write.csv(comp_primary %>% select(outcome, wave, n, events, aPR, ci_lo, ci_hi, p),
          file.path(dir_results, "fig3a_components.csv"), row.names = FALSE)

d_bc <- b %>% filter(B_complete == 1, age60 == 1, !is.na(possible_sarcopenia_B),
                     !is.na(joint_phenotype_main)) %>%
  mutate(edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
         joint_phenotype_main = factor(joint_phenotype_main,
           levels = c("Reference","Short only","Restless only","Short+restless","Long")),
         y = as.integer(possible_sarcopenia_B))
d_bc <- d_bc[complete.cases(d_bc[, covs_full]), ]
d_bc <- d_bc %>% mutate(uid_int = as.integer(factor(uid))) %>% arrange(uid, wave)
d_bc <- mc_checkpoint(d_bc, "纳入：B_complete 敏感性样本（握力与起坐均测，主协变量完整）", id = "uid")
bc <- bind_rows(run_wave(d_bc, "Possible sarcopenia (B, both components measured)"),
                run_gee(d_bc, "Possible sarcopenia (B, both components measured)"))
write.csv(bc, file.path(dir_results, "table3_components_bcomplete.csv"), row.names = FALSE)

cont_defs <- list(list(var = "grip_kg", label = "Grip strength (kg)"),
                  list(var = "chair5_sec", label = "5-time chair stand (s)"))
cont_list <- list()
for (cd in cont_defs) {
  d <- b %>% filter(age60 == 1, !is.na(.data[[cd$var]]), !is.na(joint_phenotype_main)) %>%
    mutate(edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
           joint_phenotype_main = factor(joint_phenotype_main,
             levels = c("Reference","Short only","Restless only","Short+restless","Long")),
           y = as.numeric(.data[[cd$var]]))
  d <- d[complete.cases(d[, covs_full]), ]
  d <- d %>% mutate(uid_int = as.integer(factor(uid))) %>% arrange(uid, wave)
  d <- mc_checkpoint(d, paste0("纳入：连续 ", cd$label, " 可测且主协变量完整"), id = "uid")
  fit <- geeglm(as.formula(paste("y ~ joint_phenotype_main + factor(wave) +",
                                 paste(covs_full, collapse = " + "))),
                data = d, id = uid_int, waves = wave, family = gaussian(link = "identity"),
                corstr = "exchangeable", std.err = "san.se")
  s <- summary(fit)$coefficients
  ex <- grep("^joint_phenotype_main", rownames(s), value = TRUE)
  cont_list[[cd$var]] <- data.frame(
    outcome = cd$label, wave = "Pooled (GEE)", contrast = sub("^joint_phenotype_main", "", ex),
    n = nrow(d), beta = s[ex, 1], ci_lo = s[ex, 1] - 1.96 * s[ex, 2],
    ci_hi = s[ex, 1] + 1.96 * s[ex, 2], p = s[ex, 4], row.names = NULL
  )
}
cont <- bind_rows(cont_list)
write.csv(cont, file.path(dir_results, "table3_components_continuous.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_06_components.txt"))
cat("=== 06 完成 ===\n"); print(comp_primary); print(bc); print(cont)
