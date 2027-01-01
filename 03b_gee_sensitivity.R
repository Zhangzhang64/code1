set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(geepack)
})
options(stringsAsFactors = FALSE)
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"
ms <- readRDS(file.path(dir_analysis, "main_sample.rds"))
ms <- mc_checkpoint(ms, "纳入：GEE 敏感性分析读入主分析完整病例（与上游一致）", id = "uid")
ms <- ms %>% mutate(
  edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
  joint_phenotype_main = factor(joint_phenotype_main,
    levels = c("Reference","Short only","Restless only","Short+restless","Long")),
  y = as.integer(possible_sarcopenia_B),
  uid_int = as.integer(factor(uid))
) %>% arrange(uid, wave)
covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")
rhs <- paste(c("joint_phenotype_main", "factor(wave)", covs_full), collapse = " + ")

extract_gee <- function(fit, sample_label, n, events) {
  s <- summary(fit)$coefficients
  ex <- grep("^joint_phenotype_main", rownames(s), value = TRUE)
  data.frame(sample = sample_label, n = n, events = events,
             contrast = sub("^joint_phenotype_main", "", ex),
             aPR = exp(s[ex, 1]), ci_lo = exp(s[ex, 1] - 1.96 * s[ex, 2]),
             ci_hi = exp(s[ex, 1] + 1.96 * s[ex, 2]), p = s[ex, 4], row.names = NULL)
}

k <- ms %>% count(uid, name = "k")
ids3 <- k$uid[k$k == 3]
ms3 <- ms %>% filter(uid %in% ids3)
ms3 <- mc_checkpoint(ms3, "纳入：GEE 三波齐全敏感性样本（三波均有观测且主协变量完整）", id = "uid")
cat("Three-wave balanced: persons =", n_distinct(ms3$uid), "; person-waves =", nrow(ms3), "\n")
fit3 <- geeglm(as.formula(paste("y ~", rhs)), data = ms3, id = uid_int, waves = wave,
               family = poisson(link = "log"), corstr = "exchangeable", std.err = "san.se")
tab3 <- extract_gee(fit3, "Three-wave complete (balanced)", nrow(ms3), sum(ms3$y))
write.csv(tab3, file.path(dir_results, "tableS16_gee_three_wave.csv"), row.names = FALSE)

cor_rows <- list()
for (cs in c("exchangeable", "independence", "ar1")) {
  fit <- try(geeglm(as.formula(paste("y ~", rhs)), data = ms, id = uid_int, waves = wave,
                    family = poisson(link = "log"), corstr = cs, std.err = "san.se"), silent = TRUE)
  if (inherits(fit, "try-error")) {
    cor_rows[[cs]] <- data.frame(correlation = cs, contrast = NA, aPR = NA,
                                 ci_lo = NA, ci_hi = NA, p = NA, n = nrow(ms),
                                 note = "model failed to converge")
  } else {
    r <- extract_gee(fit, cs, nrow(ms), sum(ms$y))
    r$correlation <- cs; r$sample <- NULL; r$note <- NA_character_
    cor_rows[[cs]] <- r
  }
}
cor_tab <- bind_rows(cor_rows) %>% select(correlation, contrast, n, aPR, ci_lo, ci_hi, p, note)
write.csv(cor_tab, file.path(dir_results, "table2m_gee_corstr.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_03b_gee.txt"))
cat("=== 03b 完成 ===\n"); print(tab3); print(cor_tab)
