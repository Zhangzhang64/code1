set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(nnet)
})
options(stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"))
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"
base_all <- readRDS(file.path(dir_analysis, "analysis_base.rds"))
covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")

ms <- base_all %>% filter(age60 == 1, !is.na(possible_sarcopenia_B),
                          !is.na(joint_phenotype_main)) %>%
  mutate(edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
         joint_phenotype_main = factor(joint_phenotype_main,
           levels = c("Reference","Short only","Restless only","Short+restless","Long")))
ms <- ms[complete.cases(ms[, covs_full]), ]
ms <- mc_checkpoint(ms, "纳入：纵向分析读入主分析完整病例（与上游一致）", id = "uid")

side <- base_all %>% filter(age60 == 1, wave %in% c(2, 3)) %>%
  select(uid, wave, b = possible_sarcopenia_B, pheno = joint_phenotype_main)
side <- mc_checkpoint(side, "旁表：2013/2015 B 与联合表型状态（并回纵向主表）", id = "uid", side = TRUE)

w1 <- ms %>% filter(wave == 1) %>% select(uid, b1 = possible_sarcopenia_B,
  joint_phenotype_main, all_of(covs_full))
w2 <- side %>% filter(wave == 2) %>% select(uid, b2 = b, p2 = pheno)
w3 <- side %>% filter(wave == 3) %>% select(uid, b3 = b, p3 = pheno)

n3 <- w1 %>% inner_join(w2, by = "uid") %>% inner_join(w3, by = "uid") %>%
  filter(!is.na(b2), !is.na(p2), !is.na(b3), !is.na(p3)) %>% nrow()
cat("三波齐全者（基线在主样本内）:", n3, "\n")

wide <- w1 %>% inner_join(w2, by = "uid") %>% inner_join(w3, by = "uid") %>%
  filter(!is.na(b2), !is.na(p2), !is.na(b3), !is.na(p3)) %>%
  mutate(
    status = case_when(
      b1 == 0 & b2 == 0 & b3 == 0 ~ "Stable negative",
      b1 == 0 & (b2 == 1 | b3 == 1) ~ "Incident",
      b1 == 1 & (b2 == 0 | b3 == 0) ~ "Reversal",
      b1 == 1 & b2 == 1 & b3 == 1 ~ "Stable positive",
      TRUE ~ NA_character_),
    status = factor(status, levels = c("Stable negative","Incident","Reversal","Stable positive"))
  )
wide <- wide[complete.cases(wide[, c("status", "joint_phenotype_main", covs_full)]), ]
wide <- mc_checkpoint(wide, "排除：非三波齐全或基线主协变量不完整（仅纵向分析）", id = "uid")
cat("纵向主分析样本 n =", nrow(wide), "\n")
print(table(wide$status))
print(table(wide$joint_phenotype_main))

counts <- wide %>% count(status, name = "n") %>%
  mutate(pct = round(100 * n / sum(n), 1))
write.csv(counts, file.path(dir_results, "table4_transition_counts.csv"), row.names = FALSE)

cross <- wide %>% count(joint_phenotype_main, status, name = "n") %>%
  group_by(joint_phenotype_main) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
write.csv(cross, file.path(dir_results, "table4_cross_status.csv"), row.names = FALSE)

rhs <- paste(c("joint_phenotype_main", covs_full), collapse = " + ")
fit <- multinom(as.formula(paste("status ~", rhs)), data = wide, maxit = 1000, trace = FALSE)
cat("multinom converged:", fit$convergence, "\n")
s <- summary(fit)
cf <- s$coefficients; se <- s$standard.errors
if (is.null(dim(cf))) { cf <- matrix(cf, nrow = 1); }
z <- cf / se
pv <- 2 * pnorm(-abs(z))

rrr_rows <- list()
for (oc in levels(wide$status)[-1]) {
  for (tr in grep("^joint_phenotype_main", colnames(cf), value = TRUE)) {
    rrr_rows[[paste(oc, tr)]] <- data.frame(
      outcome = oc,
      contrast = sub("^joint_phenotype_main", "", tr),
      RRR = exp(cf[oc, tr]),
      ci_lo = exp(cf[oc, tr] - 1.96 * se[oc, tr]),
      ci_hi = exp(cf[oc, tr] + 1.96 * se[oc, tr]),
      p = pv[oc, tr],
      n = nrow(wide),
      note = "multinom; reference outcome = Stable negative"
    )
  }
}
rrr <- bind_rows(rrr_rows)

rrr <- rrr %>% group_by(contrast) %>% mutate(p_BH_status = p.adjust(p, method = "BH")) %>% ungroup()

rrr <- rrr %>% group_by(outcome) %>% mutate(p_BH_exposure = p.adjust(p, method = "BH")) %>% ungroup()
rrr$p_BH <- rrr$p_BH_status
write.csv(rrr, file.path(dir_results, "table4_transitions.csv"), row.names = FALSE)

ref_profile <- data.frame(
  age = median(wide$age), female = 0,
  edu3 = factor("Primary or below", levels = c("Primary or below","Middle school","High school or above")),
  married = 0, hibpe = 0, diabe = 0, hearte = 0, stroke = 0, cancre = 0, lunge = 0,
  arthre = 0, adl4 = 0, smoke_ever = 0, drink_ever = 0
)
newd <- cbind(data.frame(joint_phenotype_main = factor(levels(wide$joint_phenotype_main),
  levels = levels(wide$joint_phenotype_main))), ref_profile[rep(1, 5), , drop = FALSE])
pp_ref <- as.data.frame(predict(fit, newdata = newd, type = "probs")) %>%
  mutate(joint_phenotype_main = levels(wide$joint_phenotype_main), type = "Reference profile") %>%
  pivot_longer(-c(joint_phenotype_main, type), names_to = "status", values_to = "prob")

pp_obs <- as.data.frame(predict(fit, newdata = wide, type = "probs")) %>%
  bind_cols(wide %>% select(joint_phenotype_main)) %>%
  group_by(joint_phenotype_main) %>% summarise(across(everything(), mean), .groups = "drop") %>%
  pivot_longer(-joint_phenotype_main, names_to = "status", values_to = "prob") %>%
  mutate(type = "Average predicted")
pp <- bind_rows(pp_ref, pp_obs)
write.csv(pp, file.path(dir_results, "table4_predicted_probs.csv"), row.names = FALSE)
write.csv(pp %>% filter(type == "Reference profile"), file.path(dir_results, "fig3c_transition.csv"),
          row.names = FALSE)

msm_ok <- requireNamespace("msm", quietly = TRUE)
logit_rows <- list()
run_logit <- function(dat, outcome, label) {
  fitl <- glm(as.formula(paste(outcome, "~", rhs)), data = dat, family = binomial(link = "logit"))
  ct <- summary(fitl)$coefficients
  ex <- grep("^joint_phenotype_main", rownames(ct), value = TRUE)
  data.frame(situation = label, outcome = outcome, contrast = sub("^joint_phenotype_main", "", ex),
             n = nrow(dat), events = sum(dat[[outcome]]),
             OR = exp(ct[ex, 1]), ci_lo = exp(ct[ex, 1] - 1.96 * ct[ex, 2]),
             ci_hi = exp(ct[ex, 1] + 1.96 * ct[ex, 2]), p = ct[ex, 4], row.names = NULL)
}
neg <- wide %>% filter(b1 == 0) %>% mutate(incident = as.integer(status == "Incident"))
pos <- wide %>% filter(b1 == 1) %>% mutate(reversal = as.integer(status == "Reversal"),
                                            stablepos = as.integer(status == "Stable positive"))
logit_rows[["incident"]] <- run_logit(neg, "incident", "Baseline negative -> incident")
logit_rows[["reversal"]] <- run_logit(pos, "reversal", "Baseline positive -> reversal")
logit_rows[["stablepos"]] <- run_logit(pos, "stablepos", "Baseline positive -> stable positive")
logit_sens <- bind_rows(logit_rows) %>%
  mutate(method = ifelse(msm_ok, "fallback logistic (msm available but not used)", "msm unavailable: pre-specified fallback logistic"))
write.csv(logit_sens, file.path(dir_results, "table4_sensitivity_logistic.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_07_longitudinal.txt"))
cat("=== 07 完成 ===\n"); print(counts); print(rrr); print(head(pp, 10)); print(logit_sens)
