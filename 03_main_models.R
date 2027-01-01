set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(geepack); library(sandwich); library(lmtest)
})
source("scripts/mc_trace.R")
options(stringsAsFactors = FALSE)

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"

ms <- readRDS(file.path(dir_analysis, "main_sample.rds"))
ms <- ms %>% mutate(
  edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
  joint_phenotype_main = factor(joint_phenotype_main,
    levels = c("Reference","Short only","Restless only","Short+restless","Long")),
  y = as.integer(possible_sarcopenia_B),

  uid_int = as.integer(factor(uid))
)
covs_demo <- c("age","female","edu3","married")
covs_full <- c(covs_demo, "hibpe","diabe","hearte","stroke","cancre","lunge","arthre","adl4",
               "smoke_ever","drink_ever")
ms <- mc_checkpoint(ms, "纳入：主关联模型样本（≥60，主分析完整病例）", id = "uid")

rhs1 <- "joint_phenotype_main"
rhs2 <- paste(c(rhs1, covs_demo), collapse = " + ")
rhs3 <- paste(c(rhs1, covs_full), collapse = " + ")

wave_res <- list()
for (w in 1:3) {
  d <- ms %>% filter(wave == w)
  for (mm in 1:3) {
    f <- as.formula(paste("y ~", get(paste0("rhs", mm))))
    fit <- glm(f, data = d, family = quasipoisson(link = "log"))
    ct  <- coeftest(fit, vcov = vcovHC(fit, type = "HC1"))
    cf  <- ct[, 1]; se <- ct[, 2]; pv <- ct[, 4]
    ex_terms <- grep("^joint_phenotype_main", rownames(ct), value = TRUE)
    res <- data.frame(
      wave = w, model = paste0("Model ", mm),
      contrast = sub("^joint_phenotype_main", "", ex_terms),
      aPR = exp(cf[ex_terms]), ci_lo = exp(cf[ex_terms] - 1.96 * se[ex_terms]),
      ci_hi = exp(cf[ex_terms] + 1.96 * se[ex_terms]), p = pv[ex_terms],
      n = nrow(d), events = sum(d$y), row.names = NULL
    )
    wave_res[[paste(w, mm)]] <- res
  }
}
wave_res <- bind_rows(wave_res)

ms_sorted <- ms %>% arrange(uid, wave)
gee_fits <- list()
for (mm in 1:3) {
  f <- as.formula(paste("y ~", get(paste0("rhs", mm)), "+ factor(wave)"))
  fit <- geeglm(f, data = ms_sorted, id = uid_int, waves = wave,
                family = poisson(link = "log"), corstr = "exchangeable", std.err = "san.se")
  gee_fits[[mm]] <- fit
}
gee_est <- function(fit, label) {
  s <- summary(fit)$coefficients
  ex <- grep("^joint_phenotype_main", rownames(s), value = TRUE)
  data.frame(wave = label, model = NA, contrast = sub("^joint_phenotype_main","",ex),
             aPR = exp(s[ex,1]), ci_lo = exp(s[ex,1]-1.96*s[ex,2]),
             ci_hi = exp(s[ex,1]+1.96*s[ex,2]), p = s[ex,4],
             n = nrow(ms), events = sum(ms$y), row.names = NULL)
}
gee_res <- lapply(1:3, function(mm) { r <- gee_est(gee_fits[[mm]], "Pooled (GEE)"); r$model <- paste0("Model ", mm); r })
gee_res <- bind_rows(gee_res)

sec <- c("Short only","Restless only","Long")
t2 <- gee_res %>% filter(model == "Model 3")
t2$p_holm <- NA_real_
idx <- t2$contrast %in% sec
t2$p_holm[idx] <- p.adjust(t2$p[idx], method = "holm")
t2$role <- ifelse(t2$contrast == "Short+restless", "Primary (confirmatory)",
           ifelse(t2$contrast %in% sec, "Secondary (Holm)", "Other"))

wave_res <- wave_res %>% group_by(wave, model) %>%
  group_modify(function(d, key) {
    d$p_holm <- NA_real_
    if (key$model == "Model 3") {
      ii <- d$contrast %in% sec
      d$p_holm[ii] <- p.adjust(d$p[ii], method = "holm")
    }
    d
  }) %>% ungroup()

main_out <- bind_rows(
  wave_res %>% filter(model == "Model 3") %>% mutate(wave = as.character(wave),
      role = ifelse(contrast=="Short+restless","Primary (confirmatory)",
      ifelse(contrast %in% sec,"Secondary (Holm)","Other"))),
  t2 %>% mutate(wave = as.character(wave))
) %>% arrange(factor(wave, levels=c("1","2","3","Pooled (GEE)")), factor(contrast, levels=c("Reference","Short only","Restless only","Short+restless","Long")))
write.csv(main_out, file.path(dir_results, "table2_main.csv"), row.names = FALSE)

supp_out <- bind_rows(wave_res %>% filter(model %in% c("Model 1","Model 2")) %>% mutate(wave = as.character(wave)),
                      gee_res %>% filter(model %in% c("Model 1","Model 2")) %>% mutate(wave = as.character(wave))) %>%
  arrange(model, factor(wave, levels=c("1","2","3","Pooled (GEE)")))
write.csv(supp_out, file.path(dir_results, "table2b_model1_2.csv"), row.names = FALSE)

forest <- bind_rows(
  wave_res %>% filter(model == "Model 3", contrast == "Short+restless") %>% mutate(wave = as.character(wave)),
  gee_res  %>% filter(model == "Model 3", contrast == "Short+restless")
)
write.csv(forest, file.path(dir_results, "fig1c_forest.csv"), row.names = FALSE)

fit_int <- geeglm(as.formula(paste("y ~ joint_phenotype_main * factor(wave) +", paste(covs_full, collapse=" + "))),
                  data = ms_sorted, id = uid_int, waves = wave,
                  family = poisson(link = "log"), corstr = "exchangeable", std.err = "san.se")
fit_noint <- geeglm(as.formula(paste("y ~ joint_phenotype_main + factor(wave) +", paste(covs_full, collapse=" + "))),
                  data = ms_sorted, id = uid_int, waves = wave,
                  family = poisson(link = "log"), corstr = "exchangeable", std.err = "san.se")
b <- coef(fit_int); V <- vcov(fit_int)
int_terms <- grep("^joint_phenotype_main.*:factor\\(wave\\)", names(b), value = TRUE)
W <- as.numeric(t(b[int_terms]) %*% solve(V[int_terms, int_terms]) %*% b[int_terms])
dfW <- length(int_terms)
pW <- pchisq(W, df = dfW, lower.tail = FALSE)

wt <- try(lmtest::waldtest(fit_int, fit_noint, test = "Chisq", vcov = V), silent = TRUE)
wt_chisq <- if (inherits(wt, "try-error")) NA_real_ else as.numeric(wt$Chisq[2])
wt_df    <- if (inherits(wt, "try-error")) NA_real_ else as.numeric(abs(wt$Df[2]))
wt_p     <- if (inherits(wt, "try-error")) NA_real_ else as.numeric(wt$`Pr(>Chisq)`[2])
wave_het <- data.frame(
  test = "joint_phenotype_main x wave (joint Wald)",
  chisq = W, df = dfW, p = pW,
  waldtest_chisq = wt_chisq, waldtest_df = wt_df, waldtest_p = wt_p,
  note = paste0("interaction terms: ", paste(int_terms, collapse = "; "),
                "; lmtest::waldtest on nested GEE models with robust vcov; ",
                "P<0.10 indicates suggestive heterogeneity")
)
write.csv(wave_het, file.path(dir_results, "table2c_wave_heterogeneity.csv"), row.names = FALSE)

ms6 <- ms %>% mutate(
  joint_phenotype = factor(joint_phenotype,
    levels = c("Reference","Short only","Restless only","Short+restless","Long only","Long+restless")),
  trend_score = case_when(
    joint_phenotype == "Reference" ~ 0,
    joint_phenotype %in% c("Short only","Restless only","Long only") ~ 1,
    joint_phenotype %in% c("Short+restless","Long+restless") ~ 2)
)
trend_res <- list()
for (w in 1:3) {
  d <- ms6 %>% filter(wave == w)
  fit <- glm(as.formula(paste("y ~ trend_score +", paste(covs_full, collapse=" + "))),
             data = d, family = quasipoisson(link = "log"))
  ct <- coeftest(fit, vcov = vcovHC(fit, type = "HC1"))
  trend_res[[as.character(w)]] <- data.frame(
    wave = as.character(w), n = nrow(d), events = sum(d$y),
    aPR_per_point = exp(ct["trend_score",1]),
    ci_lo = exp(ct["trend_score",1] - 1.96*ct["trend_score",2]),
    ci_hi = exp(ct["trend_score",1] + 1.96*ct["trend_score",2]),
    p_trend = ct["trend_score",4])
}
fit_trend_gee <- geeglm(as.formula(paste("y ~ trend_score + factor(wave) +", paste(covs_full, collapse=" + "))),
   data = ms6 %>% arrange(uid, wave), id = uid_int, waves = wave,
   family = poisson(link="log"), corstr="exchangeable", std.err="san.se")
s <- summary(fit_trend_gee)$coefficients
trend_res[["GEE"]] <- data.frame(wave="Pooled (GEE)", n=nrow(ms6), events=sum(ms6$y),
   aPR_per_point=exp(s["trend_score",1]),
   ci_lo=exp(s["trend_score",1]-1.96*s["trend_score",2]),
   ci_hi=exp(s["trend_score",1]+1.96*s["trend_score",2]),
   p_trend=s["trend_score",4])
trend_out <- bind_rows(trend_res)
write.csv(trend_out, file.path(dir_results, "table2d_trend.csv"), row.names = FALSE)

diag <- tibble(
  wave = 1:3,
  dispersion_quasi = sapply(1:3, function(w) {
    fit <- glm(as.formula(paste("y ~", rhs3)), data = ms %>% filter(wave==w),
               family = quasipoisson(link="log")); summary(fit)$dispersion
  }),
  converged = sapply(1:3, function(w) {
    fit <- glm(as.formula(paste("y ~", rhs3)), data = ms %>% filter(wave==w),
               family = quasipoisson(link="log")); fit$converged
  })
)
write.csv(diag, file.path(dir_results, "table2e_diagnostics.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_03_main_models.txt"))
cat("=== 03 完成 ===\n"); print(main_out); print(wave_het); print(trend_out); print(diag)
