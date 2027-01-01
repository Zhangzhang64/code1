set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(geepack); library(lmtest); library(epiR)
})
source("scripts/mc_trace.R")
options(stringsAsFactors = FALSE)

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"

ms <- readRDS(file.path(dir_analysis, "main_sample.rds"))
ms <- ms %>% mutate(
  edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
  joint_phenotype = factor(joint_phenotype,
    levels = c("Reference","Short only","Restless only","Short+restless","Long only","Long+restless")),
  joint_phenotype_main = factor(joint_phenotype_main,
    levels = c("Reference","Short only","Restless only","Short+restless","Long")),
  sleep_cat3 = factor(case_when(sleep_short == 1 ~ "Short (<6 h)",
                                sleep_long  == 1 ~ "Long (>8 h)",
                                TRUE ~ "Reference (6-8 h)"),
                      levels = c("Reference (6-8 h)","Short (<6 h)","Long (>8 h)")),
  y = as.integer(possible_sarcopenia_B),
  uid_int = as.integer(factor(uid))
)
covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")
covs_str <- paste(covs_full, collapse = " + ")
ms <- mc_checkpoint(ms, "纳入：模型比较与加性交互样本（主分析完整病例）", id = "uid")

cmp_list <- list()
for (w in 1:3) {
  d <- ms %>% filter(wave == w)

  m_joint <- glm(as.formula(paste("y ~ sleep_cat3 * restless_often +", covs_str)), data = d, family = poisson(link="log"))
  m_main  <- glm(as.formula(paste("y ~ sleep_cat3 + restless_often +", covs_str)), data = d, family = poisson(link="log"))

  a <- anova(m_main, m_joint, test = "LRT")
  cmp_list[[as.character(w)]] <- data.frame(
    sample = paste0("Wave ", w), n = nrow(d),
    AIC_joint = AIC(m_joint), AIC_main = AIC(m_main),
    delta_AIC = AIC(m_joint) - AIC(m_main),
    LR_chisq = a$Deviance[2], df = a$Df[2], p_LR = a$`Pr(>Chi)`[2],
    note = "Poisson family fitted solely for LR/AIC; main estimates use quasi-Poisson/robust SE"
  )
}

d_pool <- ms
m_joint_p <- glm(as.formula(paste("y ~ sleep_cat3 * restless_often + factor(wave) +", covs_str)), data = d_pool, family = poisson(link="log"))
m_main_p  <- glm(as.formula(paste("y ~ sleep_cat3 + restless_often + factor(wave) +", covs_str)), data = d_pool, family = poisson(link="log"))
a_p <- anova(m_main_p, m_joint_p, test = "LRT")
wt_p <- lmtest::waldtest(m_joint_p, m_main_p, test = "Chisq")
cmp_list[["pooled"]] <- data.frame(
  sample = "Pooled person-wave (Poisson GLM, no clustering)", n = nrow(d_pool),
  AIC_joint = AIC(m_joint_p), AIC_main = AIC(m_main_p),
  delta_AIC = AIC(m_joint_p) - AIC(m_main_p),
  LR_chisq = a_p$Deviance[2], df = a_p$Df[2], p_LR = a_p$`Pr(>Chi)`[2],
  note = paste0("Wald test p=", signif(wt_p$`Pr(>Chisq)`[2], 4), "; descriptive only")
)
cmp <- bind_rows(cmp_list)

ms_sorted <- ms %>% arrange(uid, wave)
g_joint <- geeglm(as.formula(paste("y ~ joint_phenotype +", covs_str, "+ factor(wave)")),
  data = ms_sorted, id = uid_int, waves = wave, family = poisson(link="log"),
  corstr = "exchangeable", std.err = "san.se")
g_main <- geeglm(as.formula(paste("y ~ sleep_cat3 + restless_often +", covs_str, "+ factor(wave)")),
  data = ms_sorted, id = uid_int, waves = wave, family = poisson(link="log"),
  corstr = "exchangeable", std.err = "san.se")
qic_joint <- QIC(g_joint); qic_main <- QIC(g_main)
cmp_gee <- data.frame(
  sample = "Pooled (GEE exchangeable)", n = nrow(ms),
  AIC_joint = NA, AIC_main = NA,
  delta_AIC = NA, LR_chisq = NA, df = NA, p_LR = NA,
  note = paste0("QIC_joint=", round(qic_joint[1],2), "; QIC_main=", round(qic_main[1],2),
                "; delta_QIC=", sprintf("%.2f", round(qic_joint[1],2)-round(qic_main[1],2)),
                " (from rounded QIC values)")
)
cmp_all <- bind_rows(cmp, cmp_gee)
write.csv(cmp_all, file.path(dir_results, "table3_model_comparison.csv"), row.names = FALSE)
write.csv(cmp_all, file.path(dir_results, "tableS2_model_comparison.csv"), row.names = FALSE)

sub <- ms %>% filter(joint_phenotype_main != "Long") %>%
  mutate(pheno4 = factor(joint_phenotype_main,
    levels = c("Reference","Short only","Restless only","Short+restless")))
sub <- mc_checkpoint(sub, "纳入：加性交互子集（非长睡者 2×2）", id = "uid")

X <- model.matrix(as.formula(paste("~ pheno4 +", covs_str)), data = sub)
y <- sub$y
term_idx <- match(c("pheno4Short only","pheno4Restless only","pheno4Short+restless"), colnames(X))
fit0 <- glm.fit(X, y, family = poisson(link = "log"))
b <- fit0$coefficients
rr <- exp(b[term_idx])
reri_point <- rr[3] - rr[1] - rr[2] + 1
ap_point   <- reri_point / rr[3]
mult_point <- rr[3] / (rr[1] * rr[2])

boot_stats <- function(X, y, ids = NULL, B = 2000, idx = term_idx) {
  out <- matrix(NA_real_, B, 3)
  if (is.null(ids)) {
    for (bb in seq_len(B)) {
      rows <- sample.int(length(y), length(y), replace = TRUE)
      fb <- tryCatch(glm.fit(X[rows, , drop = FALSE], y[rows], family = poisson(link="log"))$coefficients,
                     error = function(e) NULL)
      if (is.null(fb) || anyNA(fb)) next
      r <- exp(fb[idx])
      out[bb, ] <- c(r[3]-r[1]-r[2]+1, (r[3]-r[1]-r[2]+1)/r[3], r[3]/(r[1]*r[2]))
    }
  } else {
    rows_by_id <- split(seq_along(ids), ids)
    uids <- names(rows_by_id)
    for (bb in seq_len(B)) {
      samp <- sample(uids, length(uids), replace = TRUE)
      rows <- unlist(rows_by_id[samp], use.names = FALSE)
      fb <- tryCatch(glm.fit(X[rows, , drop = FALSE], y[rows], family = poisson(link="log"))$coefficients,
                     error = function(e) NULL)
      if (is.null(fb) || anyNA(fb)) next
      r <- exp(fb[idx])
      out[bb, ] <- c(r[3]-r[1]-r[2]+1, (r[3]-r[1]-r[2]+1)/r[3], r[3]/(r[1]*r[2]))
    }
  }
  out
}
boot_pool <- boot_stats(X, y, ids = sub$uid, B = 2000)
ci <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
reri_ci <- ci(boot_pool[,1]); ap_ci <- ci(boot_pool[,2]); mult_ci <- ci(boot_pool[,3])

boot_wave <- list()
for (w in 1:3) {
  dw <- sub %>% filter(wave == w)
  Xw <- model.matrix(as.formula(paste("~ pheno4 +", covs_str)), data = dw)
  bw <- boot_stats(Xw, dw$y, ids = NULL, B = 2000)
  boot_wave[[as.character(w)]] <- bw
}

delta_tab <- NULL
try({
  dsub <- sub
  fit_epi <- glm(as.formula(paste("y ~ pheno4 +", covs_str)), data = dsub, family = poisson(link="log"))

  coef_pos <- grep("^pheno4", names(coef(fit_epi)))
  ei <- epi.interaction(model = fit_epi, param = "dummy", coef = coef_pos, conf.level = 0.95)
  delta_tab <- as.data.frame(ei$reri)
}, silent = TRUE)

reri_rows <- list()
reri_rows[["Pooled"]] <- data.frame(sample="Pooled (cluster bootstrap by uid)", n=nrow(sub),
  events=sum(sub$y), RERI=reri_point, RERI_lo=reri_ci[1], RERI_hi=reri_ci[2],
  AP=ap_point, AP_lo=ap_ci[1], AP_hi=ap_ci[2],
  mult_RR=mult_point, mult_lo=mult_ci[1], mult_hi=mult_ci[2],
  RR_Short=rr[1], RR_Restless=rr[2], RR_Both=rr[3])
for (w in 1:3) {
  bw <- boot_wave[[as.character(w)]]

  dw <- sub %>% filter(wave == w)
  Xw <- model.matrix(as.formula(paste("~ pheno4 +", covs_str)), data = dw)
  fw <- glm.fit(Xw, dw$y, family = poisson(link = "log"))
  rw <- exp(fw$coefficients[term_idx])
  reri_w <- rw[3] - rw[1] - rw[2] + 1
  ap_w   <- reri_w / rw[3]
  mult_w <- rw[3] / (rw[1] * rw[2])
  reri_rows[[as.character(w)]] <- data.frame(sample=paste0("Wave ", w), n=nrow(dw),
    events=sum(dw$y),
    RERI=reri_w, RERI_lo=ci(bw[,1])[1], RERI_hi=ci(bw[,1])[2],
    AP=ap_w, AP_lo=ci(bw[,2])[1], AP_hi=ci(bw[,2])[2],
    mult_RR=mult_w, mult_lo=ci(bw[,3])[1], mult_hi=ci(bw[,3])[2],
    RR_Short=rw[1], RR_Restless=rw[2], RR_Both=rw[3])
}

Xw <- model.matrix(as.formula(paste("~ pheno4 + factor(wave) +", covs_str)), data = sub)
term_idx_w <- match(c("pheno4Short only","pheno4Restless only","pheno4Short+restless"), colnames(Xw))
fw <- glm.fit(Xw, y, family = poisson(link = "log"))
rw <- exp(fw$coefficients[term_idx_w])
reri_w <- rw[3] - rw[1] - rw[2] + 1
ap_w   <- reri_w / rw[3]
mult_w <- rw[3] / (rw[1] * rw[2])
boot_w <- boot_stats(Xw, y, ids = sub$uid, B = 2000, idx = term_idx_w)
reri_rows[["Pooled_wave"]] <- data.frame(
  sample = "Pooled (wave-adjusted, cluster bootstrap by uid)", n = nrow(sub),
  events = sum(sub$y), RERI = reri_w, RERI_lo = ci(boot_w[,1])[1], RERI_hi = ci(boot_w[,1])[2],
  AP = ap_w, AP_lo = ci(boot_w[,2])[1], AP_hi = ci(boot_w[,2])[2],
  mult_RR = mult_w, mult_lo = ci(boot_w[,3])[1], mult_hi = ci(boot_w[,3])[2],
  RR_Short = rw[1], RR_Restless = rw[2], RR_Both = rw[3])
reri_tab <- bind_rows(reri_rows)
write.csv(reri_tab, file.path(dir_results, "table3_reri.csv"), row.names = FALSE)

fig3b <- bind_rows(
  reri_tab %>% filter(!grepl("wave-adjusted", sample)) %>% transmute(sample, measure="RERI", est=RERI, lo=RERI_lo, hi=RERI_hi),
  reri_tab %>% filter(!grepl("wave-adjusted", sample)) %>% transmute(sample, measure="AP", est=AP, lo=AP_lo, hi=AP_hi)
)
write.csv(fig3b, file.path(dir_results, "fig3b_reri.csv"), row.names = FALSE)

if (!is.null(delta_tab)) {
  write.csv(delta_tab, file.path(dir_results, "table3_reri_delta_check.csv"), row.names = FALSE)
}

cell_n <- sub %>% count(pheno4, name = "n")
write.csv(cell_n, file.path(dir_results, "table3_reri_cells.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_04_comparison.txt"))
cat("=== 04 完成 ===\n"); print(cmp_all); print(reri_tab); print(cell_n)
if (!is.null(delta_tab)) print(delta_tab)
