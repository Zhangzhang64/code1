set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(geepack); library(sandwich); library(EValue); library(mice)
})
options(stringsAsFactors = FALSE)
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"
imp <- readRDS(file.path(dir_analysis, "mi_imp.rds"))
base_all <- readRDS(file.path(dir_analysis, "analysis_base.rds"))
covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")

mi_dat <- base_all %>% filter(age60 == 1, !is.na(possible_sarcopenia_B), !is.na(joint_phenotype_main)) %>%
  mutate(y = as.integer(possible_sarcopenia_B),
         joint_phenotype_main = factor(joint_phenotype_main,
           levels = c("Reference","Short only","Restless only","Short+restless","Long")),
         edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above"))) %>%
  select(all_of(c("y","joint_phenotype_main","wave","uid", covs_full,
                  "bmi","waist_cm","sleep_hours","restless","grip_kg","chair5_sec","walk_speed_mps")))
mi_dat <- mc_checkpoint(mi_dat, "旁表：S4 多重插补样本（从已保存插补对象恢复）", id = "uid", side = TRUE)
stopifnot(nrow(mi_dat) == imp$data %>% nrow())

rubin_combine <- function(Qs, Us) {
  Qs <- do.call(rbind, Qs)
  m <- nrow(Qs); Qbar <- colMeans(Qs)
  Ubar <- Reduce(`+`, Us) / m
  B <- cov(Qs)
  T <- Ubar + (1 + 1/m) * B
  list(Q = Qbar, T = T, se = sqrt(diag(T)), m = m)
}
fit_one <- function(dat, w = NULL) {

  vars_used <- c("y", "joint_phenotype_main", "wave", covs_full)
  dat <- dat[complete.cases(dat[, vars_used]), ]
  dat <- dat %>% mutate(uid_int = as.integer(factor(uid))) %>% arrange(uid, wave)
  if (is.null(w)) {
    fit <- geeglm(as.formula(paste("y ~ joint_phenotype_main + factor(wave) +",
                                   paste(covs_full, collapse = " + "))),
                  data = dat, id = uid_int, waves = wave, family = poisson(link = "log"),
                  corstr = "exchangeable", std.err = "san.se")
    V <- vcov(fit); b <- coef(fit)
  } else {
    dw <- dat %>% filter(wave == w)
    fit <- glm(as.formula(paste("y ~ joint_phenotype_main +", paste(covs_full, collapse = " + "))),
               data = dw, family = quasipoisson(link = "log"))
    V <- vcovHC(fit, type = "HC1"); b <- coef(fit)
  }
  ex <- grep("^joint_phenotype_main", names(b), value = TRUE)
  list(Q = b[ex], U = V[ex, ex, drop = FALSE],
       n = nrow(if (is.null(w)) dat else dat %>% filter(wave == w)))
}

mi_rows <- list()
for (tag in c("1","2","3","gee")) {
  Qs <- list(); Us <- list(); nn <- NA
  for (i in 1:20) {
    dat <- complete(imp, i)
    dat$uid <- mi_dat$uid
    fo <- try(fit_one(dat, if (tag == "gee") NULL else as.integer(tag)), silent = TRUE)
    if (inherits(fo, "try-error")) next
    Qs[[length(Qs)+1]] <- fo$Q; Us[[length(Us)+1]] <- fo$U; nn <- fo$n
  }
  if (length(Qs) < 2) next
  rc <- rubin_combine(Qs, Us)
  mi_rows[[tag]] <- data.frame(
    sensitivity = "S4: multiple imputation (m=20, maxit=20, seed=20261103)",
    wave = ifelse(tag == "gee", "Pooled (GEE)", paste0("Wave ", tag)),
    contrast = sub("^joint_phenotype_main", "", names(rc$Q)), n = nn,
    aPR = exp(rc$Q), ci_lo = exp(rc$Q - 1.96 * rc$se), ci_hi = exp(rc$Q + 1.96 * rc$se),
    n_imputations_used = length(Qs), row.names = NULL)
}
mi_out <- bind_rows(mi_rows)
write.csv(mi_out, file.path(dir_results, "tableS5_mi.csv"), row.names = FALSE)

main_tab <- read.csv(file.path(dir_results, "table2_main.csv"), stringsAsFactors = FALSE)
main_row <- main_tab %>% filter(wave == "Pooled (GEE)", model == "Model 3",
                                contrast == "Short+restless")
stopifnot(nrow(main_row) == 1)
a <- main_row$aPR; lo <- main_row$ci_lo; hi <- main_row$ci_hi
ev <- evalues.RR(a, lo, hi)
ev_out <- data.frame(estimate = a, ci_lo = lo, ci_hi = hi,
  evalue_point = ev["E-values", "point"], evalue_ci = ev["E-values", "lower"],
  note = "E-value for the pooled primary aPR (Short+restless vs Reference); RR scale")
write.csv(ev_out, file.path(dir_results, "tableS14_evalue.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_08c_mi.txt"))
cat("=== S4/S14 完成 ===\n"); print(mi_out); print(ev_out)
