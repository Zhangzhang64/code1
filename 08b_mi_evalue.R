set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(mice)
})
options(stringsAsFactors = FALSE)
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
base_all <- readRDS(file.path(dir_analysis, "analysis_base.rds"))
covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")

mi_vars <- c("y","joint_phenotype_main","wave","uid",
             covs_full, "bmi","waist_cm","sleep_hours","restless","grip_kg","chair5_sec","walk_speed_mps")
mi_dat <- base_all %>% filter(age60 == 1, !is.na(possible_sarcopenia_B), !is.na(joint_phenotype_main)) %>%
  mutate(y = as.integer(possible_sarcopenia_B),
         joint_phenotype_main = factor(joint_phenotype_main,
           levels = c("Reference","Short only","Restless only","Short+restless","Long")),
         edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above"))) %>%
  select(all_of(mi_vars))
mi_dat <- mc_checkpoint(mi_dat, "旁表：S4 多重插补样本（B+联合表型可判，协变量可缺失）", id = "uid", side = TRUE)
cat("MI sample n =", nrow(mi_dat), "\n")

meth <- make.method(mi_dat)
meth[] <- ""
for (v in c("age","adl4","bmi","waist_cm","sleep_hours","restless","grip_kg","chair5_sec","walk_speed_mps")) meth[v] <- "pmm"
for (v in c("female","married","hibpe","diabe","hearte","stroke","cancre","lunge","arthre","smoke_ever","drink_ever")) meth[v] <- "logreg"
imp <- mice(mi_dat[, setdiff(names(mi_dat), "uid")], m = 20, maxit = 20, seed = 20261103,
            method = meth[setdiff(names(mi_dat), "uid")], printFlag = FALSE)
cat("MI logged events:\n"); print(imp$loggedEvents)
saveRDS(imp, file.path(dir_analysis, "mi_imp.rds"))

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_08b_mi.txt"))
cat("=== 08b 插补完成；MI 合并与 E-value 见 08c_mi_fit.R ===\n")
