set.seed(20261103)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(rms); library(Hmisc); library(geepack); library(lmtest)
})
options(stringsAsFactors = FALSE, datadist = "dd")
source("scripts/mc_trace.R")

dir_analysis <- "data/processed/charls_sarc_sleep_20261103/analysis"
dir_results  <- "results/analysis"

ms <- readRDS(file.path(dir_analysis, "main_sample.rds"))
ms <- mc_checkpoint(ms, "纳入：RCS 分析读入主分析完整病例（与上游一致）", id = "uid")
ms <- ms %>% mutate(
  edu3 = factor(edu3, levels = c("Primary or below","Middle school","High school or above")),
  joint_phenotype_main = factor(joint_phenotype_main,
    levels = c("Reference","Short only","Restless only","Short+restless","Long")),
  y = as.integer(possible_sarcopenia_B),
  uid_int = as.integer(factor(uid)),
  sleep_rcs = ifelse(is.na(sleep_hours) | sleep_hours <= 0 | sleep_hours > 12, NA_real_, sleep_hours)
)
covs_full <- c("age","female","edu3","married","hibpe","diabe","hearte","stroke",
               "cancre","lunge","arthre","adl4","smoke_ever","drink_ever")

ms_rcs <- ms %>% filter(!is.na(sleep_rcs))
ms_rcs <- mc_checkpoint(ms_rcs, "排除：RCS 分析不纳入睡眠 0 h 或 >12 h（仅 RCS；主分析保留）", id = "uid")
cat("RCS sample n =", nrow(ms_rcs), " (excluded 0/>12 h: ", nrow(ms) - nrow(ms_rcs), ")\n", sep = "")

rcs_basis_check <- rms::rcs(ms_rcs$sleep_rcs, parms = 4, inclx = TRUE)
stopifnot(ncol(rcs_basis_check) == 3)

ref_median <- function(d) median(d$sleep_rcs[d$joint_phenotype_main == "Reference"], na.rm = TRUE)
ref_all <- ref_median(ms_rcs)
ref_w <- sapply(1:3, function(w) ref_median(ms_rcs %>% filter(wave == w)))
cat("Reference median sleep (h): pooled =", ref_all, "; waves =", paste(ref_w, collapse = ", "), "\n")

qk <- function(x) as.numeric(quantile(x, c(.05, .35, .65, .95), na.rm = TRUE))
knots_all <- qk(ms_rcs$sleep_rcs)
knots_w <- lapply(1:3, function(w) qk(ms_rcs$sleep_rcs[ms_rcs$wave == w]))
write.csv(data.frame(
  set = c("Pooled", paste0("Wave ", 1:3)),
  n = c(nrow(ms_rcs), sapply(1:3, function(w) sum(ms_rcs$wave == w))),
  ref_median_h = c(ref_all, ref_w),
  k1 = c(knots_all[1], sapply(knots_w, `[`, 1)),
  k2 = c(knots_all[2], sapply(knots_w, `[`, 2)),
  k3 = c(knots_all[3], sapply(knots_w, `[`, 3)),
  k4 = c(knots_all[4], sapply(knots_w, `[`, 4))
), file.path(dir_results, "table2k_rcs_knots.csv"), row.names = FALSE)

grid <- seq(0.5, 12, by = 0.1)

mk_ref_profile <- function(d) data.frame(
  age = median(d$age), female = 0,
  edu3 = factor("Primary or below", levels = levels(d$edu3)),
  married = 0, hibpe = 0, diabe = 0, hearte = 0, stroke = 0, cancre = 0, lunge = 0,
  arthre = 0, adl4 = 0, smoke_ever = 0, drink_ever = 0, restless_often = 0
)
pred_fit <- function(fit, nd) {
  b <- coef(fit); V <- vcov(fit)
  X <- model.matrix(delete.response(terms(fit)), nd)
  X <- X[, names(b), drop = FALSE]
  list(lp = as.numeric(X %*% b), se = sqrt(rowSums((X %*% V) * X)), X = X, V = V)
}
wave_curves <- list(); wave_tests <- list()
for (w in 1:3) {
  d <- ms_rcs %>% filter(wave == w)
  dd <- datadist(as.data.frame(d))
  dd$limits["Adjust to", "sleep_rcs"] <- ref_w[w]
  assign("dd", dd, envir = .GlobalEnv)
  options(datadist = "dd")
  fit <- glm(as.formula(paste("y ~ rcs(sleep_rcs, parms = 4, inclx = TRUE) + restless_often +",
                              paste(covs_full, collapse = " + "))),
             data = d, family = quasipoisson(link = "log"))
  prof <- mk_ref_profile(d)
  nd_ref <- cbind(data.frame(sleep_rcs = ref_w[w]), prof)
  nd_grid <- cbind(data.frame(sleep_rcs = grid), prof[rep(1, length(grid)), , drop = FALSE])
  pr_ref <- pred_fit(fit, nd_ref); pr_grid <- pred_fit(fit, nd_grid)
  diff <- pr_grid$lp - pr_ref$lp
  cov_d <- as.numeric(pr_grid$X %*% pr_grid$V %*% t(pr_ref$X))
  se_d <- sqrt(pmax(pr_grid$se^2 + pr_ref$se^2 - 2 * cov_d, 0))
  wave_curves[[as.character(w)]] <- data.frame(
    wave = paste0("Wave ", w), sleep_hours = grid, aPR = exp(diff),
    ci_lo = exp(diff - 1.96 * se_d), ci_hi = exp(diff + 1.96 * se_d),
    n = nrow(d), events = sum(d$y)
  )

  X <- model.matrix(fit)
  sp_cols <- grep("sleep_rcs", colnames(X))
  nl_cols <- sp_cols[-1]
  nl_names <- colnames(X)[nl_cols]
  b <- coef(fit)[nl_names]
  V <- vcov(fit)[nl_names, nl_names, drop = FALSE]
  W <- as.numeric(t(b) %*% solve(V) %*% b)
  wave_tests[[as.character(w)]] <- data.frame(
    set = paste0("Wave ", w), n = nrow(d), events = sum(d$y),
    ref_median_h = ref_w[w], df_nonlinear = length(nl_cols),
    chisq_nonlinear = W, p_nonlinear = pchisq(W, length(nl_cols), lower.tail = FALSE),
    method = "rms::rcs(parms=4, inclx=TRUE) + glm(quasipoisson) + datadist; model-based vcov"
  )
}
wave_curves <- bind_rows(wave_curves)
write.csv(wave_curves, file.path(dir_results, "table2g_rcs_waves.csv"), row.names = FALSE)

sp <- rcspline.eval(ms_rcs$sleep_rcs, knots = knots_all, inclx = TRUE)
colnames(sp) <- paste0("sp", seq_len(ncol(sp)))
ms_sp <- bind_cols(ms_rcs, as.data.frame(sp)) %>% arrange(uid, wave) %>%
  mutate(wave_f = factor(wave, levels = c(1, 2, 3)))
fit_g <- geeglm(as.formula(paste("y ~ sp1 + sp2 + sp3 + restless_often + wave_f +",
                                 paste(covs_full, collapse = " + "))),
                data = ms_sp, id = uid_int, waves = wave, family = poisson(link = "log"),
                corstr = "exchangeable", std.err = "san.se")
b <- coef(fit_g); V <- vcov(fit_g)

ref_profile <- data.frame(
  age = median(ms_sp$age), female = 0, edu3 = factor("Primary or below",
    levels = c("Primary or below","Middle school","High school or above")),
  married = 0, hibpe = 0, diabe = 0, hearte = 0, stroke = 0, cancre = 0, lunge = 0,
  arthre = 0, adl4 = 0, smoke_ever = 0, drink_ever = 0, restless_often = 0,
  wave_f = factor("1", levels = c("1", "2", "3"))
)
mk_new <- function(x, restless = 0) {
  s <- rcspline.eval(x, knots = knots_all, inclx = TRUE)
  colnames(s) <- paste0("sp", seq_len(ncol(s)))
  nd <- cbind(as.data.frame(s), ref_profile[rep(1, length(x)), , drop = FALSE])
  nd$restless_often <- restless
  nd
}
pred_lp <- function(nd) {
  X <- model.matrix(delete.response(terms(fit_g)), nd)
  X <- X[, names(b), drop = FALSE]
  lp <- as.numeric(X %*% b)
  se <- sqrt(rowSums((X %*% V) * X))
  list(lp = lp, se = se, X = X)
}
nd_ref <- mk_new(ref_all, 0); pr_ref <- pred_lp(nd_ref)
nd_grid <- mk_new(grid, 0);   pr_grid <- pred_lp(nd_grid)
diff <- pr_grid$lp - pr_ref$lp
se_d <- sqrt(pmax(pr_grid$se^2 + pr_ref$se^2 - 2 * as.numeric(pr_grid$X %*% V %*% t(pr_ref$X)), 0))
pooled_curve <- data.frame(
  wave = "Pooled (GEE)", sleep_hours = grid, aPR = exp(diff),
  ci_lo = exp(diff - 1.96 * se_d), ci_hi = exp(diff + 1.96 * se_d),
  n = nrow(ms_sp), events = sum(ms_sp$y)
)
write.csv(pooled_curve, file.path(dir_results, "table2f_rcs_pooled.csv"), row.names = FALSE)

nl <- c("sp2", "sp3")
Wg <- as.numeric(t(b[nl]) %*% solve(V[nl, nl]) %*% b[nl])
pooled_test <- data.frame(
  set = "Pooled (GEE)", n = nrow(ms_sp), events = sum(ms_sp$y),
  ref_median_h = ref_all, df_nonlinear = length(nl),
  chisq_nonlinear = Wg, p_nonlinear = pchisq(Wg, length(nl), lower.tail = FALSE),
  method = "Hmisc::rcspline.eval(knots=5/35/65/95 pct) + geeglm(exchangeable, san.se) robust vcov"
)
write.csv(bind_rows(bind_rows(wave_tests), pooled_test), file.path(dir_results, "table2h_rcs_tests.csv"),
          row.names = FALSE)

fit_gx <- geeglm(as.formula(paste(
  "y ~ sp1 + sp2 + sp3 + restless_often + sp1:restless_often + sp2:restless_often +",
  "sp3:restless_often + wave_f +", paste(covs_full, collapse = " + "))),
  data = ms_sp, id = uid_int, waves = wave, family = poisson(link = "log"),
  corstr = "exchangeable", std.err = "san.se")
bx <- coef(fit_gx); Vx <- vcov(fit_gx)
int_terms <- grep(":restless_often$", names(bx), value = TRUE)
Wx <- as.numeric(t(bx[int_terms]) %*% solve(Vx[int_terms, int_terms]) %*% bx[int_terms])
px <- pchisq(Wx, length(int_terms), lower.tail = FALSE)

mk_new_x <- function(x, restless) {
  s <- rcspline.eval(x, knots = knots_all, inclx = TRUE)
  colnames(s) <- paste0("sp", seq_len(ncol(s)))
  nd <- cbind(as.data.frame(s), ref_profile[rep(1, length(x)), , drop = FALSE])
  nd$restless_often <- restless
  nd
}
pred_lp_x <- function(nd) {
  X <- model.matrix(delete.response(terms(fit_gx)), nd)
  X <- X[, names(bx), drop = FALSE]
  list(lp = as.numeric(X %*% bx), se = sqrt(rowSums((X %*% Vx) * X)), X = X)
}
ref_strat <- sapply(0:1, function(r) {
  median(ms_rcs$sleep_rcs[ms_rcs$restless_often == r &
                            ms_rcs$sleep_rcs >= 6 & ms_rcs$sleep_rcs <= 8], na.rm = TRUE)
})
strat_curves <- list()
for (r in 0:1) {
  ndr <- mk_new_x(ref_strat[r + 1], r); prr <- pred_lp_x(ndr)
  ndg <- mk_new_x(grid, r); prg <- pred_lp_x(ndg)
  dd_ <- prg$lp - prr$lp
  se_ <- sqrt(pmax(prg$se^2 + prr$se^2 - 2 * as.numeric(prg$X %*% Vx %*% t(prr$X)), 0))
  strat_curves[[as.character(r)]] <- data.frame(
    stratum = ifelse(r == 0, "Restless not frequent", "Restless frequent"),
    restless_often = r, sleep_hours = grid, aPR = exp(dd_),
    ci_lo = exp(dd_ - 1.96 * se_), ci_hi = exp(dd_ + 1.96 * se_),
    ref_median_h = ref_strat[r + 1], n = sum(ms_sp$restless_often == r)
  )
}
strat_curves <- bind_rows(strat_curves)
write.csv(strat_curves, file.path(dir_results, "table2i_rcs_restless.csv"), row.names = FALSE)
write.csv(data.frame(
  test = "spline(sleep_hours) x restless_often (3 df)",
  chisq = Wx, df = length(int_terms), p = px,
  n = nrow(ms_sp), note = "joint Wald with GEE robust vcov; spline terms sp1-sp3 interacted with restless_often"
), file.path(dir_results, "table2i_rcs_restless_test.csv"), row.names = FALSE)

ms_sub <- ms %>% mutate(
  sex_f = as.integer(female == 1),
  age70 = as.integer(age >= 70),
  edu_mid = as.integer(edu3 != "Primary or below"),
  adl_any = as.integer(adl4 >= 1),
  chronic_n = hibpe + diabe + hearte + stroke + cancre + lunge + arthre,
  chronic2 = as.integer(chronic_n >= 2)
)
sub_defs <- list(
  list(var = "sex_f", label = "Sex", lv0 = "Male", lv1 = "Female", drop = "female"),
  list(var = "age70", label = "Age", lv0 = "60-69 y", lv1 = ">=70 y", drop = NULL),
  list(var = "edu_mid", label = "Education", lv0 = "Primary or below", lv1 = "Middle school or above", drop = "edu3"),
  list(var = "adl_any", label = "ADL limitations", lv0 = "0", lv1 = ">=1", drop = "adl4"),
  list(var = "chronic2", label = "Chronic conditions", lv0 = "0-1", lv1 = ">=2", drop = NULL)
)
sub_rows <- list()
for (s in sub_defs) {
  covs_adj <- setdiff(covs_full, s$drop)
  d <- ms_sub %>% arrange(uid, wave)
  f <- as.formula(paste("y ~ joint_phenotype_main *", s$var, "+ factor(wave) +",
                        paste(covs_adj, collapse = " + ")))
  fit <- try(geeglm(f, data = d, id = uid_int, waves = wave, family = poisson(link = "log"),
                    corstr = "exchangeable", std.err = "san.se"), silent = TRUE)
  if (inherits(fit, "try-error")) {
    sub_rows[[s$var]] <- data.frame(subgroup = s$label, level = c(s$lv0, s$lv1),
      n = NA, events = NA, aPR = NA, ci_lo = NA, ci_hi = NA, p_interaction = NA,
      note = "model failed")
    next
  }
  bb <- coef(fit); VV <- vcov(fit)
  main <- "joint_phenotype_mainShort+restless"
  int  <- paste0(main, ":", s$var)
  est0 <- bb[main]; est1 <- bb[main] + bb[int]
  se0 <- sqrt(VV[main, main])
  se1 <- sqrt(VV[main, main] + VV[int, int] + 2 * VV[main, int])
  int_terms_s <- grep(paste0("^joint_phenotype_main.*:", s$var, "$"), names(bb), value = TRUE)
  Ws <- as.numeric(t(bb[int_terms_s]) %*% solve(VV[int_terms_s, int_terms_s]) %*% bb[int_terms_s])
  ps <- pchisq(Ws, length(int_terms_s), lower.tail = FALSE)
  for (k in 0:1) {
    lv <- if (k == 0) s$lv0 else s$lv1
    est <- if (k == 0) est0 else est1
    se  <- if (k == 0) se0 else se1
    nn <- sum(d[[s$var]] == k); ev <- sum(d$y[d[[s$var]] == k])
    sub_rows[[paste(s$var, k)]] <- data.frame(
      subgroup = s$label, level = lv, n = nn, events = ev,
      aPR = exp(est), ci_lo = exp(est - 1.96 * se), ci_hi = exp(est + 1.96 * se),
      p_interaction = ps,
      note = ifelse(nn < 100 | ev < 20, "small cell: descriptive only", "exploratory")
    )
  }
}
sub_out <- bind_rows(sub_rows)
write.csv(sub_out, file.path(dir_results, "table2j_subgroups.csv"), row.names = FALSE)

mk_sub_reduced <- function(var, covs_adj) {
  f <- as.formula(paste("y ~ joint_phenotype_main *", var, "+ wave_f +",
                        paste(covs_adj, collapse = " + ")))
  fit <- try(geeglm(f, data = ms_sub2, id = uid_int, waves = wave,
                    family = poisson(link = "log"), corstr = "exchangeable", std.err = "san.se"),
             silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  bb <- coef(fit); VV <- vcov(fit)
  main <- "joint_phenotype_mainShort+restless"; int <- paste0(main, ":", var)
  est0 <- bb[main]; est1 <- bb[main] + bb[int]
  se0 <- sqrt(VV[main, main]); se1 <- sqrt(VV[main, main] + VV[int, int] + 2 * VV[main, int])
  its <- grep(paste0("^joint_phenotype_main.*:", var, "$"), names(bb), value = TRUE)
  Ws <- as.numeric(t(bb[its]) %*% solve(VV[its, its]) %*% bb[its])
  ps <- pchisq(Ws, length(its), lower.tail = FALSE)
  list(est = c(est0, est1), se = c(se0, se1), p = ps)
}
ms_sub2 <- ms_sub %>% mutate(wave_f = factor(wave, levels = c(1,2,3)))
reduced <- list()
for (spec in list(
  list(var = "age70", label = "Age", drop = "age"),
  list(var = "chronic2", label = "Chronic conditions",
       drop = c("hibpe","diabe","hearte","stroke","cancre","lunge","arthre")))) {
  covs_adj <- setdiff(covs_full, spec$drop)
  rr <- mk_sub_reduced(spec$var, covs_adj)
  if (is.null(rr)) next
  for (k in 0:1) {
    lv <- if (k == 0) ifelse(spec$var == "age70", "60-69 y", "0-1") else ifelse(spec$var == "age70", ">=70 y", ">=2")
    nn <- sum(ms_sub2[[spec$var]] == k); ev <- sum(ms_sub2$y[ms_sub2[[spec$var]] == k])
    reduced[[paste(spec$var, k)]] <- data.frame(
      subgroup = spec$label, level = lv, n = nn, events = ev,
      aPR = exp(rr$est[k + 1]), ci_lo = exp(rr$est[k + 1] - 1.96 * rr$se[k + 1]),
      ci_hi = exp(rr$est[k + 1] + 1.96 * rr$se[k + 1]),
      p_interaction = rr$p, note = "sensitivity: stratifying variable removed from adjustment set")
  }
}
write.csv(bind_rows(reduced), file.path(dir_results, "table2j_subgroups_reduced.csv"), row.names = FALSE)

fit_gee_rcs <- function(d, knots, tag) {
  s <- rcspline.eval(d$sleep_x, knots = knots, inclx = TRUE)
  colnames(s) <- paste0("sp", seq_len(ncol(s)))
  dd <- bind_cols(d, as.data.frame(s)) %>% arrange(uid, wave)
  f <- as.formula(paste("y ~", paste(colnames(s), collapse = " + "),
                        "+ restless_often + wave_f +", paste(covs_full, collapse = " + ")))
  fit <- geeglm(f, data = dd, id = uid_int, waves = wave, family = poisson(link = "log"),
                corstr = "exchangeable", std.err = "san.se")
  b <- coef(fit); V <- vcov(fit)
  mk <- function(x, restless = 0) {
    ss <- rcspline.eval(x, knots = knots, inclx = TRUE); colnames(ss) <- colnames(s)
    nd <- cbind(as.data.frame(ss), ref_profile[rep(1, length(x)), , drop = FALSE])
    nd$restless_often <- restless; nd
  }
  pred <- function(nd) {
    X <- model.matrix(delete.response(terms(fit)), nd); X <- X[, names(b), drop = FALSE]
    list(lp = as.numeric(X %*% b), se = sqrt(rowSums((X %*% V) * X)), X = X)
  }
  pr_ref <- pred(mk(ref_all)); pr_grid <- pred(mk(grid))
  diff <- pr_grid$lp - pr_ref$lp
  se_d <- sqrt(pmax(pr_grid$se^2 + pr_ref$se^2 - 2 * as.numeric(pr_grid$X %*% V %*% t(pr_ref$X)), 0))
  nl <- colnames(s)[-1]
  W <- as.numeric(t(b[nl]) %*% solve(V[nl, nl]) %*% b[nl])
  list(curve = data.frame(tag = tag, sleep_hours = grid, aPR = exp(diff),
                          ci_lo = exp(diff - 1.96 * se_d), ci_hi = exp(diff + 1.96 * se_d),
                          n = nrow(d), events = sum(d$y)),
       test = data.frame(tag = tag, n = nrow(d), events = sum(d$y), ref_median_h = ref_all,
                         df_nonlinear = length(nl), chisq_nonlinear = W,
                         p_nonlinear = pchisq(W, length(nl), lower.tail = FALSE)))
}
ms_3node <- ms_sp %>% select(-sp1, -sp2, -sp3) %>%
  mutate(sleep_x = sleep_rcs, wave_f = factor(wave, levels = c(1,2,3)))
knots3 <- as.numeric(quantile(ms_3node$sleep_x, c(.10, .50, .90)))
r3 <- fit_gee_rcs(ms_3node, knots3, "3-node (10/50/90 pct)")
write.csv(r3$curve, file.path(dir_results, "table2h_rcs_3node.csv"), row.names = FALSE)
write.csv(r3$test, file.path(dir_results, "table2h_rcs_3node_test.csv"), row.names = FALSE)

ms_trunc <- ms %>% filter(!is.na(sleep_hours)) %>%
  mutate(sleep_x = pmin(pmax(sleep_hours, 0.5), 12),
         wave_f = factor(wave, levels = c(1,2,3)))
knots_tr <- as.numeric(quantile(ms_trunc$sleep_x, c(.05, .35, .65, .95)))
rt <- fit_gee_rcs(ms_trunc, knots_tr, "0/>12 h truncated to 0.5/12 h")
write.csv(rt$curve, file.path(dir_results, "table2h_rcs_truncated.csv"), row.names = FALSE)
write.csv(rt$test, file.path(dir_results, "table2h_rcs_truncated_test.csv"), row.names = FALSE)

dist <- ms_rcs %>% mutate(bin = floor(sleep_rcs * 2) / 2) %>%
  count(wave, bin, name = "n")
write.csv(dist, file.path(dir_results, "table2l_rcs_distribution.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(dir_analysis, "sessionInfo_05_rcs.txt"))
cat("=== 05 完成 ===\n")
print(bind_rows(wave_tests, pooled_test)); print(sub_out)
cat("restless x spline interaction P =", px, "\n")
