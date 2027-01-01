suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(forcats)
})
source("scripts/mc_figure.R")

GE    <- "\u2265"
TIMES <- "\u00d7"
NDASH <- "\u2013"

dir_jnha <- "submission_packages/2026-11-04/01_JNHA"
dir_main <- file.path(dir_jnha, "figures")
dir_supp <- file.path(dir_jnha, "supplementary", "figures")
dir.create(dir_main, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_supp, recursive = TRUE, showWarnings = FALSE)

for (ext in c(".pdf", ".tiff", ".png")) {
  wf <- file.path(dir_supp, paste0("analysis_workflow_actual", ext))
  if (file.exists(wf)) file.remove(wf)
}

export_jnha <- function(p, dest_dir, base_name, w_mm, h_mm) {
  pdf_path  <- file.path(dest_dir, paste0(base_name, ".pdf"))
  tiff_path <- file.path(dest_dir, paste0(base_name, ".tiff"))
  dev_pdf <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else "pdf"
  ggsave(pdf_path, p, width = w_mm, height = h_mm, units = "mm", device = dev_pdf, bg = "white")
  ggsave(tiff_path, p, width = w_mm, height = h_mm, units = "mm", dpi = 600,
         device = "tiff", compression = "lzw", bg = "white")
  cat("Exported", base_name, "(PDF + 600 dpi TIFF)\n")
}

fmtp  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmtci <- function(e, l, h, d = 2) ifelse(is.na(e), "", sprintf(paste0("%.", d, "f (%.", d, "f", NDASH, "%.", d, "f)"), e, l, h))

W1 <- 180; H1 <- 155
f1 <- mc_font(W1)

flow <- read.csv("results/analysis/tableS1_sample_flow.csv", stringsAsFactors = FALSE)
g  <- function(w, s) flow$n[flow$wave == w & flow$step == s]
gx <- function(s) flow$n[flow$step == s]

bx_x <- c(2.10, 3.04, 3.98)
boxes <- data.frame(
  x = rep(bx_x, each = 3),
  y = rep(c(3, 2, 1), times = 3),
  lab = c(
    sprintf("%s\naged %s60 y", format(g(1, "age_ge60"), big.mark = ","), GE),
    sprintf("%s\noutcome +\nphenotype", format(g(1, "both_measurable"), big.mark = ",")),
    sprintf("%s\ncomplete\ncovariates", format(g(1, "complete_main_covariates"), big.mark = ",")),
    sprintf("%s\naged %s60 y", format(g(2, "age_ge60"), big.mark = ","), GE),
    sprintf("%s\noutcome +\nphenotype", format(g(2, "both_measurable"), big.mark = ",")),
    sprintf("%s\ncomplete\ncovariates", format(g(2, "complete_main_covariates"), big.mark = ",")),
    sprintf("%s\naged %s60 y", format(g(3, "age_ge60"), big.mark = ","), GE),
    sprintf("%s\noutcome +\nphenotype", format(g(3, "both_measurable"), big.mark = ",")),
    sprintf("%s\ncomplete\ncovariates", format(g(3, "complete_main_covariates"), big.mark = ","))
  )
)
rowlab <- data.frame(
  x = 0.02, y = c(3, 2, 1),
  lab = c(paste0("Aged ", GE, "60 y"),
          "Possible sarcopenia\n+ sleep phenotype",
          "Complete main\ncovariates")
)
head_df <- data.frame(x = bx_x, y = 3.58, lab = c("2011", "2013", "2015"))
arr <- data.frame(
  x = rep(bx_x, 2), xend = rep(bx_x, 2),
  y = c(rep(2.72, 3), rep(1.72, 3)),
  yend = c(rep(2.28, 3), rep(1.28, 3))
)
side <- data.frame(
  x = 5.65, y = c(2.45, 1.55, 0.65),
  lab = c(
    sprintf("Pooled GEE\n%s person-waves\n(%s persons)",
            format(gx("gee_person_wave_union"), big.mark = ","),
            format(gx("gee_unique_persons"), big.mark = ",")),
    sprintf("Three-wave outcome +\nphenotype: %s",
            format(gx("persons_3waves"), big.mark = ",")),
    sprintf("Three-wave complete\ncovariates: %s",
            format(gx("persons_3waves_cov_complete"), big.mark = ","))
  )
)
pA <- ggplot() +
  geom_rect(data = boxes, aes(xmin = x - 0.42, xmax = x + 0.42, ymin = y - 0.27, ymax = y + 0.27),
            fill = "white", colour = "grey20", linewidth = 0.35) +
  geom_text(data = boxes, aes(x, y, label = lab), size = 2.40, lineheight = 0.94, colour = "grey10") +
  geom_segment(data = arr, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(1.3, "mm")), linewidth = 0.35, colour = "grey25") +
  geom_text(data = rowlab, aes(x, y, label = lab), hjust = 0, size = 2.42, lineheight = 0.94, colour = "grey10") +
  geom_text(data = head_df, aes(x, y, label = lab), fontface = "bold", size = 2.7, colour = "grey10") +
  geom_rect(data = side, aes(xmin = x - 0.93, xmax = x + 0.93, ymin = y - 0.31, ymax = y + 0.31),
            fill = "grey97", colour = "grey35", linewidth = 0.32) +
  geom_text(data = side, aes(x, y, label = lab), size = 2.42, lineheight = 0.94, colour = "grey10") +
  geom_segment(aes(x = 4.44, xend = 4.69, y = 1.0, yend = 1.0),
               arrow = arrow(length = unit(1.3, "mm")), linewidth = 0.35, colour = "grey25") +
  coord_cartesian(xlim = c(0, 6.65), ylim = c(0.32, 3.74), clip = "off") +
  theme_void(base_family = .mc_family()) +
  theme(plot.margin = margin(1, 1, 1, 1, "mm"))

pd <- read.csv("results/analysis/fig1b_phenotype_distribution.csv", stringsAsFactors = FALSE)
pd$joint_phenotype <- factor(pd$joint_phenotype,
  levels = c("Reference", "Short only", "Restless only", "Short+restless", "Long only", "Long+restless"))
pd <- pd %>% mutate(
  bar_lab = ifelse(pct >= 11, sprintf("%s\n%.0f%%", format(n, big.mark = ","), pct),
            ifelse(pct >= 5,  sprintf("%s (%.0f%%)", format(n, big.mark = ","), pct), "")),
  lab_col = ifelse(joint_phenotype %in% c("Reference", "Short only", "Long only"), "white", "grey15"),
  lab_sz  = ifelse(pct >= 11, 2.40, 2.05)
)
cols6 <- mc_colors(levels(pd$joint_phenotype))
pB <- ggplot(pd, aes(x = factor(wave, labels = c("2011", "2013", "2015")), y = pct,
                     fill = joint_phenotype)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.25) +
  geom_text(aes(group = joint_phenotype, label = bar_lab, colour = lab_col, size = lab_sz),
            position = position_stack(vjust = 0.5), lineheight = 0.88, show.legend = FALSE) +
  scale_colour_identity() +
  scale_size_identity() +
  scale_fill_manual(values = cols6, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Participants (%)",
       subtitle = sprintf("n = %s / %s / %s",
         format(pd$den[pd$wave == 1][1], big.mark = ","),
         format(pd$den[pd$wave == 2][1], big.mark = ","),
         format(pd$den[pd$wave == 3][1], big.mark = ",")),
       caption = paste0(
         "2011: 2896/780/825/1526/482/90\n",
         "2013: 3090/1156/872/1512/524/112\n",
         "2015: 3660/1237/1095/1872/797/164")) +
  theme_mc(W1) + theme(legend.position = "bottom", legend.text = element_text(size = 7),
                       legend.key.height = unit(2.6, "mm"), legend.key.width = unit(2.6, "mm"),
                       plot.caption = element_text(size = 6.8, hjust = 0, lineheight = 0.92)) +
  guides(fill = guide_legend(ncol = 2, byrow = TRUE))

fr <- read.csv("results/analysis/fig1c_forest.csv", stringsAsFactors = FALSE)
fr$wave <- factor(fr$wave, levels = c("1", "2", "3", "Pooled (GEE)"),
                  labels = c("2011", "2013", "2015", "Pooled (GEE)"))
colw <- mc_colors(c("Wave 1", "Wave 2", "Wave 3", "Pooled (GEE)"))
names(colw) <- c("2011", "2013", "2015", "Pooled (GEE)")
fr$lab <- sprintf(paste0("%.2f (%.2f", NDASH, "%.2f)"), fr$aPR, fr$ci_lo, fr$ci_hi)
pC <- ggplot(fr, aes(x = aPR, y = wave, colour = wave)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.35) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.35, linewidth = 0.55) +
  geom_text(aes(x = 1.34, label = lab), hjust = 0, size = 2.52, colour = "grey15") +
  scale_x_log10(limits = c(0.92, 1.55), breaks = c(0.95, 1.0, 1.05, 1.10, 1.15, 1.20),
                labels = function(x) sprintf("%.2f", x)) +
  scale_colour_manual(values = colw, guide = "none") +
  labs(x = "Adjusted prevalence ratio (log scale)", y = NULL,
       subtitle = "Short sleep + restless vs reference; aPR (95% CI)") +
  theme_mc(W1) + theme(panel.grid.major.y = element_blank(),
                       axis.text.y = element_text(size = f1$tick))

pr <- read.csv("results/analysis/table1b_prevalence.csv", stringsAsFactors = FALSE)
pr$wave_f <- factor(pr$wave, levels = 1:3, labels = c("2011", "2013", "2015"))
pD <- ggplot(pr, aes(x = wave_f, y = prev, colour = wave_f)) +
  geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), size = 0.35, linewidth = 0.55) +
  geom_text(aes(y = ci_hi + 0.6, label = sprintf("%.1f%%", prev)), size = 2.52, colour = "grey15") +
  scale_colour_manual(values = colw[1:3], guide = "none") +
  scale_y_continuous(limits = c(35, 52), breaks = seq(35, 50, 5)) +
  labs(x = NULL, y = "Possible sarcopenia (%)",
       subtitle = sprintf("Denominators: %s / %s / %s",
         format(pr$n[1], big.mark = ","), format(pr$n[2], big.mark = ","), format(pr$n[3], big.mark = ","))) +
  theme_mc(W1)

p1 <- mc_compose(pA, pB, pC, pD, design = "AAB\nCCD",
                 widths = c(1.15, 1.15, 1), heights = c(1, 1.18),
                 width_mm = W1, height_mm = H1, tag = "A", legend = "collect")
export_jnha(p1, dir_main, "fig1_sample_phenotype_main", W1, H1)

W2 <- 180; H2 <- 170
f2 <- mc_font(W2)

rc  <- read.csv("results/analysis/table2f_rcs_pooled.csv")
rt  <- read.csv("results/analysis/table2h_rcs_tests.csv")
rp  <- rt$p_nonlinear[rt$set == "Pooled (GEE)"]
rug <- read.csv("results/analysis/table2l_rcs_distribution.csv") %>%
  filter(bin >= 0.5, bin <= 12) %>%
  group_by(bin) %>% summarise(n = sum(n), .groups = "drop")

p2A <- ggplot(rc, aes(x = sleep_hours, y = aPR)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 7, linetype = "dotted", colour = "grey45", linewidth = 0.35) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = "#384D7A", alpha = 0.16, colour = NA) +
  geom_line(linewidth = 0.75, colour = "#384D7A") +
  geom_segment(data = rug, aes(x = bin, xend = bin, y = 0.905, yend = 0.945),
               inherit.aes = FALSE, colour = "grey35", linewidth = 0.2, alpha = 0.55) +
  scale_y_log10(limits = c(0.90, 1.45), breaks = c(0.9, 1.0, 1.1, 1.2, 1.3, 1.4),
                labels = function(x) sprintf("%.1f", x)) +
  scale_x_continuous(limits = c(0.5, 12), breaks = 1:12) +
  labs(x = "Self-reported sleep duration (h/night)", y = "Adjusted prevalence ratio (log scale)",
       subtitle = sprintf("Reference = 7 h; P for nonlinearity %s", fmtp(rp))) +
  theme_mc(W2) + theme(panel.grid.major.y = element_blank())

rs <- read.csv("results/analysis/table2i_rcs_restless.csv")
it <- read.csv("results/analysis/table2i_rcs_restless_test.csv")
rs$stratum <- factor(rs$stratum, levels = c("Restless not frequent", "Restless frequent"))
levels(rs$stratum) <- c("Not frequent", "Frequent")
colr <- mc_colors(c("Not frequent", "Frequent"))
p2B <- ggplot(rs, aes(x = sleep_hours, y = aPR, colour = stratum, fill = stratum, linetype = stratum)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 7, linetype = "dotted", colour = "grey45", linewidth = 0.35) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = colr, name = NULL) +
  scale_fill_manual(values = colr, name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
  scale_y_log10(limits = c(0.88, 1.60), breaks = c(0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6),
                labels = function(x) sprintf("%.1f", x)) +
  scale_x_continuous(limits = c(0.5, 12), breaks = c(1, 3, 6, 9, 12)) +
  labs(x = "Self-reported sleep duration (h/night)", y = "Adjusted prevalence ratio (log scale)",
       subtitle = sprintf("Spline %s restlessness: P = %s", TIMES, fmtp(it$p[1]))) +
  theme_mc(W2) + theme(legend.position = "bottom", legend.title = element_blank(),
                       legend.text = element_text(size = 7), panel.grid.major.y = element_blank()) +
  guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))

sg <- read.csv("results/analysis/table2j_subgroups.csv", stringsAsFactors = FALSE)
sg$level_clean <- gsub(">=", GE, sg$level, fixed = TRUE)
sg$level_clean <- gsub("-", NDASH, sg$level_clean, fixed = TRUE)
sg$label <- paste0(sg$subgroup, ": ", sg$level_clean)
sg$label <- factor(sg$label, levels = rev(sg$label))
sg <- sg %>% group_by(subgroup) %>%
  mutate(first = row_number() == 1,
         p_lab = ifelse(first, sprintf("P = %s", fmtp(p_interaction)), "")) %>%
  ungroup()
p2C <- ggplot(sg, aes(x = aPR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), colour = "#384D7A", size = 0.3, linewidth = 0.5) +
  geom_text(aes(x = 1.50, label = p_lab), hjust = 0, size = 2.52, colour = "grey20") +
  scale_x_log10(limits = c(0.90, 1.95), breaks = c(0.9, 1.0, 1.1, 1.2, 1.3, 1.4),
                labels = function(x) sprintf("%.1f", x)) +
  labs(x = "Adjusted prevalence ratio (log scale); short sleep + restless vs reference", y = NULL,
       subtitle = "Exploratory subgroups; right column = P for interaction") +
  theme_mc(W2) + theme(panel.grid.major.y = element_blank(),
                       axis.text.y = element_text(size = f2$tick))

p2 <- mc_compose(p2A, p2B, p2C, design = "AAB\nCCC", widths = c(1.15, 1.15, 1),
                 heights = c(1, 1.05), width_mm = W2, height_mm = H2, tag = "A", legend = "keep")
export_jnha(p2, dir_main, "fig2_dose_response", W2, H2)

W3 <- 180; H3 <- 170
f3 <- mc_font(W3)

cp <- read.csv("results/analysis/fig3a_components.csv", stringsAsFactors = FALSE)
cp$outcome_short <- ifelse(grepl("grip", cp$outcome), "Low grip strength", "Slow chair stand")
cp$outcome_short <- factor(cp$outcome_short, levels = c("Low grip strength", "Slow chair stand"))
cp$wave <- factor(cp$wave, levels = c("Wave 1", "Wave 2", "Wave 3", "Pooled (GEE)"),
                  labels = c("2011", "2013", "2015", "Pooled (GEE)"))
cp$lab <- sprintf(paste0("%.2f (%.2f", NDASH, "%.2f)"), cp$aPR, cp$ci_lo, cp$ci_hi)
p3A <- ggplot(cp, aes(x = aPR, y = fct_rev(wave), colour = wave)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.32, linewidth = 0.5) +
  geom_text(aes(x = 1.55, label = lab), hjust = 0, size = 2.52, colour = "grey15") +
  facet_wrap(~ outcome_short, ncol = 1, scales = "free_y") +
  scale_x_log10(limits = c(0.90, 1.85), breaks = c(0.9, 1.0, 1.1, 1.2, 1.3, 1.4),
                labels = function(x) sprintf("%.1f", x)) +
  scale_colour_manual(values = colw, guide = "none") +
  labs(x = "Adjusted prevalence ratio (log scale)", y = NULL,
       subtitle = "Short sleep + restless vs reference; aPR (95% CI)") +
  theme_mc(W3) + theme(panel.grid.major.y = element_blank(),
                       strip.text = element_text(size = f3$axis, face = "bold"),
                       axis.text.y = element_text(size = f3$tick))

rr <- read.csv("results/analysis/fig3b_reri.csv", stringsAsFactors = FALSE)
rr$sample <- factor(rr$sample, levels = c("Wave 1", "Wave 2", "Wave 3", "Pooled (cluster bootstrap by uid)"),
                    labels = c("2011", "2013", "2015", "Pooled"))
rr$measure <- factor(rr$measure, levels = c("RERI", "AP"))
rr$row <- factor(paste0(rr$measure, ": ", rr$sample),
  levels = c(paste0("RERI: ", c("2011", "2013", "2015", "Pooled")),
             paste0("AP: ",   c("2011", "2013", "2015", "Pooled"))))
rr$lab <- sprintf("%.2f (%.2f, %.2f)", rr$est, rr$lo, rr$hi)
rt3 <- read.csv("results/analysis/table3_reri.csv", stringsAsFactors = FALSE)
pool_row <- rt3[rt3$sample == "Pooled (cluster bootstrap by uid)", ]
mult_lab <- sprintf(paste0("Multiplicative RR for short sleep + restless: %.2f (%.2f", NDASH, "%.2f)"),
                    pool_row$mult_RR[1], pool_row$mult_lo[1], pool_row$mult_hi[1])
p3B <- ggplot(rr, aes(x = est, y = fct_rev(row))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#384D7A", size = 0.3, linewidth = 0.5) +
  geom_text(aes(x = 0.22, label = lab), hjust = 0, size = 2.52, colour = "grey15") +
  scale_x_continuous(limits = c(-0.45, 0.65), breaks = seq(-0.4, 0.6, 0.2)) +
  labs(x = "Estimate (RR scale)", y = NULL,
       subtitle = "Bootstrap 95% CI (2,000 replicates); 0 = no additive interaction",
       caption = mult_lab) +
  theme_mc(W3) + theme(panel.grid.major.y = element_blank(),
                       plot.caption = element_text(size = 7, hjust = 0))

pp <- read.csv("results/analysis/fig3c_transition.csv", stringsAsFactors = FALSE)
pp$status <- factor(pp$status, levels = c("Stable negative", "Incident", "Reversal", "Stable positive"))
pp$joint_phenotype_main <- factor(pp$joint_phenotype_main,
  levels = c("Reference", "Short only", "Restless only", "Short+restless", "Long"))
pp$lab_col <- ifelse(pp$status %in% c("Reversal", "Stable positive"), "white", "grey15")
col4 <- mc_colors(levels(pp$status))
p3C <- ggplot(pp, aes(x = joint_phenotype_main, y = 100 * prob, fill = status)) +
  geom_col(width = 0.68, colour = "white", linewidth = 0.25) +
  geom_text(aes(group = status, label = ifelse(100 * prob >= 6, sprintf("%.1f", 100 * prob), ""), colour = lab_col),
            position = position_stack(vjust = 0.5), size = 2.52, show.legend = FALSE) +
  scale_colour_identity() +
  scale_fill_manual(values = col4, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(labels = c("Reference", "Short only", "Restless only", "Short+restless", "Long")) +
  labs(x = "Baseline joint sleep phenotype", y = "Predicted probability (%)",
       subtitle = "Reference covariate profile; four-state transitions") +
  theme_mc(W3) + theme(legend.position = "bottom", legend.text = element_text(size = 7),
                       axis.text.x = element_text(angle = 20, hjust = 1)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

p3 <- mc_compose(p3A, p3B, p3C, design = "AAAA\nBBCC", widths = c(1, 1, 1, 1),
                 heights = c(1.15, 1), width_mm = W3, height_mm = H3, tag = "A", legend = "keep")
export_jnha(p3, dir_main, "fig3_components_transition", W3, H3)

miss <- read.csv("results/analysis/tableS1_missingness.csv", stringsAsFactors = FALSE)
miss$wave_f <- factor(miss$wave, levels = 1:3, labels = c("2011", "2013", "2015"))
lab_map <- c(
  low_chair = "Slow chair stand", low_grip = "Low grip strength", bmi = "BMI",
  possible_sarcopenia_B = "Possible sarcopenia (modified)", waist_cm = "Waist circumference",
  cesd9 = "CES-D-9", joint_phenotype_main = "Joint sleep phenotype", sleep_hours = "Sleep duration",
  restless = "Sleep restlessness", diabe = "Diabetes", hearte = "Heart disease", hibpe = "Hypertension",
  cancre = "Cancer", lunge = "Lung disease", stroke = "Stroke", arthre = "Arthritis",
  adl4 = "ADL limitations", drink_ever = "Ever drinking", smoke_ever = "Ever smoking",
  marital = "Marital status", female = "Sex", education = "Education", age = "Age"
)
miss$variable <- ifelse(miss$variable %in% names(lab_map), lab_map[miss$variable], miss$variable)
miss$variable <- fct_reorder(miss$variable, miss$pct_missing, .fun = max)
pS1 <- ggplot(miss, aes(x = wave_f, y = variable, fill = pct_missing)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f", pct_missing), colour = pct_missing > 15), size = 2.52) +
  scale_colour_manual(values = c(`FALSE` = "grey15", `TRUE` = "white"), guide = "none") +
  scale_fill_gradient(low = "#F2F2F2", high = "#384D7A", name = "Missing (%)") +
  labs(x = NULL, y = NULL, subtitle = paste0("Percentage missing among participants aged ", GE, "60 years")) +
  guides(fill = guide_colourbar(raster = FALSE)) +
  theme_mc(180) + theme(panel.grid = element_blank(), axis.ticks = element_blank())
export_jnha(pS1, dir_supp, "figS1_missingness", 180, 145)

d2 <- read.csv("results/analysis/tableS3_long_restless.csv", stringsAsFactors = FALSE) %>%
  filter(grepl("^S8a", sensitivity), wave == "Pooled (GEE)")
d2$contrast <- factor(d2$contrast,
  levels = c("Short only", "Restless only", "Short+restless", "Long only", "Long+restless"))
d2$lab <- fmtci(d2$aPR, d2$ci_lo, d2$ci_hi)
pS2 <- ggplot(d2, aes(x = aPR, y = fct_rev(contrast))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), colour = "#384D7A", size = 0.32, linewidth = 0.5) +
  geom_text(aes(x = 1.45, label = lab), hjust = 0, size = 2.52, colour = "grey15") +
  scale_x_log10(limits = c(0.80, 1.75), breaks = c(0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4),
                labels = function(x) sprintf("%.1f", x)) +
  labs(x = "Adjusted prevalence ratio (log scale)", y = NULL,
       subtitle = paste0("Six-category model, pooled GEE; reference = 6", NDASH, "8 h without frequent restlessness")) +
  theme_mc(180) + theme(panel.grid.major.y = element_blank())
export_jnha(pS2, dir_supp, "figS2_six_category", 180, 95)

dA <- read.csv("results/analysis/tableS4_definitions.csv", stringsAsFactors = FALSE) %>%
  filter(wave == "Pooled (GEE)", contrast == "Short+restless") %>%
  mutate(def = ifelse(grepl("^S1", sensitivity), "Definition A: grip, chair, or gait <1.0 m/s",
               ifelse(grepl("^S3", sensitivity), "Definition F: grip, chair, or gait <0.8 m/s", sensitivity)))
dC <- read.csv("results/analysis/table3_components.csv", stringsAsFactors = FALSE) %>%
  filter(grepl("grip", outcome), wave == "Pooled (GEE)") %>%
  mutate(def = "Low grip strength alone")
d3 <- bind_rows(
  dA %>% select(def, aPR, ci_lo, ci_hi),
  dC %>% select(def, aPR, ci_lo, ci_hi)
) %>% mutate(
  def = factor(def, levels = c("Definition A: grip, chair, or gait <1.0 m/s",
                               "Low grip strength alone",
                               "Definition F: grip, chair, or gait <0.8 m/s")),
  lab = fmtci(aPR, ci_lo, ci_hi)
)
pS3 <- ggplot(d3, aes(x = aPR, y = fct_rev(def))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), colour = "#384D7A", size = 0.32, linewidth = 0.5) +
  geom_text(aes(x = 1.24, label = lab), hjust = 0, size = 2.52, colour = "grey15") +
  scale_x_log10(limits = c(0.98, 1.38), breaks = c(1.0, 1.1, 1.2, 1.3),
                labels = function(x) sprintf("%.1f", x)) +
  labs(x = "Adjusted prevalence ratio (log scale)", y = NULL,
       subtitle = "Pooled GEE; short sleep + restless vs reference") +
  theme_mc(180) + theme(panel.grid.major.y = element_blank())
export_jnha(pS3, dir_supp, "figS3_definitions", 180, 85)

cc <- read.csv("results/analysis/table2_main.csv", stringsAsFactors = FALSE) %>%
  filter(wave == "Pooled (GEE)", contrast == "Short+restless", model == "Model 3") %>%
  mutate(method = "Complete case") %>% select(method, aPR, ci_lo, ci_hi)
mi <- read.csv("results/analysis/tableS5_mi.csv", stringsAsFactors = FALSE) %>%
  filter(wave == "Pooled (GEE)", contrast == "Short+restless") %>%
  mutate(method = "Multiple imputation") %>% select(method, aPR, ci_lo, ci_hi)
d4 <- bind_rows(cc, mi) %>%
  mutate(method = factor(method, levels = c("Complete case", "Multiple imputation")),
         lab = fmtci(aPR, ci_lo, ci_hi))
pS4 <- ggplot(d4, aes(x = aPR, y = fct_rev(method))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.35) +
  geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), colour = "#384D7A", size = 0.35, linewidth = 0.55) +
  geom_text(aes(x = 1.16, label = lab), hjust = 0, size = 2.52, colour = "grey15") +
  scale_x_log10(limits = c(0.95, 1.30), breaks = c(1.0, 1.1, 1.2),
                labels = function(x) sprintf("%.1f", x)) +
  labs(x = "Adjusted prevalence ratio (log scale)", y = NULL,
       subtitle = "Pooled association, short sleep + restless vs reference") +
  theme_mc(180) + theme(panel.grid.major.y = element_blank())
export_jnha(pS4, dir_supp, "figS4_mi", 180, 80)

cat("=== All JNHA figures exported cleanly ===\n")
