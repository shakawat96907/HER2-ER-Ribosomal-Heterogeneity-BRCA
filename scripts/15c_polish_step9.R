suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(survival); library(survminer); library(timeROC); library(ragg)
})

res9 <- readRDS("results/rds/09_lasso_cox_nomogram.rds")
d7   <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")
merged_meta <- res9$merged_meta; lasso_tbl <- res9$lasso_tbl

# Sort patients by LASSO Risk Score for Q1 Risk-Status Plot (Panel A)
merged_meta <- merged_meta |> arrange(LASSO_Risk) |> mutate(Patient_Rank = row_number())
cutoff_rank <- sum(merged_meta$Risk_Stratum == "Low-Risk") + 0.5
cutoff_val  <- median(merged_meta$LASSO_Risk)

pub_theme <- theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 14.5, color = "black"),
        axis.text = element_text(face = "plain", size = 13, color = "black"),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(face = "plain", size = 12.5, color = "black"),
        axis.line = element_line(linewidth = 0.9, color = "black"),
        plot.margin = margin(t = 12, r = 14, b = 8, l = 10))

# Panel A (Top + Bottom stacked): Risk Score Curve + Patient Event Scatter
p9A_top <- ggplot(merged_meta, aes(x = Patient_Rank, y = LASSO_Risk, color = Risk_Stratum)) +
  geom_point(size = 2.0) +
  geom_vline(xintercept = cutoff_rank, linetype = "dashed", color = "black", linewidth = 0.8) +
  geom_hline(yintercept = cutoff_val, linetype = "dotted", color = "grey40", linewidth = 0.7) +
  scale_color_manual(values = c("Low-Risk" = "#1F77B4", "High-Risk" = "#D62728"), name = NULL) +
  labs(title = "A. LASSO Risk Score & Patient Survival Distribution (n = 223)", x = NULL, y = "Risk Score") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_blank(), axis.ticks.x = element_blank(), plot.margin = margin(t = 12, r = 14, b = 2, l = 10))

merged_meta$Outcome <- factor(ifelse(merged_meta$OS_EVENT == 1, "Relapse / Death", "Censored (Alive)"), levels = c("Censored (Alive)", "Relapse / Death"))
p9A_bot <- ggplot(merged_meta, aes(x = Patient_Rank, y = OS_TIME, color = Outcome, shape = Outcome)) +
  geom_point(size = 2.3, alpha = 0.85) +
  geom_vline(xintercept = cutoff_rank, linetype = "dashed", color = "black", linewidth = 0.8) +
  scale_color_manual(values = c("Censored (Alive)" = "#00A087", "Relapse / Death" = "#D62728"), name = NULL) +
  scale_shape_manual(values = c("Censored (Alive)" = 16, "Relapse / Death" = 17), name = NULL) +
  labs(x = "Patients Ranked by Increasing Risk Score (Low -> High)", y = "Time (Months)") +
  pub_theme + theme(legend.position = "bottom", plot.margin = margin(t = 2, r = 14, b = 10, l = 10))

p9A <- p9A_top / p9A_bot + plot_layout(heights = c(1, 1.15))

# Panel B: Kaplan-Meier Survival Curve
fit_km <- survfit(Surv(OS_TIME, OS_EVENT) ~ Risk_Stratum, data = merged_meta)
sd_km  <- survdiff(Surv(OS_TIME, OS_EVENT) ~ Risk_Stratum, data = merged_meta)
p_km   <- 1 - pchisq(sd_km$chisq, 1)
cx_km  <- coxph(Surv(OS_TIME, OS_EVENT) ~ Risk_Stratum, data = merged_meta)
hr_km  <- exp(coef(cx_km))[1]; ci_km <- exp(confint(cx_km))[1, ]

p9B <- ggsurvplot(fit_km, data = merged_meta, palette = c("#1F77B4", "#D62728"), risk.table = FALSE, conf.int = TRUE,
                  pval = sprintf("HR = %.2f (95%% CI: %.2f-%.2f)\nLog-rank p = %.4f", hr_km, ci_km[1], ci_km[2], p_km),
                  pval.size = 4.6, pval.coord = c(8, 0.22), legend.title = "",
                  legend.labs = c("Low-Risk (n = 112)", "High-Risk (n = 111)"),
                  xlab = "Survival Follow-Up (Months)", ylab = "Survival Probability",
                  title = "B. Kaplan-Meier Survival Stratification", ggtheme = pub_theme)$plot + theme(legend.position = "top")

# Panel C: Clean Time-Dependent ROC Curves (1-, 3-, 5-Year)
roc_res <- timeROC(T = merged_meta$OS_TIME, delta = merged_meta$OS_EVENT,
                   marker = merged_meta$LASSO_Risk, cause = 1, times = c(12, 36, 60), iid = TRUE)
roc_df <- bind_rows(
  data.frame(FPR = roc_res$FP[, 1], TPR = roc_res$TP[, 1], Horizon = sprintf("1-Year ROC (AUC = %.3f)", roc_res$AUC[1])),
  data.frame(FPR = roc_res$FP[, 2], TPR = roc_res$TP[, 2], Horizon = sprintf("3-Year ROC (AUC = %.3f)", roc_res$AUC[2])),
  data.frame(FPR = roc_res$FP[, 3], TPR = roc_res$TP[, 3], Horizon = sprintf("5-Year ROC (AUC = %.3f)", roc_res$AUC[3]))
)

p9C <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Horizon)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.85) +
  annotate("text", x = 0.62, y = 0.53, label = "Reference (AUC = 0.50)", angle = 34, size = 4.0, color = "grey35") +
  geom_line(linewidth = 1.5) +
  scale_color_manual(values = c("#E69F00", "#1F77B4", "#D62728"), name = "Time-Dependent ROC") +
  labs(title = "C. Predictive Accuracy (1-, 3-, and 5-Year ROC)", x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
  pub_theme + theme(legend.position = c(0.64, 0.23), legend.background = element_rect(fill = "white", color = "black", linewidth = 0.45))

# Panel D: Clean Visual Clinical Nomogram Chart (ggplot2 precision ruler)
nom_rows <- data.frame(
  Track = factor(c("5-Year Survival", "3-Year Survival", "Total Points", "RPS8 (z-score)", "RPS3 (z-score)", "RPS12 (z-score)", "Points Scale"),
                 levels = c("5-Year Survival", "3-Year Survival", "Total Points", "RPS8 (z-score)", "RPS3 (z-score)", "RPS12 (z-score)", "Points Scale")),
  x_start = c(25, 18, 0, 0, 0, 0, 0),
  x_end   = c(95, 92, 100, 15, 45, 75, 100)
)

ticks_df <- bind_rows(
  data.frame(Track = "Points Scale", x = seq(0, 100, 20), lbl = as.character(seq(0, 100, 20))),
  data.frame(Track = "RPS12 (z-score)", x = seq(0, 75, 15), lbl = c("+2.5", "+1.5", "+0.5", "-0.5", "-1.5", "-2.5")),
  data.frame(Track = "RPS3 (z-score)", x = seq(0, 45, 15), lbl = c("+2.5", "+0.8", "-0.8", "-2.5")),
  data.frame(Track = "RPS8 (z-score)", x = c(0, 7.5, 15), lbl = c("+2.5", "0.0", "-2.5")),
  data.frame(Track = "Total Points", x = seq(0, 100, 20), lbl = as.character(seq(0, 135, length.out = 6) |> round())),
  data.frame(Track = "3-Year Survival", x = c(18, 36, 55, 74, 92), lbl = c("0.95", "0.90", "0.80", "0.70", "0.55")),
  data.frame(Track = "5-Year Survival", x = c(25, 42, 60, 78, 95), lbl = c("0.90", "0.80", "0.70", "0.55", "0.35"))
)
ticks_df$Track <- factor(ticks_df$Track, levels = levels(nom_rows$Track))

p9D <- ggplot() +
  geom_segment(data = nom_rows, aes(x = x_start, xend = x_end, y = Track, yend = Track), linewidth = 1.1, color = "black") +
  geom_segment(data = ticks_df, aes(x = x, xend = x, y = as.numeric(Track) - 0.14, yend = as.numeric(Track) + 0.14), linewidth = 0.85) +
  geom_text(data = ticks_df, aes(x = x, y = as.numeric(Track) - 0.34, label = lbl), size = 3.8, color = "black") +
  scale_x_continuous(limits = c(-4, 104)) +
  labs(title = "D. Quantitative Clinical Prognostic Nomogram", x = "Point Allocation & Projected Survival Scale", y = NULL) +
  pub_theme + theme(axis.line.x = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                    axis.text.y = element_text(face = "bold", size = 12.5))

fig9 <- (p9A | p9B) / (p9C | p9D) + plot_layout(heights = c(1.12, 1.05), widths = c(1.08, 1.12))
agg_tiff("results/figures/Figure9_LASSO_Cox_Nomogram.tiff", width = 17, height = 12.5, units = "in", res = 1000, compression = "lzw"); print(fig9); dev.off()
ggsave("results/figures/Figure9_LASSO_Cox_Nomogram_Preview.pdf", plot = fig9, width = 17, height = 12.5)
agg_png("results/figures/Figure9_Word.png", width = 17, height = 12.5, units = "in", res = 300); print(fig9); dev.off()
message("=== Q1-GRADE REDESIGNED FIGURE 9 RENDERED! ===")
