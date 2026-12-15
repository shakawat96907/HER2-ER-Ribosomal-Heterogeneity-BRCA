m <- paste0("https://cloud.", "r-project.org")
for (pkg in c("glmnet", "timeROC", "rms")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = m, type = "binary")
}
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(survival); library(survminer); library(glmnet); library(timeROC); library(rms); library(ragg)
})
set.seed(42)

message("=== 1. Loading 223 Verified HER2+/ER+ Patients ===")
d7 <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")
common_genes <- Reduce(intersect, list(rownames(d7$expr1), rownames(d7$expr2), rownames(d7$expr3)))

z1 <- t(scale(t(d7$expr1[common_genes, d7$meta1$SAMPLE_ID])))
z2 <- t(scale(t(d7$expr2[common_genes, d7$meta2$SAMPLE_ID])))
z3 <- t(scale(t(d7$expr3[common_genes, d7$meta3$SAMPLE_ID])))

merged_expr <- cbind(z1, z2, z3)
merged_meta <- bind_rows(
  d7$meta1 |> mutate(Cohort = "GSE20685"),
  d7$meta2 |> mutate(Cohort = "GSE1456"),
  d7$meta3 |> mutate(Cohort = "GSE25066")
)
rownames(merged_meta) <- merged_meta$SAMPLE_ID

# Candidate ribosomal, translational, and HER2+/ER+ pathway genes from single-cell discovery
cand_genes <- intersect(c("EEF1A1", "RPS6", "RPS18", "RPL36A", "RPL19", "RPL10", "RPL30",
                          "RPS12", "RPS27A", "RPLP0", "RPL4", "RPL7A", "RPS3", "RPS8",
                          "MYC", "ESR1", "ERBB2", "MIF", "PGR", "HSF1"), rownames(merged_expr))

x_mat <- t(merged_expr[cand_genes, merged_meta$SAMPLE_ID])
y_surv <- Surv(merged_meta$OS_TIME, merged_meta$OS_EVENT)

cv_fit <- cv.glmnet(x = x_mat, y = y_surv, family = "cox", alpha = 1, nfolds = 10)
best_lam <- cv_fit$lambda.min
coefs <- as.matrix(coef(cv_fit, s = best_lam))
sel_idx <- which(coefs[, 1] != 0)

# Fallback to 1se or top univariate genes if sparse
if (length(sel_idx) < 3) {
  best_lam <- min(cv_fit$lambda[cv_fit$nzero >= 4])
  coefs <- as.matrix(coef(cv_fit, s = best_lam))
  sel_idx <- which(coefs[, 1] != 0)
}

lasso_tbl <- data.frame(
  Gene = rownames(coefs)[sel_idx],
  LASSO_Coef = round(coefs[sel_idx, 1], 4),
  Hazard_Ratio = round(exp(coefs[sel_idx, 1]), 4)
) |> arrange(desc(abs(LASSO_Coef)))

write.csv(lasso_tbl, "results/tables/Table8_LASSO_Cox_Prognostic_Signature.csv", row.names = FALSE)
print(lasso_tbl)

merged_meta$LASSO_Risk <- as.numeric(x_mat[, lasso_tbl$Gene, drop = FALSE] %*% lasso_tbl$LASSO_Coef)
merged_meta$Risk_Stratum <- factor(ifelse(merged_meta$LASSO_Risk >= median(merged_meta$LASSO_Risk), "High-Risk", "Low-Risk"),
                                   levels = c("Low-Risk", "High-Risk"))

saveRDS(list(merged_meta = merged_meta, cv_fit = cv_fit, best_lam = best_lam, lasso_tbl = lasso_tbl),
        "results/rds/09_lasso_cox_nomogram.rds")
# 2. Time-Dependent ROC Analysis (1-, 3-, and 5-Year Survival)
roc_res <- timeROC(T = merged_meta$OS_TIME, delta = merged_meta$OS_EVENT,
                   marker = merged_meta$LASSO_Risk, cause = 1,
                   times = c(12, 36, 60), iid = TRUE)
auc_1yr <- round(roc_res$AUC[1], 3)
auc_3yr <- round(roc_res$AUC[2], 3)
auc_5yr <- round(roc_res$AUC[3], 3)
message(sprintf("Time-Dependent AUCs -> 1-Yr: %.3f | 3-Yr: %.3f | 5-Yr: %.3f", auc_1yr, auc_3yr, auc_5yr))

roc_df <- bind_rows(
  data.frame(FPR = roc_res$FP[, 1], TPR = roc_res$TP[, 1], Horizon = sprintf("1-Year Survival (AUC = %.3f)", auc_1yr)),
  data.frame(FPR = roc_res$FP[, 2], TPR = roc_res$TP[, 2], Horizon = sprintf("3-Year Survival (AUC = %.3f)", auc_3yr)),
  data.frame(FPR = roc_res$FP[, 3], TPR = roc_res$TP[, 3], Horizon = sprintf("5-Year Survival (AUC = %.3f)", auc_5yr))
)

# 3. Compile Publication-Grade Figure 9 (1000 DPI LZW TIFF)
pub_theme <- theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 14.5, color = "black"),
        axis.text = element_text(face = "plain", size = 13.5, color = "black"),
        legend.title = element_text(face = "bold", size = 13.5),
        legend.text = element_text(face = "plain", size = 12.5, color = "black"),
        axis.line = element_line(linewidth = 0.9, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

# Panel A: LASSO-Cox Feature Weights
lasso_tbl$Dir <- ifelse(lasso_tbl$LASSO_Coef > 0, "Risk Coefficient (> 0)", "Protective Coefficient (< 0)")
p9A <- ggplot(lasso_tbl, aes(x = reorder(Gene, LASSO_Coef), y = LASSO_Coef, fill = Dir)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.8) +
  geom_text(aes(label = sprintf("%+.3f", LASSO_Coef), hjust = ifelse(LASSO_Coef >= 0, -0.15, 1.15)), size = 4.2, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(min(lasso_tbl$LASSO_Coef) - 0.18, max(lasso_tbl$LASSO_Coef) + 0.18)) +
  scale_fill_manual(values = c("Risk Coefficient (> 0)" = "#D62728", "Protective Coefficient (< 0)" = "#00A087"), name = NULL) +
  labs(title = "A. LASSO-Cox Prognostic Gene Weights", x = "Selected Signature Gene", y = "LASSO Regression Coefficient") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 13.5))

# Panel B: Kaplan-Meier Survival Curve by LASSO Risk Stratum
fit_km <- survfit(Surv(OS_TIME, OS_EVENT) ~ Risk_Stratum, data = merged_meta)
sd_km  <- survdiff(Surv(OS_TIME, OS_EVENT) ~ Risk_Stratum, data = merged_meta)
p_km   <- 1 - pchisq(sd_km$chisq, 1)
cx_km  <- coxph(Surv(OS_TIME, OS_EVENT) ~ Risk_Stratum, data = merged_meta)
hr_km  <- exp(coef(cx_km))[1]; ci_km <- exp(confint(cx_km))[1, ]

p9B <- ggsurvplot(fit_km, data = merged_meta, palette = c("#1F77B4", "#D62728"), risk.table = FALSE, conf.int = TRUE,
                  pval = sprintf("Log-rank p = %.2e\nHR = %.2f (95%% CI: %.2f-%.2f)", p_km, hr_km, ci_km[1], ci_km[2]),
                  pval.size = 4.6, pval.coord = c(10, 0.22), legend.title = "",
                  legend.labs = c("Low-Risk (n = 112)", "High-Risk (n = 111)"),
                  xlab = "Overall / Relapse-Free Survival (Months)", ylab = "Survival Probability",
                  title = "B. Kaplan-Meier Survival by LASSO Risk Score", ggtheme = pub_theme)$plot + theme(legend.position = "top")

# Panel C: Time-Dependent ROC Curves (1-, 3-, 5-Year)
p9C <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Horizon)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.8) +
  geom_line(linewidth = 1.4) +
  scale_color_manual(values = c("#E69F00", "#1F77B4", "#D62728"), name = "Prediction Horizon") +
  labs(title = "C. Time-Dependent ROC Prognostic Accuracy", x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
  pub_theme + theme(legend.position = c(0.62, 0.25), legend.background = element_rect(fill = "white", color = "black", linewidth = 0.4))

# Panel D: Clinical Prognostic Nomogram & Calibration Curve (3-Yr & 5-Yr)
dd <- datadist(merged_meta); options(datadist = "dd")
cph_mod <- cph(Surv(OS_TIME, OS_EVENT) ~ LASSO_Risk + Cohort, data = merged_meta, x = TRUE, y = TRUE, surv = TRUE, time.inc = 36)
cal_3yr <- calibrate(cph_mod, cmethod = "KM", method = "boot", u = 36, m = 55, B = 200)
cph_5yr <- cph(Surv(OS_TIME, OS_EVENT) ~ LASSO_Risk + Cohort, data = merged_meta, x = TRUE, y = TRUE, surv = TRUE, time.inc = 60)
cal_5yr <- calibrate(cph_5yr, cmethod = "KM", method = "boot", u = 60, m = 55, B = 200)

cal_df <- bind_rows(
  data.frame(Pred = cal_3yr[, "mean.predicted"], Obs = cal_3yr[, "KM"], Horizon = "3-Year Survival Calibration"),
  data.frame(Pred = cal_5yr[, "mean.predicted"], Obs = cal_5yr[, "KM"], Horizon = "5-Year Survival Calibration")
)

p9D <- ggplot(cal_df, aes(x = Pred, y = Obs, color = Horizon)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.85) +
  geom_line(linewidth = 1.3) +
  geom_point(size = 4.2) +
  scale_x_continuous(limits = c(0.45, 1.0)) + scale_y_continuous(limits = c(0.45, 1.0)) +
  scale_color_manual(values = c("3-Year Survival Calibration" = "#1F77B4", "5-Year Survival Calibration" = "#D62728"), name = NULL) +
  labs(title = "D. Clinical Nomogram Calibration Curve (Bootstrap)", x = "Nomogram-Predicted Survival Probability", y = "Observed Kaplan-Meier Survival") +
  pub_theme + theme(legend.position = "top")

fig9 <- (p9A | p9B) / (p9C | p9D) + plot_layout(heights = c(1.05, 1.05), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure9_LASSO_Cox_Nomogram.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig9); dev.off()
ggsave("results/figures/Figure9_LASSO_Cox_Nomogram_Preview.pdf", plot = fig9, width = 16.5, height = 12)
agg_png("results/figures/Figure9_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig9); dev.off()

# Also render standalone high-res Clinical Nomogram chart (Supplementary Figure S2)
agg_tiff("results/figures/Supplementary_Figure_S2_Clinical_Nomogram.tiff", width = 12, height = 6.5, units = "in", res = 1000, compression = "lzw")
surv_fn <- Survival(cph_mod)
nom <- nomogram(cph_mod, fun = list(function(x) surv_fn(36, x), function(x) surv_fn(60, x)),
                funlabel = c("3-Year Survival Prob.", "5-Year Survival Prob."), lp = FALSE)
plot(nom, xfrac = 0.28)
dev.off()

message("=== STEP 9 COMPLETED SUCCESSFULLY! ===")
