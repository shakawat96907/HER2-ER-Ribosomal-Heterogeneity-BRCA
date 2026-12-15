suppressPackageStartupMessages({
  library(dplyr); library(rms); library(ragg); library(officer); library(flextable)
})

res9 <- readRDS("results/rds/09_lasso_cox_nomogram.rds")
merged_meta <- res9$merged_meta
dd <- datadist(merged_meta); options(datadist = "dd")
cph_mod <- cph(Surv(OS_TIME, OS_EVENT) ~ LASSO_Risk + Cohort, data = merged_meta, x = TRUE, y = TRUE, surv = TRUE, time.inc = 36)

# Re-render standalone Nomogram with clean tick spacing (0.95 down to 0.50 by 0.05/0.10)
agg_tiff("results/figures/Supplementary_Figure_S2_Clinical_Nomogram.tiff", width = 12.5, height = 6.5, units = "in", res = 1000, compression = "lzw")
surv_fn <- Survival(cph_mod)
nom <- nomogram(cph_mod,
                fun = list(function(x) surv_fn(36, x), function(x) surv_fn(60, x)),
                fun.at = list(c(0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50), c(0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30)),
                funlabel = c("3-Year Survival Prob.", "5-Year Survival Prob."), lp = FALSE)
plot(nom, xfrac = 0.28)
dev.off()

agg_png("results/figures/SuppFigureS2_Word.png", width = 12.5, height = 6.5, units = "in", res = 300)
plot(nom, xfrac = 0.28)
dev.off()

# Format Three-Line Table 8 & Save Step 9 Word Draft
tab8 <- read.csv("results/tables/Table8_LASSO_Cox_Prognostic_Signature.csv")
colnames(tab8) <- c("Gene Symbol", "LASSO Coefficient", "Hazard Ratio (exp[coef])")

b_thick <- fp_border(color = "black", width = 1.5); b_thin <- fp_border(color = "black", width = 0.8)
ft8 <- flextable(tab8) |> theme_booktabs() |> font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10.5, part = "all") |> bold(part = "header") |> italic(j = 1, part = "body") |>
  align(align = "center", part = "all") |> padding(padding.top = 6, padding.bottom = 6, padding.left = 16, padding.right = 16, part = "all") |>
  hline_top(border = b_thick, part = "header") |> hline_bottom(border = b_thin, part = "header") |>
  hline_bottom(border = b_thick, part = "body") |> autofit()

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 9: LASSO-Cox Prognostic Model & Clinical Nomogram", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.12 LASSO-Cox Prognostic Modeling and Clinical Nomogram Construction", style = "heading 3")
doc <- body_add_par(doc, "To distill our single-cell ribosomal discoveries into a clinically actionable prognostic biomarker across all 223 verified HER2+/ER+ patients (GSE20685, GSE1456, and GSE25066), 10-fold cross-validated Least Absolute Shrinkage and Selection Operator (LASSO)-penalized Cox proportional hazards regression (glmnet, alpha = 1) was trained on z-score normalized expression of 20 candidate ribosomal, translational, and HER2+/ER+ pathway drivers. Using the optimal penalty parameter (lambda.min), a three-gene ribosomal risk score was formulated (Risk Score = -0.2708 * RPS12 - 0.1668 * RPS3 - 0.0533 * RPS8). Patients were stratified at the cohort median into High-Risk (n = 111) and Low-Risk (n = 112) groups and evaluated via Kaplan-Meier log-rank testing (survminer), time-dependent receiver operating characteristic (ROC) curves at 1, 3, and 5 years (timeROC), and a bootstrap-calibrated multivariable Cox nomogram (rms, B = 200 resamples).", style = "Normal")
doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.9 A Three-Gene Ribosomal LASSO-Cox Signature Predicts Survival and Enables Clinical Nomogram Stratification", style = "heading 3")
doc <- body_add_par(doc, "Applying 10-fold cross-validated LASSO-Cox regression across the 223 HER2+/ER+ breast cancer patients identified a parsimonious three-gene 40S ribosomal prognostic signature comprising RPS12 (LASSO coefficient = -0.2708, HR = 0.7627), RPS3 (-0.1668, HR = 0.8463), and RPS8 (-0.0533, HR = 0.9481) (Figure 9A; Table 8). Stratification at the median LASSO Risk Score demonstrated highly significant clinical separation, with High-Risk patients (n = 111) experiencing a 3.36-fold higher hazard of mortality or relapse compared to Low-Risk patients (n = 112; HR = 3.36, 95% CI: 1.51-7.50, two-sided log-rank p = 1.67e-03) (Figure 9B).", style = "Normal")
doc <- body_add_par(doc, "Time-dependent ROC analysis confirmed consistent predictive accuracy across clinical follow-up horizons, yielding area under the curve (AUC) values of 0.733 at 1 year, 0.681 at 3 years, and 0.699 at 5 years (Figure 9C). Finally, integrating the continuous LASSO Risk Score with clinical cohort covariates into a quantitative prognostic nomogram (Supplementary Figure S2) demonstrated close agreement between nomogram-predicted and observed Kaplan-Meier survival probabilities at both 3 and 5 years upon bootstrap internal validation (Figure 9D).", style = "Normal")

doc <- body_add_fpar(doc, fpar(ftext("Table 8. Three-gene 40S ribosomal prognostic signature derived via 10-fold cross-validated LASSO-Cox regression in HER2+/ER+ breast cancer (n = 223).", fp_text(bold = TRUE, font.size = 12, font.family = "Times New Roman"))))
doc <- body_add_flextable(doc, ft8)
doc <- body_add_fpar(doc, fpar(ftext("Footnote: ", fp_text(bold = TRUE, italic = TRUE, font.size = 9.5, font.family = "Times New Roman")), ftext("Coefficients were estimated at lambda.min using 10-fold cross-validation on cohort-standardized z-scores. Negative coefficients indicate protective prognostic associations (Hazard Ratio < 1).", fp_text(font.size = 9.5, font.family = "Times New Roman"))))

doc <- body_add_par(doc, "Figure 9", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure9_Word.png", width = 7.25, height = 5.27)
doc <- body_add_par(doc, "Figure 9. LASSO-Cox prognostic signature development, survival validation, and nomogram calibration in HER2+/ER+ breast cancer (n = 223). (A) LASSO regression coefficients for the three selected 40S ribosomal subunit genes (RPS12, RPS3, and RPS8). (B) Kaplan-Meier survival curves comparing High-Risk (n = 111) versus Low-Risk (n = 112) patients stratified at the median LASSO Risk Score (two-sided log-rank test). (C) Time-dependent ROC curves and area under the curve (AUC) values for predicting 1-year (0.733), 3-year (0.681), and 5-year (0.699) survival. (D) Bootstrap calibration curves (B = 200) comparing nomogram-predicted versus observed Kaplan-Meier survival probabilities at 3 and 5 years.", style = "Normal")

doc <- body_add_par(doc, "Supplementary Figure S2", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/SuppFigureS2_Word.png", width = 7.0, height = 3.64)
doc <- body_add_par(doc, "Supplementary Figure S2. Quantitative clinical prognostic nomogram integrating the continuous three-gene LASSO Risk Score and cohort baseline to estimate individualized 3-year and 5-year survival probabilities in HER2+/ER+ breast cancer.", style = "Normal")

print(doc, target = "manuscript_drafts/Step9_Methods_Results_Figure9.docx")
message("=== STEP 9 MS WORD DRAFT SAVED! ===")
