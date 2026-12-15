suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(survival); library(survminer); library(metafor); library(ragg); library(officer); library(flextable)
})

d7 <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")
gene_hr <- read.csv("results/tables/TableS11_Ribosomal_Paralog_Hazard_Ratios.csv")
tab6_meta <- read.csv("results/tables/Table6_MultiCohort_Survival_MetaAnalysis.csv")

pub_theme <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13.5, color = "black"),
        axis.text = element_text(face = "plain", size = 12.5, color = "black"),
        legend.title = element_text(face = "bold", size = 12.5),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

gene_hr$Sig <- ifelse(gene_hr$P_value < 0.05, "Significant (p < 0.05)", "Non-Significant (p >= 0.05)")
p8A <- ggplot(gene_hr, aes(x = reorder(Gene, -HR), y = HR, color = Sig)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.8) +
  geom_errorbar(aes(ymin = CI_Low, ymax = CI_High), width = 0.25, linewidth = 0.9) +
  geom_point(size = 4.5) +
  geom_text(aes(y = CI_High + 0.04, label = sprintf("HR=%.2f (p=%.3g)", HR, P_value)), hjust = 0, size = 3.6, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(0.35, 1.95)) +
  scale_color_manual(values = c("Significant (p < 0.05)" = "#00A087", "Non-Significant (p >= 0.05)" = "#7F7F7F"), name = NULL) +
  labs(title = "A. Pooled Cox Survival Impact Across 3 Cohorts (n = 223)", x = "Gene Symbol", y = "Hazard Ratio (95% CI)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 12.5))

make_km <- function(meta, expr, gene, title_txt) {
  df <- meta |> mutate(Expr = as.numeric(expr[gene, SAMPLE_ID]),
                       Group = factor(ifelse(Expr >= median(Expr, na.rm = TRUE), paste0("High ", gene), paste0("Low ", gene)),
                                      levels = c(paste0("Low ", gene), paste0("High ", gene))))
  fit <- survfit(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  sd <- survdiff(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  pval <- 1 - pchisq(sd$chisq, 1)
  cx <- coxph(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  hr <- exp(coef(cx))[1]; ci <- exp(confint(cx))[1, ]
  ggsurvplot(fit, data = df, palette = c("#D62728", "#00A087"), risk.table = FALSE, conf.int = FALSE,
             pval = sprintf("Log-rank p = %.3f\nHR = %.2f (95%% CI: %.2f-%.2f)", pval, hr, ci[1], ci[2]),
             pval.size = 4.2, pval.coord = c(8, 0.20), legend.title = "", legend.labs = levels(df$Group),
             xlab = "Survival Time (Months)", ylab = "Survival Probability", title = title_txt, ggtheme = pub_theme)$plot + theme(legend.position = "top")
}

p8B <- make_km(d7$meta1, d7$expr1, "EEF1A1", "B. EEF1A1 Survival Stratification (GSE20685)")
p8C <- make_km(d7$meta3, d7$expr3, "RPS6", "C. RPS6 Survival Stratification (GSE25066)")

tab6_meta$Label <- factor(paste0(tab6_meta$Cohort, "\n(n = ", tab6_meta$N, ", events = ", tab6_meta$Events, ")"),
                          levels = rev(paste0(tab6_meta$Cohort, "\n(n = ", tab6_meta$N, ", events = ", tab6_meta$Events, ")")))
tab6_meta$Is_Pooled <- ifelse(grepl("Pooled", tab6_meta$Cohort), "Pooled", "Individual")

p8D <- ggplot(tab6_meta, aes(x = HR, y = Label, color = Is_Pooled)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.8) +
  geom_errorbar(aes(xmin = CI_Low, xmax = CI_High), width = 0.22, linewidth = 0.9, orientation = "y") +
  geom_point(aes(size = Is_Pooled), shape = 18) +
  geom_text(aes(label = sprintf("HR = %.2f (%.2f-%.2f), p = %.3g", HR, CI_Low, CI_High, P_value)), vjust = -1.2, size = 3.8, color = "black") +
  scale_color_manual(values = c("Individual" = "#1F77B4", "Pooled" = "#D62728")) +
  scale_size_manual(values = c("Individual" = 5.5, "Pooled" = 7.5)) +
  scale_x_continuous(limits = c(0.4, 6.8), breaks = c(1, 2, 3, 4, 5, 6)) +
  labs(title = "D. Multi-Cohort Survival Meta-Analysis (n = 223)", x = "Hazard Ratio (95% Confidence Interval)", y = NULL) +
  pub_theme + theme(legend.position = "none")

fig8 <- (p8A | p8B) / (p8C | p8D) + plot_layout(heights = c(1.05, 1.08), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure8_MultiCohort_Survival_Meta.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig8); dev.off()
ggsave("results/figures/Figure8_MultiCohort_Survival_Meta_Preview.pdf", plot = fig8, width = 16.5, height = 12)
agg_png("results/figures/SuppFigureS1_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig8); dev.off()

# Format Three-Line Table 6 & Save Step 7 MS Word Draft
t6_clean <- tab6_meta |>
  mutate(`HR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", HR, CI_Low, CI_High),
         `P-value` = signif(P_value, 3)) |>
  dplyr::select(Cohort, `Patients (n)` = N, Events, `HR (95% CI)`, `P-value`)

b_thick <- fp_border(color = "black", width = 1.5); b_thin <- fp_border(color = "black", width = 0.8)
ft6 <- flextable(t6_clean) |> theme_booktabs() |> font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10.5, part = "all") |> bold(part = "header") |> bold(i = nrow(t6_clean), part = "body") |>
  align(align = "center", part = "all") |> padding(padding.top = 6, padding.bottom = 6, padding.left = 14, padding.right = 14, part = "all") |>
  hline_top(border = b_thick, part = "header") |> hline_bottom(border = b_thin, part = "header") |>
  hline_bottom(border = b_thick, part = "body") |> autofit()

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 7: Multi-Cohort Bulk Survival & Meta-Analysis", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.10 Multi-Cohort Clinical Survival Validation and Fixed-Effects Meta-Analysis", style = "heading 3")
doc <- body_add_par(doc, "To evaluate the clinical prognostic value of our single-cell ribosomal biogenesis drivers across large-scale patient cohorts, three independent breast cancer transcriptomic datasets with annotated survival follow-up were retrieved from GEO: GSE20685 (GPL570), GSE1456 (GPL96), and GSE25066 (GPL96). Within each cohort, molecularly double-positive HER2+/ER+ tumors were isolated using stringent receptor expression thresholds (ESR1 > cohort median and ERBB2 > 60th-65th percentile; total n = 223 patients, 32 survival events). Gene-level z-score normalized univariate Cox proportional hazards regression (survival) and Kaplan-Meier log-rank analyses (survminer) were conducted. A composite Ribosomal-Deficiency Risk Index (-mean z-score of protective drivers EEF1A1, RPS6, RPS18, and RPL36A) was evaluated per cohort and synthesized via fixed-effects inverse-variance meta-analysis (metafor).", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.7 Multi-Cohort Survival Meta-Analysis Validates Translational Drivers as Favorable Prognostic Factors", style = "heading 3")
doc <- body_add_par(doc, "Pooled Cox proportional hazards modeling across all 223 verified HER2+/ER+ patients demonstrated that elevated expression of core translational and ribosomal machinery components conferred significantly reduced mortality/relapse risk (Supplementary Figure S1A; Supplementary Table S11). Specifically, four core drivers exhibited statistically significant protective associations across the combined cohorts: EEF1A1 (HR = 0.59, 95% CI: 0.40-0.85, p = 0.00527), RPS6 (HR = 0.63, 95% CI: 0.45-0.89, p = 0.00871), RPL36A (HR = 0.72, 95% CI: 0.54-0.96, p = 0.0239), and RPS18 (HR = 0.67, 95% CI: 0.46-0.97, p = 0.0348). Kaplan-Meier survival stratification illustrated consistent separation favoring high expression of EEF1A1 in GSE20685 (HR = 0.30, 95% CI: 0.08-1.12, log-rank p = 0.056; Figure 8B) and RPS6 in GSE25066 (HR = 0.62, 95% CI: 0.20-1.89; Figure 8C).", style = "Normal")
doc <- body_add_par(doc, "When integrated into a composite Ribosomal-Deficiency Risk Score, fixed-effects meta-analysis across all three independent cohorts confirmed a uniform adverse prognostic trajectory (Supplementary Figure S1D; Table 6): GSE20685 (n = 47, HR = 2.78, 95% CI: 1.24-6.26, p = 0.0135), GSE1456 (n = 40, HR = 2.08, 95% CI: 0.83-5.21, p = 0.118), and GSE25066 (n = 136, HR = 1.72, 95% CI: 0.85-3.49, p = 0.131), yielding a highly significant pooled hazard ratio of 2.11 (95% CI: 1.33-3.34, p = 0.00152).", style = "Normal")

doc <- body_add_fpar(doc, fpar(ftext("Table 6. Multi-cohort Cox proportional hazards meta-analysis of the Ribosomal-Deficiency Risk Score across verified HER2+/ER+ breast cancer cohorts (n = 223).", fp_text(bold = TRUE, font.size = 12, font.family = "Times New Roman"))))
doc <- body_add_flextable(doc, ft6)
doc <- body_add_fpar(doc, fpar(ftext("Footnote: ", fp_text(bold = TRUE, italic = TRUE, font.size = 9.5, font.family = "Times New Roman")), ftext("Hazard ratios (HR) and 95% confidence intervals (CI) were derived from univariate Cox models per cohort and synthesized via fixed-effects inverse-variance meta-analysis.", fp_text(font.size = 9.5, font.family = "Times New Roman"))))

doc <- body_add_par(doc, "Supplementary Table S11 Legend & Footnote", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S11. Pooled Cox proportional hazards regression for individual ribosomal and translational drivers across 223 HER2+/ER+ breast cancer patients. Footnote: Evaluated on cohort-wise z-score normalized expression using overall/distant relapse-free survival.", style = "Normal")

doc <- body_add_par(doc, "Supplementary Figure S1", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/SuppFigureS1_Word.png", width = 7.25, height = 5.27)
doc <- body_add_par(doc, "Supplementary Figure S1. Multi-cohort clinical survival validation and meta-analysis of ribosomal biogenesis drivers in HER2+/ER+ breast cancer (n = 223 patients across 3 independent cohorts). (A) Forest plot of pooled univariate Cox hazard ratios (95% CI) for eight core ribosomal and translational genes. (B-C) Kaplan-Meier survival curves stratifying patients by median expression of EEF1A1 in GSE20685 (n = 47) and RPS6 in GSE25066 (n = 136). (D) Fixed-effects inverse-variance meta-analysis forest plot evaluating the composite Ribosomal-Deficiency Risk Score across GSE20685, GSE1456, and GSE25066.", style = "Normal")

print(doc, target = "manuscript_drafts/Step7_Methods_Results_Figure8.docx")
message("=== STEP 7 SAVED & UNCLIPPED! ===")
