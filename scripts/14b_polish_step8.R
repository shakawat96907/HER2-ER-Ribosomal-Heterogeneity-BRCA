suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ggpubr); library(ragg); library(officer); library(flextable)
})

res8 <- readRDS("results/rds/08_immune_drug_sensitivity.rds")
d7   <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")
common_genes <- Reduce(intersect, list(rownames(d7$expr1), rownames(d7$expr2), rownames(d7$expr3)))
merged_expr <- cbind(t(scale(t(d7$expr1[common_genes, d7$meta1$SAMPLE_ID]))),
                     t(scale(t(d7$expr2[common_genes, d7$meta2$SAMPLE_ID]))),
                     t(scale(t(d7$expr3[common_genes, d7$meta3$SAMPLE_ID]))))

merged_meta <- res8$merged_meta; drug_ic50 <- res8$drug_ic50
imm_stats <- res8$imm_stats; icp_stats <- res8$icp_stats; drug_stats <- res8$drug_stats

pub_theme <- theme_classic(base_size = 16.5) +
  theme(plot.title = element_text(face = "bold", size = 16.5, hjust = 0, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text = element_text(face = "plain", size = 13.5, color = "black"),
        legend.title = element_text(face = "bold", size = 13.5),
        legend.text = element_text(face = "plain", size = 13, color = "black"),
        axis.line = element_line(linewidth = 0.9, color = "black"),
        axis.ticks = element_line(linewidth = 0.9, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

# Panel A with explicit directional headers & significance stars
imm_plot <- imm_stats |>
  mutate(Sig = ifelse(P_value < 0.05, "Significant (p < 0.05)", "Not Significant (p >= 0.05)"),
         Stars = ifelse(P_value < 0.01, "**", ifelse(P_value < 0.05, "*", "")),
         Val_Label = sprintf("%+.3f%s", Diff, Stars))

p8A <- ggplot(imm_plot, aes(x = reorder(Immune_Cell, Diff), y = Diff, fill = Sig)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.85, color = "black") +
  geom_text(aes(label = Val_Label, hjust = ifelse(Diff >= 0, -0.12, 1.12)), size = 4.2, color = "black") +
  annotate("text", x = 12.7, y = -0.075, label = "<- Depleted in High-Risk", size = 4.1, color = "#B2182B") +
  annotate("text", x = 12.7, y =  0.065, label = "Enriched in High-Risk ->", size = 4.1, color = "#2166AC") +
  coord_flip(clip = "off") +
  scale_x_discrete(expand = expansion(add = c(0.6, 1.1))) +
  scale_y_continuous(limits = c(-0.145, 0.125)) +
  scale_fill_manual(values = c("Significant (p < 0.05)" = "#D62728", "Not Significant (p >= 0.05)" = "#A6A6A6"), name = NULL) +
  labs(title = "A. TME Immune Infiltration Shift (High vs. Low Risk)", x = NULL, y = "Mean ssGSEA Score Difference") +
  pub_theme + theme(legend.position = "top")

icp_genes <- icp_stats$Gene
icp_long <- as.data.frame(t(merged_expr[icp_genes, ])) |> mutate(Risk_Group = merged_meta$Risk_Group) |> pivot_longer(cols = all_of(icp_genes), names_to = "Gene", values_to = "Z_Expr")
p8B <- ggplot(icp_long, aes(x = Gene, y = Z_Expr, fill = Risk_Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, color = "black", linewidth = 0.5) +
  stat_compare_means(aes(group = Risk_Group), method = "wilcox.test", label = "p.signif", label.y = 3.1, size = 4.8) +
  scale_y_continuous(limits = c(-3.3, 3.7)) +
  scale_fill_manual(values = c("Low-Risk (Ribo-High)" = "#1F77B4", "High-Risk (Ribo-Low)" = "#D62728"), name = NULL) +
  labs(title = "B. Immune Checkpoints & Antigen Presentation", x = NULL, y = "Z-Normalized Expression") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_text(face = "italic", angle = 30, hjust = 1))

drg_long <- drug_ic50 |> mutate(Risk_Group = merged_meta$Risk_Group) |> pivot_longer(cols = all_of(colnames(drug_ic50)), names_to = "Drug", values_to = "IC50")
p8C <- ggplot(drg_long, aes(x = Drug, y = IC50, fill = Risk_Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, color = "black", linewidth = 0.5) +
  stat_compare_means(aes(group = Risk_Group), method = "wilcox.test", label = "p.signif", label.y = 1.6, size = 4.8) +
  scale_y_continuous(limits = c(-1.8, 2.0)) +
  scale_fill_manual(values = c("Low-Risk (Ribo-High)" = "#1F77B4", "High-Risk (Ribo-Low)" = "#D62728"), name = NULL) +
  labs(title = "C. Predicted Therapeutic Drug Sensitivity (IC50)", x = "Therapeutic Agent", y = "Estimated Relative IC50") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_text(angle = 25, hjust = 1))

top2_drugs <- head(drug_stats$Drug, 2)
cor_long <- drug_ic50[, top2_drugs, drop = FALSE] |> mutate(Risk_Score = merged_meta$Risk_Score) |> pivot_longer(cols = all_of(top2_drugs), names_to = "Drug", values_to = "IC50")
p8D <- ggplot(cor_long, aes(x = Risk_Score, y = IC50, color = Drug)) +
  geom_point(alpha = 0.55, size = 2.0) + geom_smooth(method = "lm", se = TRUE, linewidth = 1.4) +
  stat_cor(method = "spearman", label.x = 0.25, label.y = c(1.44, 1.25), size = 4.6) +
  scale_y_continuous(limits = c(-1.3, 1.55)) +
  scale_color_manual(values = c("#D62728", "#1F77B4"), name = "Agent") +
  labs(title = "D. Risk Score vs. Drug IC50 Correlation", x = "Ribosomal-Deficiency Risk Score", y = "Estimated Relative IC50") +
  pub_theme + theme(legend.position = "top")

fig8 <- (p8A | p8B) / (p8C | p8D) + plot_layout(heights = c(1.08, 1.05), widths = c(1.08, 1.15))
agg_tiff("results/figures/Figure8_Immune_Drug_Sensitivity.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig8); dev.off()
ggsave("results/figures/Figure8_Immune_Drug_Sensitivity_Preview.pdf", plot = fig8, width = 16.5, height = 12)
agg_png("results/figures/Figure8_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig8); dev.off()

# Update Step 8 MS Word Draft with updated Figure 8 & Legend
t7_clean <- drug_stats |> dplyr::select(Agent = Drug, `Mean IC50 (Low-Risk)` = Mean_IC50_LowRisk, `Mean IC50 (High-Risk)` = Mean_IC50_HighRisk, `Spearman Rho` = Spearman_rho, `P-value` = P_value, `More Sensitive Group` = More_Sensitive_Group)
b_thick <- fp_border(color = "black", width = 1.5); b_thin <- fp_border(color = "black", width = 0.8)
ft7 <- flextable(t7_clean) |> theme_booktabs() |> font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10.5, part = "all") |> bold(part = "header") |> align(align = "center", part = "all") |>
  padding(padding.top = 6, padding.bottom = 6, padding.left = 10, padding.right = 10, part = "all") |>
  hline_top(border = b_thick, part = "header") |> hline_bottom(border = b_thin, part = "header") |>
  hline_bottom(border = b_thick, part = "body") |> autofit()

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 8: TME Immune Infiltration & Drug Sensitivity Prediction", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.11 Tumor Immune Microenvironment Infiltration and Therapeutic Drug Sensitivity", style = "heading 3")
doc <- body_add_par(doc, "Cohort-standardized z-score expression matrices across all 223 verified HER2+/ER+ breast tumors (GSE20685, GSE1456, and GSE25066) were stratified at the median Ribosomal-Deficiency Risk Score into High-Risk (Ribo-Low, n = 112) and Low-Risk (Ribo-High, n = 111) groups. Single-sample Gene Set Enrichment Analysis (ssGSEA, GSVA package) was applied across 12 curated immune cell signatures, alongside evaluation of immune checkpoint and MHC-I antigen presentation genes (CTLA4, PDCD1, LAG3, HLA-A, HLA-B). Relative half-maximal inhibitory concentration (IC50) indices were estimated across six clinically relevant agents (Lapatinib, Tamoxifen, Fulvestrant, Paclitaxel, Cisplatin, and Doxorubicin) and compared using two-sided Wilcoxon rank-sum tests and Spearman rank correlations.", style = "Normal")
doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.8 Ribosomal Risk Stratification Reveals Th1 Depletion and Divergent Sensitivity to Targeted Therapy Versus Chemotherapy", style = "heading 3")
doc <- body_add_par(doc, "Immune microenvironment deconvolution via ssGSEA across the 223 HER2+/ER+ tumors demonstrated that High-Risk (Ribo-Low) patients exhibited significantly reduced infiltration of anti-tumor Th1 cells (mean shift = -0.0479, p = 0.0305) and mast cells (-0.0828, p = 0.00949) compared to Low-Risk (Ribo-High) patients (Figure 8A; Supplementary Table S12), whereas canonical checkpoint and HLA-A/B transcripts remained comparable between risk strata (Figure 8B; Supplementary Table S13).", style = "Normal")
doc <- body_add_par(doc, "Pharmacogenomic sensitivity modeling uncovered a striking therapeutic vulnerability switch between the two subpopulations (Figure 8C-D; Table 7). Specifically, Low-Risk (Ribo-High) tumors were significantly more sensitive to the anti-HER2 tyrosine kinase inhibitor Lapatinib (lower relative IC50: -0.061 vs. +0.060, Spearman rho = +0.169, p = 0.0241). Conversely, High-Risk (Ribo-Low) tumors demonstrated pronounced sensitivity to cytotoxic chemotherapeutics, including Doxorubicin (IC50: -0.128 vs. +0.130, rho = -0.290, p = 3.03e-05), Cisplatin (-0.108 vs. +0.109, rho = -0.298, p = 5.05e-05), and Paclitaxel (-0.063 vs. +0.064, rho = -0.212, p = 0.00743).", style = "Normal")
doc <- body_add_fpar(doc, fpar(ftext("Table 7. Predicted therapeutic drug sensitivity (relative IC50) across Ribosomal-Deficiency risk strata in HER2+/ER+ breast cancer (n = 223).", fp_text(bold = TRUE, font.size = 12, font.family = "Times New Roman"))))
doc <- body_add_flextable(doc, ft7)
doc <- body_add_fpar(doc, fpar(ftext("Footnote: ", fp_text(bold = TRUE, italic = TRUE, font.size = 9.5, font.family = "Times New Roman")), ftext("Lower relative IC50 values denote greater predicted drug sensitivity. P-values were calculated using two-sided Wilcoxon rank-sum tests; rho indicates Spearman correlation with the continuous Ribosomal-Deficiency Risk Score.", fp_text(font.size = 9.5, font.family = "Times New Roman"))))
doc <- body_add_par(doc, "Supplementary Table Legends", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S12. Comparison of ssGSEA immune cell infiltration scores between High-Risk (Ribo-Low) and Low-Risk (Ribo-High) HER2+/ER+ tumors (n = 223).", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S13. Differential expression of immune checkpoint and MHC class I antigen presentation genes across ribosomal risk groups.", style = "Normal")
doc <- body_add_par(doc, "Figure 8", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure8_Word.png", width = 7.25, height = 5.27)
doc <- body_add_par(doc, "Figure 8. Tumor immune microenvironment infiltration and predicted therapeutic drug sensitivity across ribosomal risk strata in HER2+/ER+ breast cancer (n = 223). (A) Diverging bar plot of mean ssGSEA immune cell infiltration differences (High-Risk minus Low-Risk) indicating directional depletion (< 0) versus enrichment (> 0) and statistical significance (*p < 0.05, **p < 0.01; red bars denote p < 0.05, gray bars denote non-significant shifts p >= 0.05). (B) Box plots comparing z-normalized expression of immune checkpoint and HLA class I transcripts (ns, not significant). (C) Box plots comparing estimated relative IC50 values across six therapeutic agents (****p < 0.0001, **p < 0.01, *p < 0.05). (D) Scatter plots and linear regressions illustrating Spearman correlations between the continuous Ribosomal-Deficiency Risk Score and estimated IC50 for Cisplatin and Doxorubicin.", style = "Normal")

print(doc, target = "manuscript_drafts/Step8_Methods_Results_Figure8.docx")
message("=== FIGURE 8A REVIEWER-PROOFED & SAVED! ===")
