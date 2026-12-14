suppressPackageStartupMessages({
  library(dplyr); library(officer); library(flextable)
})

tab5 <- read.csv("results/tables/Table5_Pseudotime_Gene_Correlations.csv")
tab5$`Spearman Rho` <- sprintf("%+.4f", tab5$Spearman_rho)
tab5$`P-value` <- ifelse(tab5$P_value == 0, "< 1.00e-300", formatC(tab5$P_value, format = "e", digits = 2))
tab5_clean <- tab5[, c("Gene", "Spearman Rho", "P-value")]
colnames(tab5_clean)[1] <- "Gene Symbol"

# Exact Booktabs styling matching Table 1 image
b_thick <- fp_border(color = "black", width = 1.5)
b_thin  <- fp_border(color = "black", width = 0.8)

ft5 <- flextable(tab5_clean) |>
  theme_booktabs() |>
  font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10.5, part = "all") |>
  bold(part = "header") |>
  italic(j = 1, part = "body") |>
  align(align = "center", part = "all") |>
  padding(padding.top = 6, padding.bottom = 6, padding.left = 18, padding.right = 18, part = "all") |>
  hline_top(border = b_thick, part = "header") |>
  hline_bottom(border = b_thin, part = "header") |>
  hline_bottom(border = b_thick, part = "body") |>
  autofit()

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 5: Malignant Pseudotime Trajectory & Dynamic Kinetics", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.8 Single-Cell Pseudotime Trajectory Inference", style = "heading 3")
doc <- body_add_par(doc, "To reconstruct the continuous evolutionary dynamics between Ribo-Low and Ribo-High malignant subpopulations across all 7,372 aneuploid cancer cells, single-cell trajectory inference was performed using Slingshot (v2.16.0) on the re-embedded malignant UMAP manifold (FindVariableFeatures, nfeatures = 2000; RunPCA, npcs = 20; RunUMAP, dims = 1:15). Principal curves (slingshot) were rooted in the Ribo-Low Malignant cluster (start.clus = 'Ribo-Low Malignant') to derive continuous pseudotime values per cell (slingPseudotime). Differences in pseudotime distributions between malignant substates were evaluated via two-sided Wilcoxon rank-sum tests, and dynamic transcriptional kinetics along pseudotime were quantified using two-sided Spearman rank correlations alongside generalized additive model (GAM) smoothing curves.", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.5 Evolutionary Trajectory Modeling Reveals Receptor Switching and Ribosomal Paralog Divergence", style = "heading 3")
doc <- body_add_par(doc, "Single-cell pseudotime reconstruction via Slingshot mapped a continuous cellular progression originating in the Ribo-Low Malignant compartment (Origin, PT = 0.0) and culminating in the Ribo-High Malignant state (Terminal, PT = 48.2; Figure 6A-B). Quantitative distribution analysis confirmed a highly significant pseudotime shift between the two subpopulations, with Ribo-High Malignant cells exhibiting markedly higher median pseudotime than Ribo-Low Malignant cells (32.86 vs. 20.06, two-sided Wilcoxon p < 2.2e-16; Figure 6C).", style = "Normal")
doc <- body_add_par(doc, "Tracking transcriptional kinetics along the inferred evolutionary axis uncovered a coordinated receptor switch and subunit-specific ribosomal remodeling (Figure 6D; Table 5). Specifically, advancing pseudotime was strongly associated with progressive downregulation of ERBB2 (Spearman rho = -0.4370, p < 1.0e-300) alongside steady upregulation of ESR1 (rho = +0.4022, p = 8.09e-285) and MYC (rho = +0.2801, p = 5.65e-133). Concurrently, translation elongation and specific ribosomal components surged along the trajectory - led by EEF1A1 (rho = +0.4836, p < 1.0e-300), RPS6 (rho = +0.3921, p = 1.52e-269), RPS18 (rho = +0.3251, p = 4.47e-181), RPL36A (rho = +0.2709, p = 3.90e-124), and RPL19 (rho = +0.2676, p = 4.69e-121) - whereas RPL10 (rho = -0.1820, p = 6.26e-56) and RPL30 (rho = -0.1454, p = 4.19e-36) exhibited significant inverse trajectories.", style = "Normal")
t5_title <- fpar(ftext("Table 5. Spearman rank correlations of ribosomal, translational, and oncogenic transcripts with inferred malignant pseudotime (n = 7,372 cells).", fp_text(bold = TRUE, font.size = 12, font.family = "Times New Roman")))
doc <- body_add_fpar(doc, t5_title)
doc <- body_add_flextable(doc, ft5)

t5_fn <- fpar(
  ftext("Footnote: ", fp_text(bold = TRUE, italic = TRUE, font.size = 9.5, font.family = "Times New Roman")),
  ftext("Correlation coefficients (Spearman rho) and two-sided p-values were calculated across all CopyKAT-defined aneuploid malignant cells (n = 7,372) ordered along the Slingshot principal trajectory rooted in the Ribo-Low Malignant state. ", fp_text(font.size = 9.5, font.family = "Times New Roman")),
  ftext("Abbreviations: ", fp_text(bold = TRUE, italic = TRUE, font.size = 9.5, font.family = "Times New Roman")),
  ftext("EEF1A1, eukaryotic translation elongation factor 1 alpha 1; ERBB2, erb-b2 receptor tyrosine kinase 2 (HER2); ESR1, estrogen receptor 1 (ER-alpha); MKI67, marker of proliferation Ki-67; MYC, MYC proto-oncogene.", fp_text(font.size = 9.5, font.family = "Times New Roman"))
)
doc <- body_add_fpar(doc, t5_fn)

doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc, "Figure 6", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure6_Word.png", width = 7.25, height = 5.44)
doc <- body_add_par(doc, "Figure 6. Single-cell evolutionary trajectory and dynamic transcriptional kinetics across HER2+/ER+ malignant substates (n = 7,372 cells). (A) UMAP projection of malignant cells colored by ribosomal state (Ribo-High Malignant, n = 3,687; Ribo-Low Malignant, n = 3,685) with the Slingshot principal trajectory curve overlaid from Start (Ribo-Low) to End (Ribo-High). (B) Continuous inferred pseudotime projected onto the malignant manifold, progressing from Origin (PT = 0.0) to Terminal (PT = 48.2) (PT, dimensionless pseudotime units). (C) Violin and box plots annotated with exact group medians (32.86 vs. 20.06) comparing pseudotime distributions between Ribo-High and Ribo-Low malignant subpopulations (two-sided Wilcoxon rank-sum test, p < 2.2e-16). (D) Generalized additive model (GAM)-smoothed min-max scaled expression trajectories (0-1) of EEF1A1 (rho = +0.48), ESR1 (rho = +0.40), RPS6 (rho = +0.39), MYC (rho = +0.28), RPL10 (rho = -0.18), and ERBB2 (rho = -0.44) across inferred pseudotime.", style = "Normal")

print(doc, target = "manuscript_drafts/Step5_Methods_Results_Figure6.docx")
message("=== Table 5 formatted exactly like Table 1 and saved! ===")
