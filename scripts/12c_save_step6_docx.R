suppressPackageStartupMessages({
  library(dplyr); library(officer); library(flextable)
})

tab6 <- read.csv("results/tables/Table6_External_Cohort_Validation.csv", row.names = 1, check.names = FALSE)
tab6_clean <- cbind(`Sample ID` = rownames(tab6), tab6)
colnames(tab6_clean)[4:5] <- c("Total Epithelial", "Median Ribo Score")

b_thick <- fp_border(color = "black", width = 1.5); b_thin <- fp_border(color = "black", width = 0.8)
ft6 <- flextable(tab6_clean) |> theme_booktabs() |> font(fontname = "Times New Roman", part = "all") |>
  fontsize(size = 10.5, part = "all") |> bold(part = "header") |> align(align = "center", part = "all") |>
  padding(padding.top = 6, padding.bottom = 6, padding.left = 14, padding.right = 14, part = "all") |>
  hline_top(border = b_thick, part = "header") |> hline_bottom(border = b_thin, part = "header") |>
  hline_bottom(border = b_thick, part = "body") |> autofit()

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 6: External Single-Cell Cohort Validation (GSE180286)", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.9 Independent External Single-Cell Validation", style = "heading 3")
doc <- body_add_par(doc, "To verify cross-cohort reproducibility of our ribosomal biogenesis findings in an independent patient population, single-cell RNA-sequencing matrices from primary breast tumors in GSE180286 (Xu et al., 2021; n = 5 primary specimens) were retrieved from GEO. Identical quality control thresholds (nFeature_RNA 200-7,500, nCount_RNA >= 500, percent.mt < 20%) and epithelial receptor verification criteria (ESR1 positivity >= 5.0% and ERBB2 positivity >= 10.0% within EPCAM+/KRT18+/KRT8+/KRT19+ cells) were applied. Verified double-positive epithelial cells were scored using AUCell with the cytoplasmic ribosomal gene signature, stratified at the median into Ribo-High and Ribo-Low subpopulations, and evaluated via two-sided Wilcoxon rank-sum tests and MSigDB Hallmark GSEA.", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.6 Independent External Single-Cell Validation Confirms Translational Driver Enrichment", style = "heading 3")
doc <- body_add_par(doc, "Single-cell receptor screening across the five primary breast carcinomas in GSE180286 isolated GSM5457202 (n = 10,023 total cells; 4,361 epithelial cells) as a verified double-positive HER2+/ER+ tumor (epithelial ESR1+: 31.16%, ERBB2+: 17.52%), whereas four ER-low or HER2-low tumors were excluded (Supplementary Table S8). Stratification of the 4,361 external epithelial cells via AUCell into Ribo-High (n = 2,181) and Ribo-Low (n = 2,180) states (median AUCell = 0.1495; Figure 7A-B; Table 6) robustly replicated the core translational signature observed in the discovery cohort: Ribo-High cells exhibited markedly elevated expression of MYC (mean 0.137 vs. 0.084, p = 1.27e-16) and EEF1A1 (mean 2.572 vs. 2.012, p = 4.13e-95), alongside significant enrichment of Epithelial-Mesenchymal Transition (NES = +3.62, p.adj = 4.80e-09), Coagulation (NES = +2.24), Myogenesis (NES = +2.13), KRAS Signaling Up (NES = +2.10), and Hypoxia (NES = +1.95) pathways (Figure 7C-D; Supplementary Tables S9-S10).", style = "Normal")

doc <- body_add_fpar(doc, fpar(ftext("Table 6. Independent external single-cell validation cohort composition and AUCell ribosomal stratification in GSE180286.", fp_text(bold = TRUE, font.size = 12, font.family = "Times New Roman"))))
doc <- body_add_flextable(doc, ft6)
doc <- body_add_fpar(doc, fpar(ftext("Footnote: ", fp_text(bold = TRUE, italic = TRUE, font.size = 9.5, font.family = "Times New Roman")), ftext("Stratified at cohort median AUCell score (0.1495) across verified HER2+/ER+ epithelial cells (n = 4,361).", fp_text(font.size = 9.5, font.family = "Times New Roman"))))

doc <- body_add_par(doc, "Supplementary Table Legends & Footnotes", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S8. Receptor screening across primary breast tumors in external validation cohort GSE180286 (n = 5). Footnote: Tumors required epithelial ESR1+ >= 5.0% and ERBB2+ >= 10.0% for retention.", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S9. Two-sided Wilcoxon rank-sum test comparison of MYC, EEF1A1, ESR1, and ERBB2 between Ribo-High and Ribo-Low external epithelial cells (n = 4,361).", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S10. Enriched MSigDB Hallmark pathways between Ribo-High and Ribo-Low subpopulations in GSE180286 (GSEA, BH p.adj < 0.05).", style = "Normal")

doc <- body_add_par(doc, "Figure 7", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure7_Word.png", width = 7.25, height = 5.27)
doc <- body_add_par(doc, "Figure 7. Independent external single-cell validation of ribosomal biogenesis heterogeneity in HER2+/ER+ breast cancer (GSE180286, GSM5457202; n = 4,361 epithelial cells). (A) UMAP projection stratified into Ribo-High (n = 2,181) and Ribo-Low (n = 2,180) subpopulations. (B) Continuous AUCell ribosomal biogenesis score across external epithelial cells. (C) Violin and box plots replicating MYC, EEF1A1, ESR1, and ERBB2 expression shifts (two-sided Wilcoxon rank-sum test; ****p < 0.0001, **p < 0.01, ns, not significant). (D) Bar plot of top enriched MSigDB Hallmark pathways with exact Normalized Enrichment Score (NES) labels.", style = "Normal")

print(doc, target = "manuscript_drafts/Step6_Methods_Results_Figure7.docx")
message("=== SAVED Step6_Methods_Results_Figure7.docx! ===")
