suppressPackageStartupMessages({
  library(dplyr); library(officer); library(flextable)
})

tab2 <- read.csv("results/tables/Table2_CopyKAT_Ribosomal_Subtypes.csv", row.names = 1, check.names = FALSE)
tab2_clean <- cbind(`Sample ID` = rownames(tab2), tab2)
colnames(tab2_clean)[5:6] <- c("Total Epithelial", "Median Ribo Score")
tot2 <- data.frame(
  `Sample ID` = "Total / Cohort",
  `Ribo-High Malignant` = sum(tab2_clean$`Ribo-High Malignant`),
  `Ribo-Low Malignant` = sum(tab2_clean$`Ribo-Low Malignant`),
  `Normal Epithelial` = sum(tab2_clean$`Normal Epithelial`),
  `Total Epithelial` = sum(tab2_clean$`Total Epithelial`),
  `Median Ribo Score` = round(median(tab2_clean$`Median Ribo Score`), 4),
  check.names = FALSE
)
tab2_clean <- rbind(tab2_clean, tot2)

tabs4 <- read.csv("results/tables/TableS4_RiboHigh_vs_RiboLow_Receptors.csv")
colnames(tabs4) <- c("Gene", "Mean (Ribo-High)", "Mean (Ribo-Low)", "Wilcoxon P-value")

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 2: CopyKAT Malignant Identification & Ribosomal Subtyping", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.3 Copy-Number Variation Inference and Malignant Cell Identification", style = "heading 3")
doc <- body_add_par(doc, "To rigorously distinguish aneuploid malignant tumor cells from non-malignant diploid epithelial cells within the 13,282 annotated epithelial cells, single-cell copy-number variation (CNV) profiles were inferred using CopyKAT (v1.2.1) (id.type = 'S', ngene.chr = 5, win.size = 25, KS.cut = 0.1, distance = 'euclidean', genome = 'hg20'). Normal diploid stromal and immune cells (T cells, myeloid cells, and endothelial cells) from the matched tumor microenvironment served as diploid baseline references. Large epithelial compartments were processed in memory-balanced mini-batches (n <= 1,200 cells per batch paired with matched diploid reference cells) to ensure stable chromosomal segmentation, classifying epithelial cells as either aneuploid malignant or diploid normal epithelial cells.", style = "Normal")

doc <- body_add_par(doc, "2.4 Unbiased Functional Enrichment and Single-Cell Ribosomal Activity Stratification", style = "heading 3")
doc <- body_add_par(doc, "Differential gene expression analysis between CopyKAT-defined Malignant (n = 7,372) and Normal Epithelial (n = 5,910) cells was conducted using the Wilcoxon rank-sum test (FindMarkers, min.pct = 0.25, logfc.threshold = 0.25, Benjamini-Hochberg adjusted p < 0.05). Upregulated malignant genes were subjected to unbiased Gene Ontology Biological Process (GO-BP) enrichment analysis using clusterProfiler (org.Hs.eg.db, pAdjustMethod = 'BH', pvalueCutoff = 0.05). Single-cell ribosomal biogenesis activity was quantified across all epithelial cells using AUCell based on the cytoplasmic ribosomal protein gene module (RPS* and RPL* transcripts). Malignant tumor cells were subsequently stratified at the cohort median AUCell score into Ribo-High Malignant and Ribo-Low Malignant subpopulations, and differences in key oncogenic and hormone receptor transcripts (ERBB2, ESR1, MKI67, and MYC) were evaluated via two-sided Wilcoxon rank-sum tests.", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.2 Copy-Number Inference and Intratumoral Ribosomal Biogenesis Stratification in HER2+/ER+ Malignant Cells", style = "heading 3")
doc <- body_add_par(doc, "Single-cell chromosomal copy-number profiling via CopyKAT segregated the 13,282 epithelial cells across the five HER2+/ER+ tumors into 7,372 aneuploid malignant cells (55.50%) and 5,910 diploid normal epithelial cells (44.50%) (Figure 3A; Table 2). Unbiased differential expression and GO-BP enrichment analysis of malignant versus normal epithelial cells revealed profound activation of protein trafficking, endoplasmic reticulum stress, and nucleocytoplasmic transport pathways—including Golgi vesicle transport (GO:0048193, p.adj = 6.02e-13), response to endoplasmic reticulum stress (GO:0034976, p.adj = 1.30e-12), endoplasmic reticulum to Golgi vesicle-mediated transport (GO:0006888, p.adj = 4.57e-10), and nucleocytoplasmic transport (GO:0006913, p.adj = 6.87e-08)—reflecting heightened translational and secretory demand (Supplementary Tables S2-S3).", style = "Normal")

doc <- body_add_par(doc, "Quantification of single-cell ribosomal biogenesis activity via AUCell partitioned the 7,372 malignant cells into 3,687 Ribo-High Malignant (50.01% of malignant cells) and 3,685 Ribo-Low Malignant (49.99% of malignant cells) subpopulations (Figure 3A, C). Patient-level compositional profiling demonstrated substantial inter-tumoral variation in malignant ribosomal states, with Ribo-High Malignant cells accounting for 49.0% (1,710/3,488) of total epithelial cells in GSM4909293 and 38.2% (201/526) in GSM5354513, whereas Ribo-Low Malignant cells predominated in GSM5354521 (56.5%, 258/457) and GSM4909294 (28.1%, 1,585/5,634) (Figure 3B; Table 2). Notably, receptor and oncogene comparison between malignant states revealed a striking transcriptional divergence (Figure 3D; Supplementary Table S4): Ribo-High Malignant cells exhibited significantly elevated expression of the ribosomal master regulator MYC (mean 0.422 vs. 0.239, p = 3.13e-56) and ESR1 (mean 0.646 vs. 0.473, p = 1.18e-39), whereas Ribo-Low Malignant cells displayed significantly higher ERBB2 expression (mean 2.500 vs. 2.055, p = 2.81e-107), with no significant difference in MKI67 (p = 0.217).", style = "Normal")

doc <- body_add_par(doc, "Table 2. CopyKAT aneuploidy classification and ribosomal biogenesis subtyping across HER2+/ER+ epithelial cells (n = 13,282).", style = "heading 3")
ft2 <- flextable(tab2_clean) |> theme_booktabs() |> autofit() |> bold(part = "header") |> bold(i = nrow(tab2_clean), part = "body")
doc <- body_add_flextable(doc, ft2)

doc <- body_add_par(doc, "Supplementary Table Legends & Footnotes", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S2. Differentially expressed genes (DEGs) between CopyKAT-defined aneuploid malignant tumor cells (n = 7,372) and diploid normal epithelial cells (n = 5,910) across verified HER2+/ER+ breast tumors. Footnote: Differential expression was performed using the two-sided Wilcoxon rank-sum test (FindMarkers, min.pct >= 0.25, |log2FC| > 0.25). Abbreviations: avg_log2FC, average log2 fold change; pct.1, percentage of malignant cells expressing the gene; pct.2, percentage of normal epithelial cells expressing the gene.", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S3. Top 20 enriched Gene Ontology Biological Process (GO-BP) pathways among upregulated genes in CopyKAT-defined malignant epithelial cells. Footnote: Over-representation enrichment analysis was conducted using clusterProfiler (org.Hs.eg.db, pvalueCutoff < 0.05) with Benjamini-Hochberg (BH) correction. Abbreviations: BH, Benjamini-Hochberg; GeneRatio, proportion of upregulated DEGs mapped to the GO term; BgRatio, background proportion of genes annotated to the term.", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S4. Comparison of key receptor and oncogenic transcript expression between Ribo-High (n = 3,687) and Ribo-Low (n = 3,685) malignant cells. Footnote: Expression values represent log-normalized UMI counts; p-values derived from two-sided Wilcoxon rank-sum tests. Abbreviations: ERBB2, erb-b2 receptor tyrosine kinase 2 (HER2); ESR1, estrogen receptor 1 (ER-alpha); MKI67, marker of proliferation Ki-67; MYC, MYC proto-oncogene.", style = "Normal")
doc <- body_add_flextable(doc, flextable(tabs4) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "Figure 3", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure3_Word.png", width = 7.25, height = 5.7)
doc <- body_add_par(doc, "Figure 3. Single-cell copy-number inference and ribosomal biogenesis heterogeneity in HER2+/ER+ breast cancer (n = 13,282 epithelial cells). (A) UMAP projection of epithelial cells stratified by CopyKAT aneuploidy status and AUCell ribosomal activity into Ribo-High Malignant (n = 3,687), Ribo-Low Malignant (n = 3,685), and Normal Epithelial (n = 5,910) states. (B) Stacked bar chart showing patient-level proportions (%) of epithelial subpopulations across all five tumors. (C) Continuous AUCell ribosomal biogenesis score projected onto the epithelial UMAP manifold. (D) Violin and box plots comparing log-normalized expression of ERBB2, ESR1, MKI67, and MYC between Ribo-High and Ribo-Low malignant cells (two-sided Wilcoxon rank-sum test; ****p < 0.0001; ns, not significant).", style = "Normal")

print(doc, target = "manuscript_drafts/Step2_Methods_Results_Figure3.docx")
message("=== Supplementary Table S2-S4 Captions & Footnotes Synced! ===")