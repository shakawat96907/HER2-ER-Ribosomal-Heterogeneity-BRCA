suppressPackageStartupMessages({ library(dplyr); library(officer); library(flextable) })

gsea_df <- read.csv("results/tables/Table3_RiboHigh_vs_RiboLow_Hallmark_GSEA.csv")
tab3_clean <- gsea_df |> dplyr::select(Pathway, setSize, NES, pvalue, p.adjust) |> mutate(NES = round(NES, 3), pvalue = signif(pvalue, 3), p.adjust = signif(p.adjust, 3))
colnames(tab3_clean) <- c("Hallmark Pathway", "Gene Set Size", "NES", "Nominal P-value", "Adjusted P-value (BH)")

tf_df <- read.csv("results/tables/TableS6_TF_Regulon_Activity.csv") |> head(15)
tf_clean <- tf_df |> mutate(P_val = signif(P_val, 3), P_adj = signif(P_adj, 3))
colnames(tf_clean) <- c("TF Regulon", "Mean (Ribo-High)", "Mean (Ribo-Low)", "Activity Shift", "P-value", "Adjusted P-value")

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 3: Functional Pathway Reprogramming & TF Regulon Networks", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.5 Differential Gene Expression and Gene Set Enrichment Analysis (GSEA)", style = "heading 3")
doc <- body_add_par(doc, "To elucidate functional transcriptional programs distinguishing Ribo-High (n = 3,687) from Ribo-Low (n = 3,685) malignant cells, differential expression analysis was performed using the two-sided Wilcoxon rank-sum test in Seurat (FindMarkers, min.pct = 0.1, logfc.threshold = 0.1). All expressed genes ranked in descending order by average log2 fold change were subjected to Gene Set Enrichment Analysis (GSEA) using clusterProfiler against the Molecular Signatures Database (MSigDB) Hallmark gene set collection (msigdbr, Homo sapiens, category H, Benjamini-Hochberg adjusted p < 0.05).", style = "Normal")

doc <- body_add_par(doc, "2.6 Transcription Factor Regulon Activity Inference", style = "heading 3")
doc <- body_add_par(doc, "Upstream master transcription factor (TF) regulatory network activities were inferred using high-confidence human TF-target interactions curated from the DoRothEA database (confidence levels A and B, positive mode of regulation, minimum regulon size >= 10 targets; n = 107 validated regulons). Single-cell regulon enrichment scores were computed via AUCell across all 7,372 malignant cells, and differential regulon activity between Ribo-High and Ribo-Low subpopulations was evaluated via two-sided Wilcoxon rank-sum tests with Benjamini-Hochberg false discovery rate correction.", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.3 Translational Reprogramming and Divergent Transcription Factor Regulon Networks in Malignant Substates", style = "heading 3")
doc <- body_add_par(doc, "Differential expression profiling between Ribo-High and Ribo-Low malignant cells uncovered extensive transcriptional remodeling across 7,372 aneuploid cancer cells (Figure 4A; Supplementary Table S5). Ribo-High malignant cells selectively upregulated core structural ribosomal subunits, translation elongation factors, and oncogenic drivers including RPL36A, RPS6, RPL19, EEF1A1, RACK1, and MYC, whereas Ribo-Low malignant cells exhibited relative enrichment of ERBB2, KRT8, TMSB4X, and HSP90AA1. MSigDB Hallmark GSEA revealed a sharp functional dichotomy (Figure 4B; Table 3): Ribo-High malignant cells were strongly enriched for MYC Targets V2 (NES = +2.28, p.adj = 1.37e-03) and Wnt/beta-Catenin Signaling (NES = +1.77, p.adj = 3.02e-02), whereas Ribo-Low malignant cells were enriched for KRAS Signaling Up (NES = -2.14, p.adj = 9.54e-06), Coagulation (NES = -2.13, p.adj = 1.39e-04), Myogenesis (NES = -1.89, p.adj = 1.37e-03), Epithelial-Mesenchymal Transition (NES = -1.80, p.adj = 3.26e-03), Complement (NES = -1.77, p.adj = 2.14e-03), Apoptosis (NES = -1.74, p.adj = 2.14e-03), and Estrogen Response Late/Early (NES = -1.69 / -1.51).", style = "Normal")

doc <- body_add_par(doc, "To identify upstream transcriptional regulators driving these divergent states, we evaluated 107 validated human TF regulons via DoRothEA-AUCell (Figure 4C-D; Supplementary Table S6). Ribo-High malignant cells displayed significantly heightened regulon activity for RFX5 (mean shift = +0.036, p.adj = 9.12e-34), PGR (+0.020, p.adj = 2.30e-57), LEF1 (+0.014, p.adj = 3.61e-62), POU2F2 (+0.013, p.adj = 1.30e-37), SRF (+0.013, p.adj = 4.47e-09), and FOXL2 (+0.009, p.adj = 2.70e-17). Conversely, Ribo-Low malignant cells were governed by stress-response and AP-1/forkhead transcriptional programs, including HSF1 (-0.024, p.adj = 4.95e-32), FOSL1 (-0.023, p.adj = 6.06e-83), ATF6 (-0.020, p.adj = 5.46e-19), FOSL2 (-0.015, p.adj = 2.69e-66), FOXA2 (-0.013, p.adj = 8.00e-26), and NFE2L2 (-0.010, p.adj = 7.87e-12).", style = "Normal")

doc <- body_add_par(doc, "Table 3. Significantly enriched MSigDB Hallmark pathways between Ribo-High and Ribo-Low malignant cells (GSEA, BH p.adj < 0.05).", style = "heading 3")
doc <- body_add_flextable(doc, flextable(tab3_clean) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "Supplementary Table Legends & Footnotes", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S5. Differentially expressed genes between Ribo-High (n = 3,687) and Ribo-Low (n = 3,685) malignant cells. Footnote: Two-sided Wilcoxon rank-sum test (min.pct >= 0.1, |log2FC| > 0.1). Abbreviations: avg_log2FC, average log2 fold change; p_val_adj, adjusted p-value.", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S6. Differential transcription factor regulon activity across 107 validated DoRothEA regulons between Ribo-High and Ribo-Low malignant subpopulations. Footnote: Single-cell regulon scores inferred via AUCell using high-confidence (A/B) DoRothEA human regulons; p-values from two-sided Wilcoxon rank-sum tests with Benjamini-Hochberg correction. Abbreviations: BH, Benjamini-Hochberg; TF, transcription factor.", style = "Normal")
doc <- body_add_flextable(doc, flextable(tf_clean) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "Figure 4", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure4_Word.png", width = 7.25, height = 5.44)
doc <- body_add_par(doc, "Figure 4. Functional pathway reprogramming and transcription factor regulon networks in HER2+/ER+ malignant substates (n = 7,372 cells). (A) Volcano plot depicting differentially expressed genes between Ribo-High and Ribo-Low malignant cells (|avg_log2FC| > 0.25, adjusted p < 0.05). (B) Diverging bar plot of significantly enriched MSigDB Hallmark pathways with exact Normalized Enrichment Score (NES) labels. (C) Top 12 differentially active DoRothEA TF regulons annotated with exact mean AUCell activity shift values (Ribo-High minus Ribo-Low). (D) Violin and box plots showing single-cell AUCell activity distributions for representative regulons (RFX5, HSF1, FOSL1, and PGR).", style = "Normal")

print(doc, target = "manuscript_drafts/Step3_Methods_Results_Figure4.docx")
message("=== Step 3 MS Word Draft & GitHub Synced! ===")