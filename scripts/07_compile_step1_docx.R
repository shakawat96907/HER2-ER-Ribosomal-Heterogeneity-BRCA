suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(officer); library(flextable)
})

merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")
tabs1_161 <- read.csv("results/tables/TableS1_GSE161529_ER_HER2_Screening.csv")

# Calculate exact epithelial ESR1+ and ERBB2+ percentages for GSE176078 samples too
gse176_sids <- c("GSM5354513", "GSM5354521")
s1_176 <- data.frame()
for (sid in gse176_sids) {
  sub <- subset(merged, subset = sample_id == sid)
  epi <- which(sub$CellType == "Epithelial")
  esr1_p <- round(mean(FetchData(sub, vars = "ESR1")[epi, 1] > 0) * 100, 2)
  erbb2_p <- round(mean(FetchData(sub, vars = "ERBB2")[epi, 1] > 0) * 100, 2)
  s1_176 <- rbind(s1_176, data.frame(
    Dataset = "GSE176078", Sample = sid, Total_Cells = ncol(sub), Epi_Cells = length(epi),
    ESR1_Pos_Pct = esr1_p, ERBB2_Pos_Pct = erbb2_p, Status = "Included (HER2+/ER+)"
  ))
}

tabs1_161$Dataset <- "GSE161529"
tabs1_161 <- tabs1_161[, colnames(s1_176)]
full_tabs1 <- rbind(s1_176, tabs1_161)

write.csv(full_tabs1, "results/tables/TableS1_Full_Cohort_ER_HER2_Screening.csv", row.names = FALSE)
print(full_tabs1)

# Clean Table 1 & Full Table S1 for MS Word
tab1 <- read.csv("results/tables/Table1_HER2_ER_Cohort_CellCounts.csv", row.names = 1)
tab1_clean <- data.frame(
  `Sample ID` = rownames(tab1), `Epithelial` = tab1$Epithelial, `T/NK Cells` = tab1$T_NK_Cells,
  `B/Plasma Cells` = tab1$B_Plasma, `Myeloid` = tab1$Myeloid, `Fibroblasts` = tab1$Fibroblasts,
  `Endothelial` = tab1$Endothelial, `Total Cells` = tab1$Total_Cells, check.names = FALSE
)
tab1_clean <- rbind(tab1_clean, data.frame(
  `Sample ID` = "Total", `Epithelial` = sum(tab1_clean$Epithelial), `T/NK Cells` = sum(tab1_clean$`T/NK Cells`),
  `B/Plasma Cells` = sum(tab1_clean$`B/Plasma Cells`), `Myeloid` = sum(tab1_clean$Myeloid),
  `Fibroblasts` = sum(tab1_clean$Fibroblasts), `Endothelial` = sum(tab1_clean$Endothelial),
  `Total Cells` = sum(tab1_clean$`Total Cells`), check.names = FALSE
))

tabs1_clean <- data.frame(
  `Dataset` = full_tabs1$Dataset, `Sample ID` = full_tabs1$Sample, `Total Cells` = full_tabs1$Total_Cells,
  `Epithelial Cells` = full_tabs1$Epi_Cells, `ESR1+ (%)` = full_tabs1$ESR1_Pos_Pct,
  `ERBB2+ (%)` = full_tabs1$ERBB2_Pos_Pct, `Cohort Status` = full_tabs1$Status, check.names = FALSE
)

doc <- read_docx()
doc <- body_add_par(doc, "Manuscript Draft — Step 1: Verified HER2+/ER+ scRNA-seq Cohort & TME Atlas", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.1 Single-Cell RNA-Sequencing Data Acquisition and Stringent HER2+/ER+ Cohort Curation", style = "heading 3")
doc <- body_add_par(doc, "Publicly available single-cell RNA-sequencing (scRNA-seq) datasets of primary human breast carcinomas were retrieved from the Gene Expression Omnibus (GEO) repository under accession numbers GSE176078 (Wu et al., 2021) and GSE161529 (Pal et al., 2021). To ensure strict molecular fidelity to the double-positive (HER2+/ER+, Luminal B-like HER2-enriched) breast cancer subtype and exclude confounding transcriptional profiles from HER2+/ER- or triple-negative tumors, we implemented a two-tier clinical and single-cell receptor verification pipeline across eight candidate HER2-positive specimens (n = 2 from GSE176078 and n = 6 from GSE161529; Supplementary Table S1). Clinically verified HER2+/ER+ primary tumors (GSM5354513 [CID3586] and GSM5354521 [CID4066]) were extracted from GSE176078, while six treatment-naive HER2-enriched primary tumors in GSE161529 (GSM4909289-GSM4909294) were systematically screened at single-cell resolution within the epithelial compartment (EPCAM+ or KRT18+ cells), retaining only specimens demonstrating robust co-positivity for both ESR1 (>=5% of epithelial cells) and ERBB2 (>=10% of epithelial cells).", style = "Normal")

doc <- body_add_par(doc, "2.2 Quality Control, Doublet Removal, Batch Integration, and Lineage Annotation", style = "heading 3")
doc <- body_add_par(doc, "All scRNA-seq preprocessing and integrative analyses were executed in R (v4.5.1) using Seurat (v5). Low-quality cells were filtered out based on detected gene counts (nFeature_RNA < 200 or > 7,500), unique molecular identifier counts (nCount_RNA < 500), or mitochondrial transcript proportions (percent.mt >= 20%). Potential heterotypic doublets were predicted and eliminated independently within each tumor specimen using DoubletFinder (v2.0.6) assuming a 6% expected doublet formation rate (pN = 0.25, pK = 0.09, top 15 principal components). Filtered singlet objects across the five confirmed HER2+/ER+ tumors were merged, log-normalized (NormalizeData), and scaled across the top 2,500 highly variable features while regressing out percent.mt. Inter-patient technical batch effects were harmonized using Harmony (RunHarmony, grouped by sample_id), followed by UMAP dimensionality reduction and shared nearest-neighbor (SNN) graph-based clustering (FindNeighbors and FindClusters, resolution = 0.6). Six major cellular compartments were annotated using canonical lineage markers: Epithelial/Tumor cells (EPCAM, KRT8, KRT18, KRT19, ERBB2, ESR1), T/NK cells (CD3D, CD3E, CD8A, CD4, IL7R, NKG7), Myeloid cells (CD68, LYZ, AIF1, C1QA, FCGR3A), B/Plasma cells (CD79A, MS4A1, MZB1, JCHAIN, IGHG1), Fibroblasts (COL1A1, COL1A2, DCN, ACTA2, FAP), and Endothelial cells (PECAM1, VWF, PLVAP, CLDN5).", style = "Normal")

doc  theme_booktabs() |> autofit() |> bold(part = "header") |> bold(i = nrow(tab1_clean), part = "body") |> hline(i = nrow(tab1_clean) - 1, border = officer::fp_border(color = "black", width = 1))
doc <- body_add_flextable(doc, ft1)

doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S1. Clinical and single-cell epithelial ESR1 and ERBB2 receptor screening across all candidate HER2-positive breast tumors in GSE176078 and GSE161529 (n = 8).", style = "heading 3")
doc <- body_add_flextable(doc, flextable(tabs1_clean) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc, "Figure 2 Legend", style = "heading 3")
doc <- body_add_par(doc, "Figure 2. Single-cell transcriptomic landscape of verified HER2+/ER+ primary breast cancer (n = 5 tumors; 36,118 cells). (A) Horizontal bar chart showing the number of high-quality singlets retained per patient specimen across GSE161529 and GSE176078 following quality control and DoubletFinder filtering. (B) Harmony-integrated UMAP projection of 36,118 single cells color-coded by six major cell lineages. (C) Bubble dot plot displaying average normalized expression (color gradient) and percentage of expressing cells (dot size) for canonical lineage markers, ERBB2, and ESR1. (D) Stacked bar chart illustrating relative cellular proportions (%) across all five HER2+/ER+ tumors ordered consistently with Panel A.", style = "Normal")

print(doc, target = "manuscript_drafts/Step1_Methods_Results_Figure2.docx")