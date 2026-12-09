suppressPackageStartupMessages({
  library(officer); library(flextable); library(dplyr)
})

tab1 <- read.csv("results/tables/Table1_HER2_ER_Cohort_CellCounts.csv", row.names = 1)
tabs1 <- read.csv("results/tables/TableS1_GSE161529_ER_HER2_Screening.csv")

doc <- read_docx()
doc <- body_add_par(doc, "Manuscript Draft — Step 1: HER2+/ER+ scRNA-seq Cohort Curation & TME Atlas", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.1 Single-Cell RNA-Sequencing Data Acquisition and HER2+/ER+ Cohort Curation", style = "heading 3")
m1 <- "Publicly available single-cell RNA-sequencing (scRNA-seq) datasets of primary human breast carcinomas were retrieved from the Gene Expression Omnibus (GEO) database under accession numbers GSE176078 (Wu et al., 2021) and GSE161529 (Pal et al., 2021). To ensure strict molecular fidelity to the double-positive (HER2+/ER+) breast cancer subtype and eliminate confounding transcriptional signals from HER2+/ER- or triple-negative tumors, we implemented a two-tier clinical and single-cell receptor verification pipeline. Clinically annotated HER2+/ER+ primary tumors (CID3586 [GSM5354513] and CID4066 [GSM5354521]) were extracted from GSE176078, while six HER2-enriched tumors in GSE161529 (GSM4909289-GSM4909294) were systematically screened within the epithelial compartment (EPCAM+ or KRT18+ cells), retaining only specimens demonstrating robust co-expression of both ESR1 (>=5% epithelial cells) and ERBB2 (>=10% epithelial cells)."
doc <- body_add_par(doc, m1, style = "Normal")

doc <- body_add_par(doc, "2.2 Quality Control, Doublet Removal, Batch Integration, and Lineage Annotation", style = "heading 3")
m2 <- "All scRNA-seq analyses were executed in R (v4.5.1) using Seurat (v5). Low-quality cells were excluded based on detected gene counts (<200 or >7,500 nFeature_RNA), UMI counts (<500 nCount_RNA), or >=20% mitochondrial transcript content (percent.mt). Heterotypic doublets were predicted and removed independently per tumor sample using DoubletFinder (v2.0.6) assuming a 6% expected doublet rate (pN = 0.25, pK = 0.09, top 15 PCs). Filtered singlets were merged, log-normalized, and scaled across the top 2,500 highly variable features with mitochondrial percentage regressed out. Inter-patient batch effects were corrected using Harmony (RunHarmony grouped by sample_id), followed by UMAP dimensionality reduction and shared nearest-neighbor clustering (top 25 Harmony dimensions, resolution = 0.6). Six major cell lineages were annotated using canonical markers: Epithelial/Tumor (EPCAM, KRT8, KRT18, KRT19, ERBB2, ESR1), T/NK cells (CD3D, CD3E, CD8A, CD4, IL7R, NKG7), Myeloid (CD68, LYZ, AIF1, C1QA, FCGR3A), B/Plasma (CD79A, MS4A1, MZB1, JCHAIN, IGHG1), Fibroblasts (COL1A1, COL1A2, DCN, ACTA2, FAP), and Endothelial cells (PECAM1, VWF, PLVAP, CLDN5)."
doc <- body_add_par(doc, m2, style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.1 Single-Cell Transcriptomic Atlas of Verified HER2+/ER+ Primary Breast Tumors", style = "heading 3")
r1 <- "To establish a high-confidence single-cell reference atlas of double-positive (HER2+/ER+) breast cancer without contamination from ER-negative or triple-negative subtypes, we applied a two-tier clinical and receptor co-expression screening strategy across primary tumors from GSE176078 and GSE161529 (Supplementary Table S1). In addition to the two clinically verified HER2+/ER+ specimens from GSE176078 (GSM5354513 [CID3586] and GSM5354521 [CID4066]), single-cell epithelial receptor profiling across six HER2-enriched tumors in GSE161529 identified three specimens with robust epithelial co-positivity for both ESR1 and ERBB2: GSM4909289 (ESR1+: 39.73%, ERBB2+: 83.82%), GSM4909293 (ESR1+: 75.10%, ERBB2+: 86.62%), and GSM4909294 (ESR1+: 7.81%, ERBB2+: 67.17%), whereas three ER-low tumors (GSM4909290, GSM4909291, and GSM4909292; ESR1+ < 2.5%) were excluded."
doc <- body_add_par(doc, r1, style = "Normal")

r2 <- "Following stringent quality control filtering and DoubletFinder singlet selection across these five confirmed HER2+/ER+ tumors, a total of 36,118 high-quality single cells were retained, ranging from 4,136 cells in GSM4909289 to 16,277 cells in GSM4909294 (Figure 2A; Table 1). Harmony batch integration effectively harmonized inter-patient technical variability while preserving biological lineage architecture across six major tumor microenvironment (TME) compartments: T/NK cells (n = 14,374; 39.80%), epithelial cells (n = 13,282; 36.77%), B/plasma cells (n = 3,072; 8.51%), fibroblasts (n = 2,832; 7.84%), myeloid cells (n = 1,590; 4.40%), and endothelial cells (n = 968; 2.68%). Bubble dot-plot visualization of canonical lineage markers confirmed sharp compartment specificity, with epithelial cells exhibiting pronounced co-expression of EPCAM, KRT18, ERBB2, and ESR1 (Figure 2C). Compositional profiling revealed substantial inter-tumoral heterogeneity in epithelial versus immune and stromal infiltration across individual HER2+/ER+ patients (Figure 2D)."
doc <- body_add_par(doc, r2, style = "Normal")

doc <- body_add_par(doc, "Table 1. Cellular composition across verified HER2+/ER+ primary breast tumor specimens.", style = "heading 3")
tab1_out <- cbind(Sample_ID = rownames(tab1), tab1)
doc <- body_add_flextable(doc, flextable(tab1_out) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S1. Single-cell epithelial ESR1 and ERBB2 receptor screening in GSE161529.", style = "heading 3")
doc <- body_add_flextable(doc, flextable(tabs1) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "", style = "Normal")
doc <- body_add_par(doc, "Figure 2 Legend", style = "heading 3")
cap2 <- "Figure 2. Single-cell transcriptomic landscape of verified HER2+/ER+ primary breast cancer. (A) Number of high-quality singlets retained per tumor specimen across GSE176078 and GSE161529 after quality control and DoubletFinder filtering. (B) Harmony-integrated UMAP projection of 36,118 single cells color-coded by six major cell lineages. (C) Bubble dot plot displaying average expression (color gradient) and percentage of expressing cells (dot size) for canonical lineage markers, ERBB2, and ESR1. (D) Stacked bar chart illustrating relative cellular proportions across individual HER2+/ER+ patients."
doc <- body_add_par(doc, cap2, style = "Normal")

print(doc, target = "manuscript_drafts/Step1_Methods_Results_Figure2.docx")
message("Saved: manuscript_drafts/Step1_Methods_Results_Figure2.docx")