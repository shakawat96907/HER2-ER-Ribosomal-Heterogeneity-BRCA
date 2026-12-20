library(officer)
t1  <- read.csv("results/tables/main_tables/Table1_TME_Lineage_and_Harmony_Diagnostics.csv")
ts1 <- read.csv("results/tables/supplementary_tables/TableS01_Cohort_Receptor_Verification.csv")
tot_cells <- format(sum(t1$Total_Cells), big.mark = ",")
epi_row   <- t1[t1$cell_type == "Epithelial", ]
t_row     <- t1[t1$cell_type == "T cells", ]

doc <- read_docx()
doc <- body_add_par(doc, "Single-Cell and Multi-Cohort Transcriptomic Dissection of Cytoplasmic Ribosomal Protein Expression in HER2+/ER+ Breast Cancer", style = "heading 1")
doc <- body_add_par(doc, "Shakawat Hossain1, Tasnuba Tasnim Tuba1, Farjana Islam1*")
doc <- body_add_par(doc, "1Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology, Sylhet-3114, Bangladesh")
doc <- body_add_par(doc, "Corresponding Author: Dr. Farjana Islam (farjana-bmb@sust.edu)")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.1 Single-Cell RNA-Sequencing Data Acquisition and Receptor Verification", style = "heading 3")
doc <- body_add_par(doc, "Publicly available single-cell RNA-sequencing (scRNA-seq) datasets of primary human breast carcinomas were retrieved from the Gene Expression Omnibus (GEO) repository under accession numbers GSE176078 and GSE161529. Across eight candidate HER2-positive primary specimens (two clinically annotated HER2+/ER+ tumors from GSE176078 and six PAM50 HER2-enriched tumors from GSE161529; Supplementary Table S01), epithelial compartments (EPCAM+ or KRT18+) were evaluated at single-cell resolution. Tumors meeting epithelial co-expression thresholds (ESR1+ >= 5.0% and ERBB2+ >= 10.0%) or clinical HER2+/ER+ annotation with ERBB2+ >= 10.0% (retaining CID3586 at 4.37% ESR1+, evaluated in sensitivity analyses) were retained, yielding five verified HER2+/ER+ primary tumors.")

doc <- body_add_par(doc, "2.2 Quality Control, Sample-Specific Doublet Removal, and Harmony Integration", style = "heading 3")
doc <- body_add_par(doc, "All scRNA-seq analyses were executed in R (v4.5.1) using Seurat (v5). Low-quality cells were excluded (nFeature_RNA < 200 or > 7,500, nCount_RNA < 500, or percent.mt >= 20%). Potential heterotypic doublets were removed independently per specimen using sample-specific optimal neighborhood parameters (pK determined via paramSweep maximization, pN = 0.25, 6% expected doublet rate). Filtered singlets across the five verified HER2+/ER+ tumors were log-normalized, scaled across the top 2,500 variable features while regressing out percent.mt, and integrated across patients using Harmony (top 25 dimensions). Batch mixing efficiency was quantified using the patient-level inverse Simpson index (iLISI), and eight tumor microenvironment (TME) lineages were annotated using canonical markers (Figure 2; Table 1).")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.1 Single-Cell Transcriptomic Atlas of Verified HER2+/ER+ Breast Cancer", style = "heading 3")
res31 <- sprintf("Screening of eight candidate HER2-positive specimens curated five verified HER2+/ER+ primary tumors comprising %s quality-controlled, doublet-filtered single cells after sample-specific pK optimization (Supplementary Table S01). Harmony integration substantially improved inter-patient mixing, increasing median patient iLISI from %.2f (pre-Harmony PCA) to %.2f (post-Harmony; Figure 2A-C; Table 1). Unsupervised clustering resolved eight canonical TME lineages dominated by Epithelial cells (n = %s; %.2f%%) and T cells (n = %s; %.2f%%), with distinct expression of lineage markers (Figure 2D; Table 1).",
  tot_cells, t1$Median_iLISI_Pre[1], t1$Median_iLISI_Post[1],
  format(epi_row$Total_Cells, big.mark = ","), epi_row$Percentage,
  format(t_row$Total_Cells, big.mark = ","), t_row$Percentage)
doc <- body_add_par(doc, res31)

print(doc, target = "manuscript_drafts/Revised_Manuscript_Draft.docx")
message("SUCCESS: Saved manuscript_drafts/Revised_Manuscript_Draft.docx")
