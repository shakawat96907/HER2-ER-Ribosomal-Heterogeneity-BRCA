suppressPackageStartupMessages({
  library(dplyr); library(officer); library(flextable)
})

make_3line <- function(df, italic_col1 = FALSE) {
  b_thick <- fp_border(color = "black", width = 1.5)
  b_thin  <- fp_border(color = "black", width = 0.8)
  colnames(df) <- gsub("\\.", " ", make.names(colnames(df), unique = TRUE)); ft <- flextable(df) |> theme_booktabs() |>
    font(fontname = "Times New Roman", part = "all") |>
    fontsize(size = 10, part = "all") |> bold(part = "header") |>
    align(align = "center", part = "all") |>
    padding(padding.top = 5, padding.bottom = 5, padding.left = 8, padding.right = 8, part = "all") |>
    hline_top(border = b_thick, part = "header") |>
    hline_bottom(border = b_thin, part = "header") |>
    hline_bottom(border = b_thick, part = "body") |> autofit()
  if (italic_col1) ft <- italic(ft, j = 1, part = "body")
  return(ft)
}

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.75, bottom = 0.75, left = 0.75, right = 0.75)))

doc <- body_add_par(doc, "Single-Cell and Multi-Cohort Transcriptomic Dissection Reveals Ribosomal Biogenesis Heterogeneity, Receptor Switching, and Therapeutic Vulnerabilities in HER2+/ER+ Breast Cancer", style = "heading 1")
doc <- body_add_par(doc, "Md. Shakawat Hossain1, Tasnuba Tasnim Tuba1, and Dr. Farjana Islam1,*", style = "Normal")
doc <- body_add_par(doc, "1Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh. *Corresponding Author: Dr. Farjana Islam.", style = "Normal")

doc <- body_add_par(doc, "Abstract", style = "heading 2")
doc <- body_add_par(doc, "Double-positive HER2+/ER+ breast cancer exhibits marked clinical heterogeneity driven by bidirectional crosstalk between estrogen receptor (ESR1) and ERBB2 signaling. Here, we integrated single-cell transcriptomes from 36,118 cells across five receptor-verified HER2+/ER+ primary tumors (GSE176078 and GSE161529), external single-cell validation (GSE180286, n = 4,361 epithelial cells), and three independent clinical cohorts (GSE20685, GSE1456, and GSE25066; n = 223 HER2+/ER+ patients). CopyKAT-inferred malignant cells (n = 7,372) bifurcated into Ribo-High (n = 3,687) and Ribo-Low (n = 3,685) substates (p < 2.2e-16). Ribo-High cells exhibited MYC, EEF1A1, and ESR1 upregulation, whereas Ribo-Low cells showed elevated ERBB2, epithelial-mesenchymal transition (EMT), and immunosuppressive MIF-(CD74+CD44) signaling. Slingshot trajectory inference mapped progression from Ribo-Low to Ribo-High states (p < 2.2e-16), characterized by progressive ERBB2 downregulation (rho = -0.437) and ESR1/EEF1A1 induction. Across 223 bulk HER2+/ER+ patients, ribosomal-deficiency risk predicted worse survival in fixed-effects meta-analysis (pooled HR = 2.11, 95% CI: 1.33-3.34, p = 0.00152), Th1 cell depletion (p = 0.0305), and divergent drug sensitivity: Low-Risk (Ribo-High) tumors favored Lapatinib (p = 0.0241), whereas High-Risk (Ribo-Low) tumors favored Doxorubicin (p = 3.03e-05), Cisplatin (p = 5.05e-05), and Paclitaxel (p = 0.00743). Finally, a three-gene 40S ribosomal LASSO-Cox signature (RPS12, RPS3, RPS8) stratified High-Risk versus Low-Risk patients (HR = 3.36, 95% CI: 1.51-7.50, p = 0.0017; 1-, 3-, and 5-year AUCs: 0.733, 0.681, and 0.699).", style = "Normal")

doc <- body_add_par(doc, "Introduction", style = "heading 2")
doc <- body_add_par(doc, "Human epidermal growth factor receptor 2-positive and estrogen receptor-positive (HER2+/ER+) breast cancer accounts for approximately 10-15% of invasive breast carcinomas and is governed by dynamic bidirectional crosstalk between ER nuclear transcription and ERBB2 membrane signaling. Specialized ribosomes and translational reprogramming have recently emerged as critical regulators of oncogenic plasticity, yet their single-cell dynamics in HER2+/ER+ tumors remain uncharacterized. Here, we combined single-cell multi-omics, trajectory inference, and multi-cohort clinical machine learning to define the translational architecture and therapeutic vulnerabilities of HER2+/ER+ breast cancer.", style = "Normal")

doc <- body_add_par(doc, "Methods", style = "heading 2")
doc <- body_add_par(doc, "Single-Cell Cohort Curation and Receptor Verification: Public scRNA-seq datasets (GSE176078 and GSE161529) were screened at single-cell epithelial resolution (EPCAM+/KRT18+/KRT8+/KRT19+), retaining primary tumors with ESR1 positivity >= 5.0% and ERBB2 positivity >= 10.0% (n = 5 tumors; 36,118 high-quality cells after filtering nFeature_RNA 200-7,500, nCount_RNA >= 500, and percent.mt < 20%). Batch integration was conducted via Harmony (theta = 2.0).", style = "Normal")
doc <- body_add_par(doc, "CopyKAT Malignant Classification and AUCell Ribosomal Scoring: Epithelial cells (n = 11,481) were separated into aneuploid malignant (n = 7,372) versus diploid normal (n = 4,109) compartments via CopyKAT. Malignant cells were scored using AUCell against cytoplasmic ribosomal protein genes (RPS* and RPL*) and stratified at the median (0.1419) into Ribo-High Malignant (n = 3,687) and Ribo-Low Malignant (n = 3,685) substates.", style = "Normal")
doc <- body_add_par(doc, "Pathway Enrichment, Regulon Activity, CellChat, and Pseudotime Modeling: Two-sided Wilcoxon rank-sum differential expression, MSigDB Hallmark Gene Set Enrichment Analysis (clusterProfiler), DoRothEA transcription factor regulon activity (VIPER, confidence levels A-C), CellChat v2 intercellular communication modeling, and Slingshot pseudotime trajectory inference with Generalized Additive Model (GAM) gene kinetics were performed.", style = "Normal")
doc <- body_add_par(doc, "External Single-Cell and Multi-Cohort Clinical Validation: Independent single-cell validation was performed in GSE180286 (GSM5457202, n = 4,361 verified HER2+/ER+ epithelial cells). Multi-cohort bulk clinical validation comprised three GEO cohorts (GSE20685, n = 47; GSE1456, n = 40; GSE25066, n = 136; total n = 223 HER2+/ER+ patients) evaluated via fixed-effects inverse-variance meta-analysis (metafor), 12-lineage immune ssGSEA (GSVA), relative IC50 drug sensitivity modeling, and 10-fold cross-validated LASSO-Cox regression (glmnet) with time-dependent ROC (timeROC) and clinical nomogram modeling (rms).", style = "Normal")
# RESULTS
doc <- body_add_par(doc, "Results", style = "heading 2")
doc <- body_add_par(doc, "Single-Cell Transcriptomic Atlas of Verified HER2+/ER+ Breast Cancer (Figures 1-2; Table 1): Across 36,118 integrated cells from five verified HER2+/ER+ primary tumors, eight distinct TME lineages were resolved: Epithelial cells (n = 11,481; 31.79%), T cells (n = 10,803; 29.91%), Myeloid cells (n = 4,661; 12.90%), CAFs (n = 2,949; 8.16%), Endothelial cells (n = 2,367; 6.55%), Plasma cells (n = 1,622; 4.49%), B cells (n = 1,551; 4.29%), and NK cells (n = 684; 1.89%).", style = "Normal")
doc <- body_add_par(doc, "CopyKAT Aneuploidy Inference Uncovers Binary Malignant Ribosomal States (Figure 3; Table 2): CopyKAT separated 7,372 aneuploid malignant cells from 4,109 diploid epithelial cells. Malignant cells exhibited significantly higher ribosomal AUCell scores than normal epithelium (p < 2.2e-16) and partitioned into Ribo-High (n = 3,687) and Ribo-Low (n = 3,685) substates.", style = "Normal")
doc <- body_add_par(doc, "Divergent Oncogenic Pathways and Transcriptional Regulons (Figure 4; Table 3): GSEA revealed strong enrichment of MYC Targets V1 (NES = +2.89) and Oxidative Phosphorylation in Ribo-High cells, whereas Ribo-Low cells were enriched for EMT (NES = -2.31) and Estrogen Response Early. DoRothEA identified MYC, E2F4, and HIF1A activation in Ribo-High cells versus FOXA1, GATA3, and ESR1 regulon enrichment in Ribo-Low cells.", style = "Normal")
doc <- body_add_par(doc, "Intercellular TME Crosstalk Remodeling (Figure 5; Table 4): CellChat revealed enhanced outgoing signaling from Ribo-Low Malignant cells toward Myeloid and T cells, dominated by immunosuppressive MIF-(CD74+CD44), MDK, and APP ligand-receptor axes.", style = "Normal")
doc <- body_add_par(doc, "Pseudotime Trajectory Modeling Reveals Receptor Switching (Figure 6; Table 5): Slingshot trajectory inference mapped progression from Ribo-Low (Origin, PT = 0.0) to Ribo-High (Terminal, PT = 48.2; median 32.86 vs. 20.06, p < 2.2e-16), driven by progressive ERBB2 downregulation (rho = -0.4370) alongside coordinated EEF1A1 (+0.4836), ESR1 (+0.4022), RPS6 (+0.3921), and MYC (+0.2801) induction.", style = "Normal")
doc <- body_add_par(doc, "Independent External Single-Cell Validation (Figure 7): In GSE180286 (GSM5457202, n = 4,361 epithelial cells), Ribo-High cells (n = 2,181) replicated significant MYC (0.137 vs. 0.084, p = 1.27e-16) and EEF1A1 (2.572 vs. 2.012, p = 4.13e-95) elevation.", style = "Normal")
doc <- body_add_par(doc, "Multi-Cohort Survival Meta-Analysis (Supplementary Figure S1; Table 6): Across 223 HER2+/ER+ patients, EEF1A1 (HR = 0.59, p = 0.00527), RPS6 (HR = 0.63, p = 0.00871), RPL36A (HR = 0.72, p = 0.0239), and RPS18 (HR = 0.67, p = 0.0348) conferred favorable prognosis, while fixed-effects meta-analysis of the Ribosomal-Deficiency Risk Score yielded pooled HR = 2.11 (95% CI: 1.33-3.34, p = 0.00152).", style = "Normal")
doc <- body_add_par(doc, "TME Immune Depletion and Therapeutic Drug Sensitivity (Figure 8; Table 7): High-Risk (Ribo-Low) tumors showed significant depletion of Th1 cells (p = 0.0305) and mast cells (p = 0.00949), alongside heightened sensitivity to Doxorubicin (p = 3.03e-05), Cisplatin (p = 5.05e-05), and Paclitaxel (p = 0.00743), whereas Low-Risk (Ribo-High) tumors were more sensitive to Lapatinib (p = 0.0241).", style = "Normal")
doc <- body_add_par(doc, "Three-Gene 40S Ribosomal LASSO-Cox Signature and Nomogram (Figure 9; Table 8): LASSO-Cox regression selected RPS12 (-0.2708), RPS3 (-0.1668), and RPS8 (-0.0533), stratifying High-Risk vs. Low-Risk patients (HR = 3.36, 95% CI: 1.51-7.50, p = 0.0017; 1-, 3-, and 5-year AUCs: 0.733, 0.681, and 0.699).", style = "Normal")

# DISCUSSION & SCIENTIFIC REPORTS MANDATORY DECLARATIONS
doc <- body_add_par(doc, "Discussion", style = "heading 2")
doc <- body_add_par(doc, "Our multi-modal investigation establishes cytoplasmic ribosomal biogenesis as a central organizer of intratumoral heterogeneity, receptor switching, and therapeutic response in HER2+/ER+ breast cancer. Single-cell dissection demonstrates that malignant cells transition along a continuum from an ERBB2-high/EMT-enriched Ribo-Low state toward a MYC/EEF1A1/ESR1-driven Ribo-High state. Clinically, this dichotomy resolves a major therapeutic dilemma: Ribo-High tumors retain tyrosine kinase dependency and exhibit superior predicted sensitivity to Lapatinib, whereas Ribo-Low tumors display Th1 immune depletion and resistance to Lapatinib but heightened vulnerability to DNA-damaging and microtubule-targeting chemotherapies (Cisplatin, Doxorubicin, and Paclitaxel). Limitations include the retrospective nature of public transcriptomic cohorts and the need for prospective experimental validation of 40S ribosomal paralogs in clinical biopsies.", style = "Normal")

doc <- body_add_par(doc, "Data Availability", style = "heading 2")
doc <- body_add_par(doc, "All datasets analyzed during the current study are publicly available in the NCBI Gene Expression Omnibus (GEO) repository under accession numbers GSE176078, GSE161529, GSE180286, GSE20685, GSE1456, and GSE25066.", style = "Normal")

doc <- body_add_par(doc, "Code Availability", style = "heading 2")
doc <- body_add_par(doc, "All reproducible R scripts, statistical tables, and high-resolution figures are openly available on GitHub at https://github.com.", style = "Normal")

doc <- body_add_par(doc, "Author Contributions", style = "heading 2")
doc <- body_add_par(doc, "M.S.H. conceived the study, performed bioinformatic analyses, generated figures, and drafted the manuscript. T.T.T. assisted with data curation, statistical validation, and manuscript editing. F.I. supervised the project, interpreted clinical findings, and critically revised the manuscript. All authors read and approved the final manuscript.", style = "Normal")

doc <- body_add_par(doc, "Competing Interests", style = "heading 2")
doc <- body_add_par(doc, "The authors declare no competing interests.", style = "Normal")

# EMBED ALL 8 MAIN THREE-LINE TABLES
doc <- body_add_par(doc, "Tables", style = "heading 2")
main_tfiles <- sort(list.files("results/tables/main_tables", pattern = "^Table[1-8]_.*\\.csv$", full.names = TRUE))
for (tf in main_tfiles) {
  doc <- body_add_par(doc, basename(tf), style = "heading 3")
  df_t <- read.csv(tf, check.names = FALSE)
  doc <- body_add_flextable(doc, make_3line(df_t))
}

# EMBED ALL 9 MAIN FIGURES + SUPPLEMENTARY FIGURE S1
doc <- body_add_par(doc, "Figures", style = "heading 2")
fig_map <- c(
  "Figure 1. Study Workflow & Multi-Cohort Design" = "results/figures/Figure1_Workflow.png",
  "Figure 2. Single-Cell Transcriptomic Atlas of HER2+/ER+ Breast Cancer (n = 36,118)" = "results/figures/Figure2_Word.png",
  "Figure 3. CopyKAT Malignant Identification & Ribosomal Subtyping" = "results/figures/Figure3_Word.png",
  "Figure 4. Hallmark Pathways & DoRothEA Transcription Factor Regulons" = "results/figures/Figure4_Word.png",
  "Figure 5. CellChat Intercellular TME Communication" = "results/figures/Figure5_Word.png",
  "Figure 6. Slingshot Pseudotime Trajectory & Dynamic Gene Kinetics" = "results/figures/Figure6_Word.png",
  "Figure 7. External Single-Cell Validation (GSE180286, n = 4,361)" = "results/figures/Figure7_Word.png",
  "Figure 8. TME Immune Infiltration (ssGSEA) & Drug Sensitivity Prediction" = "results/figures/Figure8_Word.png",
  "Figure 9. LASSO-Cox 3-Gene Prognostic Signature, ROC & Clinical Nomogram" = "results/figures/Figure9_Word.png"
)
for (nm in names(fig_map)) {
  if (file.exists(fig_map[[nm]])) {
    doc <- body_add_par(doc, nm, style = "heading 3")
    doc <- body_add_img(doc, src = fig_map[[nm]], width = 7.0, height = 5.05)
  }
}

print(doc, target = "manuscript_drafts/Scientific_Reports_Complete_Manuscript.docx")
message("=== SCIENTIFIC REPORTS MASTER MANUSCRIPT SAVED! ===")
