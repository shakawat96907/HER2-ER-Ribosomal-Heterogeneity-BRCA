library(dplyr); library(officer); library(flextable)
tab5 <- read.csv("results/tables/Table5_Pseudotime_Gene_Correlations.csv")
colnames(tab5) <- c("Gene Symbol", "Spearman Rho", "P-value")

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 5: Malignant Pseudotime Trajectory & Dynamic Kinetics", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.8 Single-Cell Pseudotime Trajectory Inference", style = "heading 3")
doc <- body_add_par(doc, "To reconstruct the continuous evolutionary dynamics between Ribo-Low and Ribo-High malignant subpopulations across all 7,372 aneuploid cancer cells, single-cell trajectory inference was performed using Slingshot (v2.16.0) on the re-embedded malignant UMAP manifold (FindVariableFeatures, nfeatures = 2000; RunPCA, npcs = 20; RunUMAP, dims = 1:15). Principal curves (slingshot) were rooted in the Ribo-Low Malignant cluster (start.clus = 'Ribo-Low Malignant') to derive continuous pseudotime values per cell (slingPseudotime). Differences in pseudotime distributions between malignant substates were evaluated via two-sided Wilcoxon rank-sum tests, and dynamic transcriptional kinetics along pseudotime were quantified using two-sided Spearman rank correlations alongside generalized additive model (GAM) smoothing curves.", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.5 Evolutionary Trajectory Modeling Reveals Receptor Switching and Ribosomal Paralog Divergence", style = "heading 3")
doc <- body_add_par(doc, "Single-cell pseudotime reconstruction via Slingshot mapped a continuous cellular progression originating in the Ribo-Low Malignant compartment and culminating in the Ribo-High Malignant state (Figure 6A-B). Quantitative distribution analysis confirmed a highly significant pseudotime shift between the two subpopulations, with Ribo-High Malignant cells exhibiting markedly higher median pseudotime than Ribo-Low Malignant cells (32.86 vs. 20.06, two-sided Wilcoxon p < 2.0e-16) (Figure 6C).", style = "Normal")
doc <- body_add_par(doc, "Tracking transcriptional kinetics along the inferred evolutionary axis uncovered a coordinated receptor switch and subunit-specific ribosomal remodeling (Figure 6D; Table 5). Specifically, advancing pseudotime was strongly associated with progressive downregulation of ERBB2 (Spearman rho = -0.4370, p < 1.0e-300) alongside steady upregulation of ESR1 (rho = +0.4022, p = 8.09e-285) and MYC (rho = +0.2801, p = 5.65e-133). Concurrently, translation elongation and specific ribosomal components surged along the trajectory - led by EEF1A1 (rho = +0.4836, p < 1.0e-300), RPS6 (rho = +0.3921, p = 1.52e-269), RPS18 (rho = +0.3251, p = 4.47e-181), RPL36A (rho = +0.2709, p = 3.90e-124), and RPL19 (rho = +0.2676, p = 4.69e-121) - whereas RPL10 (rho = -0.1820, p = 6.26e-56) and RPL30 (rho = -0.1454, p = 4.19e-36) exhibited significant inverse trajectories.", style = "Normal")

doc <- body_add_par(doc, "Table 5. Spearman rank correlations of ribosomal, translational, and oncogenic transcripts with inferred malignant pseudotime (n = 7,372 cells).", style = "heading 3")
doc <- body_add_flextable(doc, flextable(tab5) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "Figure 6", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure6_Word.png", width = 7.25, height = 5.44)
doc <- body_add_par(doc, "Figure 6. Single-cell evolutionary trajectory and dynamic transcriptional kinetics across HER2+/ER+ malignant substates (n = 7,372 cells). (A) UMAP projection of malignant cells colored by ribosomal state with the Slingshot principal trajectory curve overlaid. (B) Continuous inferred pseudotime projected onto the malignant manifold. (C) Violin and box plots comparing pseudotime distributions between Ribo-High (median = 32.86) and Ribo-Low (median = 20.06) malignant subpopulations (two-sided Wilcoxon rank-sum test). (D) Generalized additive model (GAM)-smoothed expression trajectories of RPS6, RPL19, MYC, ESR1, and ERBB2 across pseudotime.", style = "Normal")

print(doc, target = "manuscript_drafts/Step5_Methods_Results_Figure6.docx")
message("=== SAVED Step5_Methods_Results_Figure6.docx! ===")
