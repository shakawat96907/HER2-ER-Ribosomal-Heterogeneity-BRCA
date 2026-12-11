suppressPackageStartupMessages({
  library(dplyr); library(officer); library(flextable)
})

tab4 <- read.csv("results/tables/Table4_CellChat_Top_Signaling_Pathways.csv") |> head(12)
colnames(tab4) <- c("Signaling Pathway", "Interactions", "Ribo-High Out", "Ribo-Low Out", "Ribo-High In", "Ribo-Low In", "Total Prob.")

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 4: Intercellular Crosstalk & TME Signaling Networks", style = "heading 1")

doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.7 Intercellular Communication Network Inference", style = "heading 3")
doc <- body_add_par(doc, "To map how Ribo-High and Ribo-Low malignant substates interact with the surrounding tumor microenvironment, non-malignant diploid epithelial cells (n = 5,910) were excluded, and the remaining 30,208 cells spanning nine functional compartments—Ribo-High Malignant (n = 3,687), Ribo-Low Malignant (n = 3,685), T cells (n = 13,079), NK cells (n = 1,295), B cells (n = 2,367), plasma cells (n = 705), myeloid cells (n = 1,590), fibroblasts (n = 2,832), and endothelial cells (n = 968)—were analyzed using CellChat (v2) (CellChatDB.human, encompassing Secreted Signaling, ECM-Receptor, and Cell-Cell Contact interactions). To maintain balanced statistical representation across abundant immune lineages, each compartment was capped at a maximum of 1,800 randomly sampled cells. Overexpressed ligands and receptors (identifyOverExpressedGenes, do.fast = FALSE), population-size-weighted communication probabilities (computeCommunProb, type = 'triMean', population.size = TRUE, min.cells = 10), and pathway-level signaling networks (computeCommunProbPathway and aggregateNet) were inferred.", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.4 Intercellular Crosstalk and Immunosuppressive Signaling Hubs Across Malignant Ribosomal States", style = "heading 3")
doc <- body_add_par(doc, "Quantitative CellChat modeling across the nine TME compartments uncovered distinct global signaling topologies (Figure 5A-B). Fibroblasts emerged as the dominant signaling sender within the HER2+/ER+ TME (outgoing strength = 0.079; 244 interactions), whereas myeloid cells functioned as the primary signal receiver (incoming strength = 0.042; 102 interactions). Notably, Ribo-Low Malignant cells exhibited higher overall outgoing (0.040 vs. 0.031) and incoming (0.032 vs. 0.030) signaling intensities than Ribo-High Malignant cells, aligning with their EMT- and KRAS-enriched microenvironment-interactive transcriptional state.", style = "Normal")

doc <- body_add_par(doc, "Pathway-level decomposition with exact cumulative outgoing probabilities demonstrated that malignant signaling to the surrounding TME was led by MIF (Ribo-Low = 0.0115 vs. Ribo-High = 0.0103), MK (Midkine) (0.0097 vs. 0.0074), APP (0.0091 vs. 0.0051), CypA (0.0034 vs. 0.0034), CLDN (0.0028 vs. 0.0025), CD99 (0.0017 vs. 0.0012), and CDH (0.0009 vs. 0.0006) (Figure 5C; Table 4), whereas fibroblasts and endothelial cells reciprocally engaged both malignant substates via COLLAGEN (incoming probability: Ribo-Low = 0.0090, Ribo-High = 0.0079) and FN1 (0.0021 vs. 0.0018) extracellular matrix axes. Ligand-receptor dissection confirmed that both malignant subpopulations actively engage myeloid cells, B cells, T cells, and fibroblasts through MIF - (CD74+CXCR4), MIF - (CD74+CD44), APP - CD74, and MDK - NCL signaling axes (Figure 5D; Supplementary Table S7).", style = "Normal")

doc <- body_add_par(doc, "Table 4. Top intercellular signaling pathways involving Ribo-High and Ribo-Low malignant cells in the HER2+/ER+ tumor microenvironment.", style = "heading 3")
doc <- body_add_flextable(doc, flextable(tab4) |> theme_booktabs() |> autofit() |> bold(part = "header"))

doc <- body_add_par(doc, "Supplementary Table S7 Legend & Footnote", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S7. Complete catalog of statistically significant ligand-receptor interactions inferred across all nine HER2+/ER+ tumor microenvironment compartments via CellChat. Footnote: Communication probabilities were computed using the triMean method with population-size weighting (min.cells = 10, p < 0.05). Abbreviations: LR, ligand-receptor; prob, communication probability; pval, permutation p-value.", style = "Normal")

doc <- body_add_par(doc, "Figure 5", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure5_Word.png", width = 7.25, height = 5.49)
doc <- body_add_par(doc, "Figure 5. Intercellular communication networks across Ribo-High and Ribo-Low malignant substates and the HER2+/ER+ tumor microenvironment (n = 30,208 cells). (A) Scatter plot mapping total outgoing versus incoming interaction strength and total interaction count across nine TME compartments. (B) Heatmap displaying pairwise intercellular communication weight between sender and receiver cell lineages. (C) Grouped bar chart comparing cumulative outgoing communication probabilities (annotated with exact values) of top malignant-derived signaling pathways between Ribo-High and Ribo-Low tumor cells. (D) Bubble dot plot illustrating key malignant-to-TME ligand-receptor axes across immune and stromal targets.", style = "Normal")

print(doc, target = "manuscript_drafts/Step4_Methods_Results_Figure5.docx")
message("=== Step 4 MS Word Draft Updated! ===")
