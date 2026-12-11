suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel); library(ragg); library(officer); library(flextable)
})

cellchat <- readRDS("results/rds/04_cellchat_HER2_ER_TME.rds")
df_net <- subsetCommunication(cellchat)
ribo_path_summary <- read.csv("results/tables/Table4_CellChat_Top_Signaling_Pathways.csv")

count_mat <- cellchat@net$count; weight_mat <- cellchat@net$weight
grp_summary <- data.frame(
  Cell_Group = rownames(count_mat),
  Outgoing_Count = rowSums(count_mat), Incoming_Count = colSums(count_mat),
  Outgoing_Strength = round(rowSums(weight_mat), 3), Incoming_Strength = round(colSums(weight_mat), 3)
)

pub_theme <- theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 14.5, color = "black"),
        axis.text = element_text(face = "plain", size = 13.5, color = "black"),
        legend.title = element_text(face = "bold", size = 13.5),
        legend.text = element_text(face = "plain", size = 13, color = "black"),
        axis.line = element_line(linewidth = 0.9, color = "black"),
        axis.ticks = element_line(linewidth = 0.9, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

p5A <- ggplot(grp_summary, aes(x = Outgoing_Strength, y = Incoming_Strength, color = Cell_Group, size = Outgoing_Count + Incoming_Count)) +
  geom_point(alpha = 0.88) + geom_text_repel(aes(label = Cell_Group), size = 4.8, color = "black", max.overlaps = 20) +
  scale_size_continuous(range = c(5, 13), name = "Total\nInteractions") + guides(color = "none") +
  labs(title = "A. TME Signaling Roles (Outgoing vs. Incoming Strength)", x = "Outgoing Interaction Strength", y = "Incoming Interaction Strength") + pub_theme

hm_df <- as.data.frame(as.table(weight_mat)); colnames(hm_df) <- c("Sender", "Receiver", "Strength")
p5B <- ggplot(hm_df, aes(x = Receiver, y = factor(Sender, levels = rev(rownames(weight_mat))), fill = Strength)) +
  geom_tile(color = "white", linewidth = 0.6) + geom_text(aes(label = sprintf("%.2f", Strength)), size = 4.0, color = "black") +
  scale_fill_gradient(low = "#F7FBFF", high = "#B2182B", name = "Weight") +
  labs(title = "B. Intercellular Communication Weight Matrix", x = "Target (Receiver) Lineage", y = "Source (Sender) Lineage") +
  pub_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 12.5), axis.text.y = element_text(size = 12.5), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9))

top_p <- head(ribo_path_summary, 10) |>
  dplyr::select(pathway_name, `Ribo-High Malignant` = RiboHigh_Out, `Ribo-Low Malignant` = RiboLow_Out) |>
  pivot_longer(cols = c("Ribo-High Malignant", "Ribo-Low Malignant"), names_to = "Subtype", values_to = "Strength") |>
  mutate(lbl = ifelse(Strength > 0, sprintf("%.4f", Strength), "0"))

p5C <- ggplot(top_p, aes(x = reorder(pathway_name, Strength), y = Strength, fill = Subtype)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7, color = "black", linewidth = 0.5) +
  geom_text(aes(label = lbl), position = position_dodge(width = 0.78), hjust = -0.1, size = 4.0, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(0, 0.015), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4"), name = NULL) +
  labs(title = "C. Top Malignant Outgoing Signaling Pathways", x = "Signaling Pathway", y = "Cumulative Communication Probability") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(size = 13))

top_lr_names <- df_net |>
  filter(source %in% c("Ribo-High Malignant", "Ribo-Low Malignant"), target %in% c("T Cells", "Myeloid", "Fibroblasts")) |>
  group_by(interaction_name_2) |> summarise(mp = max(prob), .groups = "drop") |> arrange(desc(mp)) |> head(10) |> pull(interaction_name_2)

lr_plot_df <- df_net |>
  filter(source %in% c("Ribo-High Malignant", "Ribo-Low Malignant"), target %in% c("T Cells", "NK Cells", "Myeloid", "Fibroblasts", "Endothelial"), interaction_name_2 %in% top_lr_names) |>
  mutate(Pair = paste0(gsub(" Malignant", "", source), " -> ", target))

p5D <- ggplot(lr_plot_df, aes(x = Pair, y = interaction_name_2, size = prob, color = prob)) +
  geom_point() + scale_color_viridis_c(option = "plasma", name = "Comm.\nProb.") + scale_size_continuous(range = c(3, 8.5), name = "Prob.") +
  labs(title = "D. Key Malignant-to-TME Ligand-Receptor Axes", x = "Sender -> Receiver Axis", y = "Ligand - Receptor Pair") +
  pub_theme + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 12), axis.text.y = element_text(size = 12.5), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9))

fig5 <- (p5A | p5B) / (p5C | p5D) + plot_layout(heights = c(1.05, 1.15), widths = c(1.05, 1.18))
agg_tiff("results/figures/Figure5_CellChat_TME_Crosstalk.tiff", width = 16.5, height = 12.5, units = "in", res = 1000, compression = "lzw"); print(fig5); dev.off()
ggsave("results/figures/Figure5_CellChat_TME_Crosstalk_Preview.pdf", plot = fig5, width = 16.5, height = 12.5)
agg_png("results/figures/Figure5_Word.png", width = 16.5, height = 12.5, units = "in", res = 300); print(fig5); dev.off()

tab4 <- head(ribo_path_summary, 12)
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
