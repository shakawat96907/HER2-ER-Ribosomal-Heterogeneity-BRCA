suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(CellChat); library(ragg)
})
set.seed(42)
options(future.globals.maxSize = 3500 * 1024^2)

message("=== 1. Merging Malignant Subtypes with TME Immune & Stromal Lineages ===")
merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")
epi_obj <- readRDS("results/rds/02_epithelial_copykat_ribo.rds")

# Keep only Malignant cells (exclude Normal Epithelial) + all 7 TME lineages
merged$TME_Group <- as.character(merged$CellType_Clean)
malig_map <- as.character(epi_obj$Ribo_Subtype)
names(malig_map) <- colnames(epi_obj)

epi_idx <- which(merged$TME_Group == "Epithelial")
merged$TME_Group[epi_idx] <- malig_map[colnames(merged)[epi_idx]]

tme_levels <- c("Ribo-High Malignant", "Ribo-Low Malignant", "T Cells", "NK Cells",
                "B Cells", "Plasma Cells", "Myeloid", "Fibroblasts", "Endothelial")
tme_obj <- subset(merged, subset = TME_Group %in% tme_levels)
tme_obj$TME_Group <- factor(tme_obj$TME_Group, levels = tme_levels)
rm(merged, epi_obj); gc()

message("Total verified TME cells (Malignant + Immune/Stromal): ", ncol(tme_obj))
print(table(tme_obj$TME_Group))

# Balanced cap at max 1,800 cells per group for fast, memory-safe 8GB RAM CellChat execution
keep_cells <- unlist(lapply(tme_levels, function(grp) {
  cls <- colnames(tme_obj)[tme_obj$TME_Group == grp]
  if (length(cls) > 1800) sample(cls, 1800) else cls
}))
cc_sub <- subset(tme_obj, cells = keep_cells)
rm(tme_obj); gc()

message("=== 2. Running CellChat Intercellular Communication Inference ===")
data_input <- GetAssayData(cc_sub, assay = "RNA", layer = "data")
meta_df <- data.frame(labels = cc_sub$TME_Group, samples = cc_sub$sample_id, row.names = colnames(cc_sub))

cellchat <- createCellChat(object = data_input, meta = meta_df, group.by = "labels")
CellChatDB <- CellChatDB.human
CellChatDB.use <- subsetDB(CellChatDB, search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"))
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean", population.size = TRUE)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

saveRDS(cellchat, "results/rds/04_cellchat_HER2_ER_TME.rds")
message("CellChat object saved successfully!")
# 3. Extract Quantitative Interaction Tables
df_net <- subsetCommunication(cellchat)
write.csv(df_net, "results/tables/TableS7_CellChat_All_LR_Interactions.csv", row.names = FALSE)

# Pathway-level summary comparing Ribo-High vs Ribo-Low Malignant signaling
df_path <- subsetCommunication(cellchat, slot.name = "netP")
ribo_path_summary <- df_path |>
  filter(source %in% c("Ribo-High Malignant", "Ribo-Low Malignant") | target %in% c("Ribo-High Malignant", "Ribo-Low Malignant")) |>
  group_by(pathway_name) |>
  summarise(
    Interactions = n(),
    RiboHigh_Out = round(sum(prob[source == "Ribo-High Malignant"]), 4),
    RiboLow_Out  = round(sum(prob[source == "Ribo-Low Malignant"]), 4),
    RiboHigh_In  = round(sum(prob[target == "Ribo-High Malignant"]), 4),
    RiboLow_In   = round(sum(prob[target == "Ribo-Low Malignant"]), 4),
    Total_Prob   = round(sum(prob), 4),
    .groups = "drop"
  ) |> arrange(desc(Total_Prob))

write.csv(head(ribo_path_summary, 25), "results/tables/Table4_CellChat_Top_Signaling_Pathways.csv", row.names = FALSE)
print(head(ribo_path_summary, 12))

# Group-level outgoing & incoming interaction summary
count_mat <- cellchat@net$count
weight_mat <- cellchat@net$weight
grp_summary <- data.frame(
  Cell_Group = rownames(count_mat),
  Outgoing_Count = rowSums(count_mat),
  Incoming_Count = colSums(count_mat),
  Outgoing_Strength = round(rowSums(weight_mat), 3),
  Incoming_Strength = round(colSums(weight_mat), 3)
)
print(grp_summary)

# 4. Compile Publication-Grade Figure 5 (1000 DPI LZW TIFF)
pub_theme <- theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 14.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13, color = "black"),
        axis.text = element_text(face = "plain", size = 11.5, color = "black"),
        legend.title = element_text(face = "bold", size = 12),
        legend.text = element_text(face = "plain", size = 11, color = "black"),
        axis.line = element_line(linewidth = 0.8, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

# Panel A: Outgoing vs Incoming Interaction Strength across all 9 TME compartments
p5A <- ggplot(grp_summary, aes(x = Outgoing_Strength, y = Incoming_Strength, color = Cell_Group, size = Outgoing_Count + Incoming_Count)) +
  geom_point(alpha = 0.88) +
  ggrepel::geom_text_repel(aes(label = Cell_Group), size = 4, color = "black", max.overlaps = 20) +
  scale_size_continuous(range = c(4, 11), name = "Total\nInteractions") +
  guides(color = "none") +
  labs(title = "A. TME Signaling Roles (Outgoing vs. Incoming Strength)",
       x = "Outgoing Interaction Strength", y = "Incoming Interaction Strength") +
  pub_theme

# Panel B: Heatmap of Interaction Strength between Sender and Receiver Compartments
hm_df <- as.data.frame(as.table(weight_mat))
colnames(hm_df) <- c("Sender", "Receiver", "Strength")
p5B <- ggplot(hm_df, aes(x = Receiver, y = factor(Sender, levels = rev(rownames(weight_mat))), fill = Strength)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", Strength)), size = 3.1, color = "black") +
  scale_fill_gradient(low = "#F7FBFF", high = "#B2182B", name = "Weight") +
  labs(title = "B. Intercellular Communication Weight Matrix", x = "Target (Receiver) Lineage", y = "Source (Sender) Lineage") +
  pub_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))

# Panel C: Top Signaling Pathways Comparing Ribo-High vs Ribo-Low Outgoing Strength
top_p <- head(ribo_path_summary, 10) |>
  dplyr::select(pathway_name, `Ribo-High Malignant` = RiboHigh_Out, `Ribo-Low Malignant` = RiboLow_Out) |>
  pivot_longer(cols = c("Ribo-High Malignant", "Ribo-Low Malignant"), names_to = "Subtype", values_to = "Strength")

p5C <- ggplot(top_p, aes(x = reorder(pathway_name, Strength), y = Strength, fill = Subtype)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "black", linewidth = 0.45) +
  coord_flip() +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4"), name = NULL) +
  labs(title = "C. Top Malignant Outgoing Signaling Pathways", x = "Signaling Pathway", y = "Cumulative Communication Probability") +
  pub_theme + theme(legend.position = "top")

# Panel D: Key Ligand-Receptor Pairs from Malignant Subtypes to TME Targets
top_lr <- df_net |>
  filter(source %in% c("Ribo-High Malignant", "Ribo-Low Malignant"),
         target %in% c("T Cells", "NK Cells", "Myeloid", "Fibroblasts", "Endothelial")) |>
  group_by(interaction_name_2) |>
  filter(max(prob) >= quantile(prob, 0.75)) |>
  ungroup()

top_lr_names <- df_net |>
  filter(source %in% c("Ribo-High Malignant", "Ribo-Low Malignant"),
         target %in% c("T Cells", "Myeloid", "Fibroblasts")) |>
  group_by(interaction_name_2) |>
  summarise(mp = max(prob), .groups = "drop") |>
  arrange(desc(mp)) |> head(10) |> pull(interaction_name_2)

lr_plot_df <- df_net |>
  filter(source %in% c("Ribo-High Malignant", "Ribo-Low Malignant"),
         target %in% c("T Cells", "NK Cells", "Myeloid", "Fibroblasts", "Endothelial"),
         interaction_name_2 %in% top_lr_names) |>
  mutate(Pair = paste0(gsub(" Malignant", "", source), " -> ", target))

p5D <- ggplot(lr_plot_df, aes(x = Pair, y = interaction_name_2, size = prob, color = prob)) +
  geom_point() +
  scale_color_viridis_c(option = "plasma", name = "Comm.\nProb.") +
  scale_size_continuous(range = c(2.5, 7), name = "Prob.") +
  labs(title = "D. Key Malignant-to-TME Ligand-Receptor Axes", x = "Sender -> Receiver Axis", y = "Ligand - Receptor Pair") +
  pub_theme + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 10),
                    axis.text.y = element_text(size = 10.5),
                    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8))

fig5 <- (p5A | p5B) / (p5C | p5D) + plot_layout(heights = c(1.05, 1.15), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure5_CellChat_TME_Crosstalk.tiff", width = 16.5, height = 12.5, units = "in", res = 1000, compression = "lzw"); print(fig5); dev.off()
ggsave("results/figures/Figure5_CellChat_TME_Crosstalk_Preview.pdf", plot = fig5, width = 16.5, height = 12.5)
agg_png("results/figures/Figure5_Word.png", width = 16.5, height = 12.5, units = "in", res = 300); print(fig5); dev.off()
message("=== STEP 4 COMPLETED SUCCESSFULLY! ===")
