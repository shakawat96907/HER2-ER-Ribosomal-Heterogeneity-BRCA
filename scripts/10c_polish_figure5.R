suppressPackageStartupMessages({
  library(CellChat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel); library(ragg)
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
message("=== FIGURE 5 ENLARGED FONTS UPDATED! ===")
