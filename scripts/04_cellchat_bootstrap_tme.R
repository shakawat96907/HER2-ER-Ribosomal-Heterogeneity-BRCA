# ==============================================================================
# Module 04: Multi-Seed Bootstrap CellChat v2 Intercellular TME Communication
#            Stability Analysis (Resolving Comments 3.8.1 & 3.8.2)
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

set.seed(42)
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/main_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 04: 10-SEED BOOTSTRAP CELLCHAT V2 TME COMMUNICATION ===")

# 1. Combine Within-Tumour RP-Stratified Malignant Substates with 7 Non-Epithelial TME Lineages
merged <- readRDS("data/processed/01_verified_HER2_ER_integrated.rds")
mal    <- readRDS("data/processed/02_malignant_within_tumour_rp.rds")

tme <- subset(merged, subset = cell_type != "Epithelial")
tme$cc_group <- as.character(tme$cell_type)
mal$cc_group <- as.character(mal$RP_State)

comb <- merge(mal, y = tme)
comb <- JoinLayers(comb)
comb <- NormalizeData(comb, verbose = FALSE)

groups <- c("RP-Low Malignant", "RP-High Malignant", "T cells", "NK cells",
            "Myeloid", "B cells", "Plasma", "Fibroblasts", "Endothelial")
comb$cc_group <- factor(comb$cc_group, levels = groups)

# 2. Multi-Seed Bootstrap Subsampling (10 seeds x max 1,800 cells per group)
n_boot <- 10
boot_lr_list <- list()
boot_net_counts <- list()
boot_net_weight <- list()

CellChatDB.use <- subsetDB(CellChatDB.human, search = c("Secreted Signaling", "Cell-Cell Contact"))

for (b in 1:n_boot) {
  set.seed(100 + b)
  sub_cells <- unlist(lapply(groups, function(g) {
    g_cells <- colnames(comb)[comb$cc_group == g]
    sample(g_cells, min(1800, length(g_cells)))
  }))
  sub_obj <- subset(comb, cells = sub_cells)
  data_in <- GetAssayData(sub_obj, layer = "data")
  meta_in <- data.frame(labels = sub_obj$cc_group, samples = as.factor(sub_obj$sample_id), row.names = colnames(sub_obj))

  cc <- createCellChat(object = data_in, meta = meta_in, group.by = "labels")
  cc@DB <- CellChatDB.use
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, do.fast = FALSE)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", population.size = FALSE, nboot = 25)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)

  boot_net_counts[[b]] <- cc@net$count
  boot_net_weight[[b]] <- cc@net$weight

  df_comm <- subsetCommunication(cc)
  if (nrow(df_comm) > 0) {
    df_comm$boot_iter <- b
    boot_lr_list[[b]] <- df_comm
  }
  message(sprintf("Completed bootstrap CellChat iteration %d/%d", b, n_boot))
}

mean_count_mat  <- Reduce("+", boot_net_counts) / n_boot
mean_weight_mat <- Reduce("+", boot_net_weight) / n_boot

all_lr <- bind_rows(boot_lr_list)
lr_summary <- all_lr |>
  group_by(source, target, pathway_name, interaction_name_2) |>
  summarise(
    Detected_Boots = n(),
    Mean_Prob = mean(prob),
    SD_Prob   = ifelse(n() > 1, sd(prob), 0),
    Mean_Pval = mean(pval),
    .groups = "drop"
  ) |>
  filter(Detected_Boots >= 5) |>
  arrange(desc(Mean_Prob))

write.csv(lr_summary, "results/tables/supplementary_tables/TableS06_Bootstrap_CellChat_LR_Interactions.csv", row.names = FALSE)

# Paired bootstrap comparison across 10 seeds for malignant-to-immune signaling
mif_comp <- all_lr |>
  filter(source %in% c("RP-Low Malignant", "RP-High Malignant"),
         target %in% c("Myeloid", "T cells", "B cells", "NK cells", "Fibroblasts")) |>
  group_by(pathway_name, interaction_name_2, target, boot_iter, source) |>
  summarise(prob = mean(prob), .groups = "drop") |>
  pivot_wider(names_from = source, values_from = prob, values_fill = 0) |>
  group_by(pathway_name, interaction_name_2, target) |>
  summarise(
    Detected_Seeds = n(),
    Mean_RPLow  = round(mean(`RP-Low Malignant`), 5),
    Mean_RPHigh = round(mean(`RP-High Malignant`), 5),
    Boot_Paired_P = signif(tryCatch(t.test(`RP-Low Malignant`, `RP-High Malignant`, paired = TRUE)$p.value, error = function(e) 1), 3),
    .groups = "drop"
  ) |>
  filter(Detected_Seeds >= 5) |>
  arrange(desc(pmax(Mean_RPLow, Mean_RPHigh)))

write.csv(head(mif_comp, 15), "results/tables/main_tables/Table4_Bootstrap_CellChat_Substate_Comparison.csv", row.names = FALSE)
saveRDS(list(mean_count=mean_count_mat, mean_weight=mean_weight_mat, lr_summary=lr_summary, mif_comp=mif_comp), "data/processed/04_bootstrap_cellchat.rds")
suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(dplyr); library(tidyr)
  library(patchwork); library(officer); library(flextable)
})

res4 <- readRDS("data/processed/04_bootstrap_cellchat.rds")
t4   <- read.csv("results/tables/main_tables/Table4_Bootstrap_CellChat_Substate_Comparison.csv")
mean_weight_mat <- res4$mean_weight; lr_summary <- res4$lr_summary; mif_comp <- res4$mif_comp

w_df <- as.data.frame(as.table(mean_weight_mat)); colnames(w_df) <- c("Source", "Target", "Mean_Weight")
p5A <- ggplot(w_df, aes(x = Target, y = Source, fill = Mean_Weight)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.2f", Mean_Weight), color = Mean_Weight > max(Mean_Weight) * 0.55), size = 4.0, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE"="#0F172A", "TRUE"="white")) +
  scale_fill_gradientn(colors = c("#F8FAFC", "#BAE6FD", "#0284C7", "#1E3A8A"), name = "Mean Weight") +
  labs(title = "A. Bootstrap Mean Interaction Strength (10 Seeds)", x = "Receiver Compartment", y = "Sender Compartment") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 17.5, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text.x = element_text(angle = 35, hjust = 1, size = 13, color = "black"),
        axis.text.y = element_text(size = 13, color = "black"),
        legend.title = element_text(face = "bold", size = 12.5), legend.text = element_text(size = 11.5))

out_df <- data.frame(Lineage = rownames(mean_weight_mat), Outgoing = rowSums(mean_weight_mat), Incoming = colSums(mean_weight_mat))
p5B <- ggplot(out_df, aes(x = Outgoing, y = Incoming, color = grepl("Malignant", Lineage))) +
  geom_point(size = 5.0, alpha = 0.9) +
  geom_label_repel(aes(label = Lineage), fill = alpha("white", 0.94), label.size = 0.25, size = 4.5, color = "#0F172A", box.padding = 0.45, show.legend = FALSE) +
  scale_color_manual(values = c("TRUE"="#D62728", "FALSE"="#00A087"), labels = c("FALSE"="TME Stromal / Immune", "TRUE"="Malignant RP Substates"), name = "") +
  guides(color = guide_legend(override.aes = list(size = 5.5))) +
  labs(title = "B. Outgoing vs. Incoming Signaling Hub Topology", x = "Total Outgoing Interaction Weight", y = "Total Incoming Interaction Weight") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 17.5, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text = element_text(size = 13, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13))

top_lr_plot <- lr_summary |>
  filter(source %in% c("RP-Low Malignant", "RP-High Malignant"),
         target %in% c("Myeloid", "T cells", "NK cells", "B cells", "Fibroblasts")) |>
  group_by(interaction_name_2) |> filter(max(Mean_Prob) >= 0.008) |> ungroup() |> head(24)

p5C <- ggplot(top_lr_plot, aes(x = target, y = interaction_name_2, size = Mean_Prob, color = source)) +
  geom_point(position = position_dodge(width = 0.55), alpha = 0.88) +
  scale_color_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "Sender:") +
  scale_size_continuous(range = c(3.2, 8.8), name = "Mean Prob") +
  guides(color = guide_legend(override.aes = list(size = 5.5))) +
  labs(title = "C. Malignant-to-TME Ligand-Receptor Axes (>=5/10 Seeds)", x = "Target TME Compartment", y = "Ligand-Receptor Pair") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 17.5, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 13, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        legend.title = element_text(face = "bold", size = 12), legend.text = element_text(size = 11.5))

mif_bar <- head(mif_comp |> filter(pathway_name == "MIF"), 6) |>
  pivot_longer(cols = c(Mean_RPLow, Mean_RPHigh), names_to = "Substate", values_to = "Prob") |>
  mutate(Substate = ifelse(Substate == "Mean_RPLow", "RP-Low Malignant", "RP-High Malignant"),
         Axis_Target = paste0(interaction_name_2, " -> ", target))

p5D <- ggplot(mif_bar, aes(x = Prob, y = reorder(Axis_Target, Prob), fill = Substate)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.62, color = "black", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.4f", Prob)), position = position_dodge(width = 0.68), hjust = -0.12, size = 4.0, color = "#0F172A") +
  scale_fill_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.24))) +
  labs(title = "D. Bootstrap MIF Signaling Probability Comparison", x = "Mean Communication Probability (10 Seeds)", y = "") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 17.5, margin = margin(b = 8)),
        axis.title.x = element_text(face = "bold", size = 15, color = "black", margin = margin(t = 8)),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 12.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13))

fig5 <- (free(p5A) | p5B) / (free(p5C) | p5D) + plot_layout(heights = c(1.06, 1.06)) & theme(plot.margin = margin(14, 18, 18, 18))
ggsave("results/figures/main_figures/Figure05_Bootstrap_CellChat_TME.pdf", fig5, width = 19.5, height = 15)
ggsave("results/figures/main_figures/Figure05_Bootstrap_CellChat_TME.tiff", fig5, width = 19.5, height = 15, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure05_Bootstrap_CellChat_TME.png", fig5, width = 19.5, height = 15, dpi = 300)






# 3. Q1-Ready Publication Figure 5 (1000 DPI TIFF + Vector PDF)
# Panel 5A: Enlarged, crisp Interaction Strength Heatmap
w_df <- as.data.frame(as.table(mean_weight_mat))
colnames(w_df) <- c("Source", "Target", "Mean_Weight")

p5A <- ggplot(w_df, aes(x = Target, y = Source, fill = Mean_Weight)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", Mean_Weight),
                color = Mean_Weight > max(Mean_Weight) * 0.52),
            size = 4.3, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE"="#0F172A", "TRUE"="white")) +
  scale_fill_gradientn(colors = c("#F8FAFC", "#BAE6FD", "#0284C7", "#1E3A8A"), name = "Mean Weight") +
  labs(title = "A. Bootstrap Mean Interaction Strength (10 Seeds)",
       x = "Receiver Compartment", y = "Sender Compartment") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15.5, color = "black"),
        axis.text.x = element_text(angle = 35, hjust = 1, size = 13.5, color = "black"),
        axis.text.y = element_text(size = 13.5, color = "black"),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(size = 12))

# Panel 5B: Non-overlapping Hub Topology with generous spacing & leader lines
out_df <- data.frame(
  Lineage = rownames(mean_weight_mat),
  Outgoing = rowSums(mean_weight_mat),
  Incoming = colSums(mean_weight_mat)
)

p5B <- ggplot(out_df, aes(x = Outgoing, y = Incoming, color = grepl("Malignant", Lineage))) +
  geom_point(size = 5.5, alpha = 0.92) +
  geom_label_repel(aes(label = Lineage), fill = alpha("white", 0.95), label.size = 0.3,
                   size = 4.6, color = "#0F172A", box.padding = 0.75, point.padding = 0.45,
                   force = 5, max.overlaps = 20, min.segment.length = 0,
                   segment.color = "#475569", segment.size = 0.6, show.legend = FALSE) +
  scale_color_manual(values = c("TRUE"="#D62728", "FALSE"="#00A087"),
                     labels = c("FALSE"="TME Stromal / Immune", "TRUE"="Malignant RP Substates"), name = "") +
  scale_x_continuous(expand = expansion(mult = c(0.12, 0.18))) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.16))) +
  guides(color = guide_legend(override.aes = list(size = 5.5))) +
  labs(title = "B. Outgoing vs. Incoming Signaling Hub Topology",
       x = "Total Outgoing Interaction Weight", y = "Total Incoming Interaction Weight") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15.5, color = "black"),
        axis.text = element_text(size = 13.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13.5))

# Panel 5C: Side-by-side separated Dot Plot with target compartment dividers
top_lr_plot <- lr_summary |>
  filter(source %in% c("RP-Low Malignant", "RP-High Malignant"),
         target %in% c("Myeloid", "T cells", "NK cells", "B cells", "Fibroblasts")) |>
  group_by(interaction_name_2) |> filter(max(Mean_Prob) >= 0.008) |> ungroup() |>
  head(24)

p5C <- ggplot(top_lr_plot, aes(x = target, y = interaction_name_2, size = Mean_Prob, color = source)) +
  geom_vline(xintercept = seq(1.5, 4.5, by = 1), linetype = "dotted", color = "#CBD5E1", linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.68), alpha = 0.9) +
  scale_color_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "Sender:") +
  scale_size_continuous(range = c(3.5, 9.2), name = "Mean Prob") +
  guides(color = guide_legend(override.aes = list(size = 5.5))) +
  labs(title = "C. Malignant-to-TME Ligand-Receptor Axes (>=5/10 Seeds)",
       x = "Target TME Compartment", y = "Ligand-Receptor Pair") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15.5, color = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 13.5, color = "black"),
        axis.text.y = element_text(size = 12.5, color = "black"),
        legend.title = element_text(face = "bold", size = 12.5),
        legend.text = element_text(size = 12))

# Panel 5D: Conserved MIF vs Significantly Remodeled Axes with P-value / NS badges!
sel_axes <- bind_rows(
  mif_comp |> filter(pathway_name == "MIF") |> head(3),
  mif_comp |> filter(Boot_Paired_P < 0.001) |> head(4)
) |>
  distinct(interaction_name_2, target, .keep_all = TRUE) |>
  mutate(
    Axis_Target = paste0(interaction_name_2, " -> ", target),
    p_badge = ifelse(Boot_Paired_P < 0.001, sprintf("p = %.1e", Boot_Paired_P), sprintf("p = %.2f (NS)", Boot_Paired_P)),
    max_p = pmax(Mean_RPLow, Mean_RPHigh)
  )

bar_5d <- sel_axes |>
  pivot_longer(cols = c(Mean_RPLow, Mean_RPHigh), names_to = "Substate", values_to = "Prob") |>
  mutate(Substate = ifelse(Substate == "Mean_RPLow", "RP-Low Malignant", "RP-High Malignant"))

p5D <- ggplot(bar_5d, aes(x = Prob, y = reorder(Axis_Target, max_p), fill = Substate)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "black", linewidth = 0.45) +
  geom_text(data = sel_axes, aes(x = max_p + 0.004, y = reorder(Axis_Target, max_p), label = p_badge),
            inherit.aes = FALSE, hjust = 0, size = 4.1, color = "#0F172A") +
  scale_fill_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(title = "D. Shared MIF vs. Differential TME Axes (With Paired P)",
       x = "Mean Communication Probability (10 Seeds)", y = "") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title.x = element_text(face = "bold", size = 15.5, color = "black", margin = margin(t = 8)),
        axis.text.y = element_text(size = 12.5, color = "black"),
        axis.text.x = element_text(size = 13, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13.5))

fig5 <- (free(p5A) | p5B) / (free(p5C) | p5D) + plot_layout(heights = c(1.06, 1.08)) &
  theme(plot.margin = margin(14, 18, 18, 18))

ggsave("results/figures/main_figures/Figure05_Bootstrap_CellChat_TME.pdf", fig5, width = 20, height = 15.5)
ggsave("results/figures/main_figures/Figure05_Bootstrap_CellChat_TME.tiff", fig5, width = 20, height = 15.5, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure05_Bootstrap_CellChat_TME.png", fig5, width = 20, height = 15.5, dpi = 300)


message("=== MODULE 04 COMPLETED SUCCESSFULLY! ===")

