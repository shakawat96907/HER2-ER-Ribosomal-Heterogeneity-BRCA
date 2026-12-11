suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel); library(ragg); library(officer); library(flextable)
})

res3 <- readRDS("results/rds/03_malignant_pathways_regulons.rds")
malig_obj <- res3$malig_obj; auc_mat <- res3$auc_mat; tf_stats <- res3$tf_stats; gsea_df <- res3$gsea_df
ribo_degs <- read.csv("results/tables/TableS5_RiboHigh_vs_RiboLow_DEGs.csv")

pub_theme <- theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 14.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13, color = "black"),
        axis.text = element_text(face = "plain", size = 12, color = "black"),
        legend.title = element_text(face = "bold", size = 12),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.8, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

vol_df <- ribo_degs |>
  mutate(NegLogP = -log10(pmax(p_val_adj, 1e-300)),
         State = case_when(p_val_adj < 0.05 & avg_log2FC > 0.25 ~ "Up in Ribo-High",
                           p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Up in Ribo-Low",
                           TRUE ~ "Not Significant"))
top_labels <- c(head(vol_df |> filter(State == "Up in Ribo-High" & !grepl("^RP[SL]", Gene)) |> arrange(p_val_adj) |> pull(Gene), 8),
                head(vol_df |> filter(State == "Up in Ribo-Low") |> arrange(p_val_adj) |> pull(Gene), 8),
                intersect(c("MYC", "ESR1", "ERBB2", "RPS6", "RPL19"), vol_df$Gene)) |> unique()

p4A <- ggplot(vol_df, aes(x = avg_log2FC, y = NegLogP, color = State)) +
  geom_point(alpha = 0.7, size = 1.6) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
  geom_text_repel(data = subset(vol_df, Gene %in% top_labels), aes(label = Gene), size = 3.5, fontface = "italic", color = "black", max.overlaps = 25) +
  scale_color_manual(values = c("Up in Ribo-High" = "#D62728", "Up in Ribo-Low" = "#1F77B4", "Not Significant" = "grey75"), name = NULL) +
  labs(title = "A. Transcriptional Reprogramming (Ribo-High vs. Ribo-Low)", x = "Average Log2 Fold Change", y = "-Log10 Adjusted P-value") +
  pub_theme + theme(legend.position = "top")

top_gsea <- bind_rows(gsea_df |> filter(NES > 0) |> arrange(desc(NES)) |> head(6),
                      gsea_df |> filter(NES < 0) |> arrange(NES) |> head(6)) |>
  mutate(Direction = ifelse(NES > 0, "Enriched in Ribo-High", "Enriched in Ribo-Low"),
         nes_lbl = sprintf("%+.2f", NES), hjust_val = ifelse(NES > 0, -0.15, 1.15))

p4B <- ggplot(top_gsea, aes(x = reorder(Pathway, NES), y = NES, fill = Direction)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_text(aes(label = nes_lbl, hjust = hjust_val), size = 3.6, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(-2.7, 2.9)) +
  scale_fill_manual(values = c("Enriched in Ribo-High" = "#D62728", "Enriched in Ribo-Low" = "#1F77B4"), name = NULL) +
  labs(title = "B. MSigDB Hallmark Pathway Enrichment (GSEA)", x = NULL, y = "Normalized Enrichment Score (NES)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(size = 10.5))

top_tfs <- tf_stats |> filter(P_adj < 0.05) |> head(12) |>
  mutate(Enriched = ifelse(Diff > 0, "Ribo-High Active", "Ribo-Low Active"),
         diff_lbl = sprintf("%+.3f", Diff), hjust_val = ifelse(Diff > 0, -0.15, 1.15))

p4C <- ggplot(top_tfs, aes(x = reorder(TF, Diff), y = Diff, fill = Enriched)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_text(aes(label = diff_lbl, hjust = hjust_val), size = 3.6, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(-0.033, 0.046)) +
  scale_fill_manual(values = c("Ribo-High Active" = "#D62728", "Ribo-Low Active" = "#1F77B4"), name = NULL) +
  labs(title = "C. Differential TF Regulon Activity (DoRothEA-AUCell)", x = "Transcription Factor Regulon", y = "Mean AUCell Activity Shift (Ribo-High - Ribo-Low)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 11.5))

rep_tfs <- head(top_tfs$TF, 4)
tf_vln <- as.data.frame(t(auc_mat[rep_tfs, , drop = FALSE]))
tf_vln$Subtype <- malig_obj$Ribo_Subtype
tf_vln_long <- tf_vln |> pivot_longer(cols = all_of(rep_tfs), names_to = "Regulon", values_to = "Activity")
tf_vln_long$Regulon <- factor(tf_vln_long$Regulon, levels = rep_tfs)

p4D <- ggplot(tf_vln_long, aes(x = Subtype, y = Activity, fill = Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.5) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  facet_wrap(~Regulon, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4")) +
  scale_x_discrete(labels = c("Ribo-High", "Ribo-Low")) +
  labs(title = "D. Key Regulon Activity Distributions", x = "Malignant Subpopulation", y = "Regulon AUCell Score") +
  pub_theme + theme(strip.text = element_text(face = "italic", size = 12.5), axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")

fig4 <- (p4A | p4B) / (p4C | pD) + plot_layout(heights = c(1.08, 1.05), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure4_Pathways_Regulons.tiff", width = 16, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig4); dev.off()
ggsave("results/figures/Figure4_Pathways_Regulons_Preview.pdf", plot = fig4, width = 16, height = 12)
agg_png("results/figures/Figure4_Word.png", width = 16, height = 12, units = "in", res = 300); print(fig4); dev.off()
message("=== FIGURE 4 VALUES UPDATED! ===")