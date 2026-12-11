library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel); library(ragg)
res3 <- readRDS("results/rds/03_malignant_pathways_regulons.rds")
ribo_degs <- read.csv("results/tables/TableS5_RiboHigh_vs_RiboLow_DEGs.csv")
th <- theme_classic(base_size = 14) + theme(plot.title = element_text(face = "bold", size = 14), axis.title = element_text(face = "bold", size = 12.5), legend.position = "top")

vol <- ribo_degs |> mutate(P = -log10(pmax(p_val_adj, 1e-300)), St = ifelse(p_val_adj < 0.05 & avg_log2FC > 0.25, "Up in Ribo-High", ifelse(p_val_adj < 0.05 & avg_log2FC < -0.25, "Up in Ribo-Low", "NS")))
lbls <- unique(c(head(vol$Gene[vol$St == "Up in Ribo-High" & !grepl("^RP[SL]", vol$Gene)], 8), head(vol$Gene[vol$St == "Up in Ribo-Low"], 8), "MYC", "ESR1", "ERBB2"))
p4A <- ggplot(vol, aes(avg_log2FC, P, color = St)) + geom_point(size = 1.5, alpha = 0.7) + geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed") + geom_text_repel(data = subset(vol, Gene %in% lbls), aes(label = Gene), size = 3.5, fontface = "italic", color = "black", max.overlaps = 25) + scale_color_manual(values = c("Up in Ribo-High" = "#D62728", "Up in Ribo-Low" = "#1F77B4", "NS" = "grey75"), name = NULL) + labs(title = "A. Transcriptional Reprogramming (Ribo-High vs. Ribo-Low)", x = "Average Log2 Fold Change", y = "-Log10 Adjusted P-value") + th

tg <- bind_rows(head(filter(res3$gsea_df, NES > 0) |> arrange(desc(NES)), 6), head(filter(res3$gsea_df, NES < 0) |> arrange(NES), 6)) |> mutate(Dir = ifelse(NES > 0, "Enriched in Ribo-High", "Enriched in Ribo-Low"), hj = ifelse(NES > 0, -0.15, 1.15))
p4B <- ggplot(tg, aes(reorder(Pathway, NES), NES, fill = Dir)) + geom_col(width = 0.65, color = "black") + geom_text(aes(label = sprintf("%+.2f", NES), hjust = hj), size = 3.8) + coord_flip() + scale_y_continuous(limits = c(-2.8, 3.0)) + scale_fill_manual(values = c("Enriched in Ribo-High" = "#D62728", "Enriched in Ribo-Low" = "#1F77B4"), name = NULL) + labs(title = "B. MSigDB Hallmark Pathway Enrichment (GSEA)", x = NULL, y = "Normalized Enrichment Score (NES)") + th + theme(axis.text.y = element_text(size = 10))

tt <- filter(res3$tf_stats, P_adj < 0.05) |> head(12) |> mutate(Dir = ifelse(Diff > 0, "Ribo-High Active", "Ribo-Low Active"), hj = ifelse(Diff > 0, -0.15, 1.15))
p4C <- ggplot(tt, aes(reorder(TF, Diff), Diff, fill = Dir)) + geom_col(width = 0.65, color = "black") + geom_text(aes(label = sprintf("%+.3f", Diff), hjust = hj), size = 3.8) + coord_flip() + scale_y_continuous(limits = c(-0.034, 0.047)) + scale_fill_manual(values = c("Ribo-High Active" = "#D62728", "Ribo-Low Active" = "#1F77B4"), name = NULL) + labs(title = "C. Differential TF Regulon Activity (DoRothEA-AUCell)", x = "Transcription Factor Regulon", y = "Mean AUCell Activity Shift") + th + theme(axis.text.y = element_text(face = "italic", size = 11))

rt <- head(tt$TF, 4); tv <- as.data.frame(t(res3$auc_mat[rt, ])); tv$Sub <- res3$malig_obj$Ribo_Subtype
tvl <- pivot_longer(tv, all_of(rt), names_to = "Reg", values_to = "Act") |> mutate(Reg = factor(Reg, levels = rt))
p4D <- ggplot(tvl, aes(Sub, Act, fill = Sub)) + geom_violin(scale = "width", alpha = 0.85) + geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA) + facet_wrap(~Reg, scales = "free_y", nrow = 1) + scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4")) + scale_x_discrete(labels = c("Ribo-High", "Ribo-Low")) + labs(title = "D. Key Regulon Activity Distributions", x = "Malignant Subpopulation", y = "Regulon AUCell Score") + th + theme(legend.position = "none", strip.text = element_text(face = "italic", size = 12))

fig4 <- (p4A | p4B) / (p4C | p4D)
agg_tiff("results/figures/Figure4_Pathways_Regulons.tiff", width = 16, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig4); dev.off()
ggsave("results/figures/Figure4_Pathways_Regulons_Preview.pdf", plot = fig4, width = 16, height = 12)
agg_png("results/figures/Figure4_Word.png", width = 16, height = 12, units = "in", res = 300); print(fig4); dev.off()
message("=== DONE! FIGURE 4 UPDATED ===")
