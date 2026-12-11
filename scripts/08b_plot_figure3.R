suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggpubr); library(ragg)
})

epi_obj <- readRDS("results/rds/02_epithelial_copykat_ribo.rds")
ego_df  <- read.csv("results/tables/TableS3_Malignant_Top20_GO_BP.csv")
print(head(ego_df[, c("ID", "Description", "Count", "p.adjust")], 10))

malig_obj <- subset(epi_obj, subset = Malignant_State == "Malignant")
comp_genes <- intersect(c("ERBB2", "ESR1", "MKI67", "MYC"), rownames(malig_obj))

pub_theme <- theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 14.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13, color = "black"),
        axis.text = element_text(face = "plain", size = 12, color = "black"),
        legend.title = element_text(face = "bold", size = 12),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.8, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

pal_ribo <- c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4", "Normal Epithelial" = "#8C8C8C")

p3A <- DimPlot(epi_obj, reduction = "umap", group.by = "Ribo_Subtype", cols = pal_ribo, pt.size = 0.4) +
  labs(title = "A. CopyKAT & Ribosomal States (n = 13,282)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.title = element_blank(), legend.position = "right") +
  guides(color = guide_legend(override.aes = list(size = 4.5)))

df_p3b <- epi_obj@meta.data |> count(sample_id, Ribo_Subtype) |> group_by(sample_id) |> mutate(Pct = n / sum(n) * 100)
p3B <- ggplot(df_p3b, aes(x = sample_id, y = Pct, fill = Ribo_Subtype)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.55) +
  geom_text(aes(label = ifelse(Pct >= 5.0, sprintf("%.1f%%", Pct), "")), position = position_stack(vjust = 0.5), size = 3.8, fontface = "plain", color = "black") +
  scale_fill_manual(values = pal_ribo, name = "Epithelial State") + scale_y_continuous(expand = c(0, 0), limits = c(0, 100.5)) +
  labs(title = "B. Intratumoral Ribosomal Subtype Proportions", x = "Patient Sample ID", y = "Relative Proportion (%)") +
  pub_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")

p3C <- FeaturePlot(epi_obj, features = "Ribo_AUCell", pt.size = 0.4) +
  scale_color_viridis_c(option = "magma", name = "AUCell\nScore") +
  labs(title = "C. Data-Driven Ribosomal Biogenesis Score", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme

vln_df <- FetchData(malig_obj, vars = c("Ribo_Subtype", comp_genes)) |> pivot_longer(cols = all_of(comp_genes), names_to = "Gene", values_to = "Expression")
vln_df$Gene <- factor(vln_df$Gene, levels = comp_genes)
p3D <- ggplot(vln_df, aes(x = Ribo_Subtype, y = Expression, fill = Ribo_Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.5) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) +
  stat_compare_means(method = "wilcox.test", label = "p.signif", label.x = 1.45, size = 4.5) +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4")) +
  scale_x_discrete(labels = c("Ribo-High", "Ribo-Low")) +
  labs(title = "D. Oncogenic & Receptor Expression by Ribosomal State", x = "Malignant Subpopulation", y = "Log-Normalized Expression") +
  pub_theme + theme(strip.text = element_text(face = "italic", size = 12.5), axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")

fig3 <- (p3A | p3B) / (p3C | p3D) + plot_layout(heights = c(1.05, 1.1), widths = c(1.1, 1.15))
agg_tiff("results/figures/Figure3_Malignant_Ribosomal_Subtypes.tiff", width = 15, height = 11.8, units = "in", res = 1000, compression = "lzw"); print(fig3); dev.off()
ggsave("results/figures/Figure3_Malignant_Ribosomal_Subtypes_Preview.pdf", plot = fig3, width = 15, height = 11.8)
agg_png("results/figures/Figure3_Word.png", width = 15, height = 11.8, units = "in", res = 300); print(fig3); dev.off()
message("=== FIGURE 3 SAVED AT 1000 DPI! ===")