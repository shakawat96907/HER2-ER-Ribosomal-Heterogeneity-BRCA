suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggpubr); library(ragg)
})

ext_epi <- readRDS("results/rds/06_external_GSE180286_epi.rds")
ext_gsea <- read.csv("results/tables/TableS10_External_Hallmark_GSEA.csv")
rep_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2"), rownames(ext_epi))

pub_theme <- theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 15.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 14, color = "black"),
        axis.text = element_text(face = "plain", size = 13, color = "black"),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(face = "plain", size = 12.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

p7A <- DimPlot(ext_epi, reduction = "umap", group.by = "Ribo_Subtype", cols = c("Ribo-High" = "#D62728", "Ribo-Low" = "#1F77B4"), pt.size = 0.5) +
  labs(title = "A. External GSE180286 Cohort (n = 4,361)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.title = element_blank(), legend.position = "top") +
  guides(color = guide_legend(override.aes = list(size = 4.5)))

p7B <- FeaturePlot(ext_epi, features = "Ribo_AUCell", pt.size = 0.5) +
  scale_color_viridis_c(option = "magma", name = "AUCell\nScore") +
  labs(title = "B. External Ribosomal Biogenesis Score", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme

vdf <- FetchData(ext_epi, vars = c("Ribo_Subtype", rep_genes)) |> pivot_longer(cols = all_of(rep_genes), names_to = "Gene", values_to = "Expression")
vdf$Gene <- factor(vdf$Gene, levels = rep_genes)
p7C <- ggplot(vdf, aes(x = Ribo_Subtype, y = Expression, fill = Ribo_Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.5) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) +
  stat_compare_means(method = "wilcox.test", label = "p.signif", label.x = 1.45, size = 4.8) +
  scale_fill_manual(values = c("Ribo-High" = "#D62728", "Ribo-Low" = "#1F77B4")) +
  labs(title = "C. External Replication of Key Drivers", x = "External Subpopulation", y = "Log-Normalized Expression") +
  pub_theme + theme(strip.text = element_text(face = "italic", size = 13), axis.text.x = element_text(angle = 30, hjust = 1, size = 11.5), legend.position = "none")

top_eg <- ext_gsea |> arrange(desc(NES)) |> head(6) |> mutate(Dir = "Enriched in Ribo-High")
p7D <- ggplot(top_eg, aes(x = reorder(Pathway, NES), y = NES, fill = Dir)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", NES)), hjust = -0.15, size = 4.0, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(0, 4.3), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = c("Enriched in Ribo-High" = "#D62728"), name = NULL) +
  labs(title = "D. External Hallmark Pathway Enrichment (GSEA)", x = NULL, y = "Normalized Enrichment Score (NES)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(size = 11.5))

fig7 <- (p7A | p7B) / (p7C | p7D) + plot_layout(heights = c(1.05, 1.08), widths = c(1.05, 1.18))
agg_tiff("results/figures/Figure7_External_scRNA_Validation.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig7); dev.off()
ggsave("results/figures/Figure7_External_scRNA_Validation_Preview.pdf", plot = fig7, width = 16.5, height = 12)
agg_png("results/figures/Figure7_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig7); dev.off()
message("=== FIGURE 7C & 7D FIXED! ===")
