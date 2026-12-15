if (!requireNamespace("slingshot", quietly = TRUE)) {
  BiocManager::install("slingshot", update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(slingshot); library(SingleCellExperiment); library(ggpubr); library(ragg)
})
set.seed(42)

message("=== 1. Loading Step 3 Malignant Seurat Object ===")
res3 <- readRDS("results/rds/03_malignant_pathways_regulons.rds")
malig_obj <- res3$malig_obj
rm(res3); gc()

# Re-embed malignant cells cleanly for trajectory topology
malig_obj <- NormalizeData(malig_obj, verbose = FALSE) |>
  FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
  ScaleData(vars.to.regress = "percent.mt", verbose = FALSE) |>
  RunPCA(npcs = 20, verbose = FALSE) |>
  RunUMAP(dims = 1:15, verbose = FALSE)

# Convert to SingleCellExperiment and infer Slingshot trajectory rooted at Ribo-Low state
sce <- as.SingleCellExperiment(malig_obj)
sce <- slingshot(sce, clusterLabels = "Ribo_Subtype", reducedDim = "UMAP", start.clus = "Ribo-Low Malignant")

pt_mat <- slingPseudotime(sce)
malig_obj$Pseudotime <- as.numeric(rowMeans(pt_mat, na.rm = TRUE))
curves <- slingCurves(sce)
curve_df <- as.data.frame(curves[[1]]$s[curves[[1]]$ord, ])
colnames(curve_df) <- c("UMAP_1", "UMAP_2")

saveRDS(list(malig_obj = malig_obj, curve_df = curve_df), "results/rds/05_malignant_pseudotime.rds")
message("Trajectory inferred! Median Pseudotime (Ribo-Low vs Ribo-High):")
print(tapply(malig_obj$Pseudotime, malig_obj$Ribo_Subtype, summary))
# 2. Spearman Correlation of Key Ribosomal & Oncogenic Genes along Pseudotime
target_genes <- intersect(c("RPS6", "RPL19", "RPL36A", "RPS18", "RPL10", "RPL30", "EEF1A1", "MYC", "ESR1", "ERBB2", "MKI67"), rownames(malig_obj))
expr_df <- FetchData(malig_obj, vars = c("Pseudotime", "Ribo_Subtype", target_genes))

cor_res <- lapply(target_genes, function(g) {
  ct <- cor.test(expr_df$Pseudotime, expr_df[[g]], method = "spearman", exact = FALSE)
  data.frame(Gene = g, Spearman_rho = round(as.numeric(ct$estimate), 4), P_value = signif(ct$p.value, 3))
}) |> bind_rows() |> arrange(desc(abs(Spearman_rho)))

write.csv(cor_res, "results/tables/Table5_Pseudotime_Gene_Correlations.csv", row.names = FALSE)
print(cor_res)

# 3. Compile Publication-Grade Figure 6 (1000 DPI LZW TIFF)
pub_theme <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13.5, color = "black"),
        axis.text = element_text(face = "plain", size = 12.5, color = "black"),
        legend.title = element_text(face = "bold", size = 12.5),
        legend.text = element_text(face = "plain", size = 12, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

umap_df <- as.data.frame(Embeddings(malig_obj, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$Ribo_Subtype <- malig_obj$Ribo_Subtype
umap_df$Pseudotime <- malig_obj$Pseudotime

# Panel A: Malignant Subtypes with Principal Trajectory Curve
p6A <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = Ribo_Subtype)) +
  geom_point(size = 0.5, alpha = 0.75) +
  geom_path(data = curve_df, aes(x = UMAP_1, y = UMAP_2), color = "black", linewidth = 1.4, inherit.aes = FALSE,
            arrow = arrow(length = unit(0.35, "cm"), type = "closed")) +
  scale_color_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4"), name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 4.5))) +
  labs(title = "A. Malignant Evolutionary Trajectory (n = 7,372)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.position = "top")

# Panel B: Continuous Pseudotime Manifold
p6B <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 0.5, alpha = 0.85) +
  geom_path(data = curve_df, aes(x = UMAP_1, y = UMAP_2), color = "white", linewidth = 1.3, inherit.aes = FALSE) +
  scale_color_viridis_c(option = "inferno", name = "Pseudotime") +
  labs(title = "B. Single-Cell Pseudotime Progression", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme

# Panel C: Pseudotime Distribution Comparison (Ribo-Low vs Ribo-High)
p6C <- ggplot(umap_df, aes(x = Ribo_Subtype, y = Pseudotime, fill = Ribo_Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.55) +
  geom_boxplot(width = 0.18, fill = "white", outlier.shape = NA, linewidth = 0.55) +
  stat_compare_means(method = "wilcox.test", label = "p.format", label.x = 1.35, size = 4.5) +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4")) +
  scale_x_discrete(labels = c("Ribo-High", "Ribo-Low")) +
  labs(title = "C. Pseudotime Shift Across Ribosomal States", x = "Malignant Subpopulation", y = "Inferred Pseudotime") +
  pub_theme + theme(legend.position = "none")

# Panel D: Dynamic Expression Trends Along Pseudotime
trend_genes <- intersect(c("RPS6", "RPL19", "MYC", "ESR1", "ERBB2"), target_genes)
trend_df <- expr_df |>
  dplyr::select(Pseudotime, all_of(trend_genes)) |>
  pivot_longer(cols = all_of(trend_genes), names_to = "Gene", values_to = "Expression")
trend_df$Gene <- factor(trend_df$Gene, levels = trend_genes)

p6D <- ggplot(trend_df, aes(x = Pseudotime, y = Expression, color = Gene)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = TRUE, linewidth = 1.3) +
  labs(title = "D. Dynamic Gene Expression Along Pseudotime", x = "Inferred Pseudotime", y = "Smoothed Log-Normalized Expression") +
  pub_theme + theme(legend.text = element_text(face = "italic", size = 12))

fig6 <- (p6A | p6B) / (p6C | p6D) + plot_layout(heights = c(1.05, 1.05))
agg_tiff("results/figures/Figure6_Pseudotime_Trajectory.tiff", width = 16, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig6); dev.off()
ggsave("results/figures/Figure6_Pseudotime_Trajectory_Preview.pdf", plot = fig6, width = 16, height = 12)
agg_png("results/figures/Figure6_Word.png", width = 16, height = 12, units = "in", res = 300); print(fig6); dev.off()
message("=== STEP 5 COMPLETED SUCCESSFULLY! ===")
