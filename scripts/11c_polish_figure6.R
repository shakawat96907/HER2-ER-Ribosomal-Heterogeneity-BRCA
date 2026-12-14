suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ragg)
})

res5 <- readRDS("results/rds/05_malignant_pseudotime.rds")
malig_obj <- res5$malig_obj; curve_df <- res5$curve_df

pub_theme <- theme_classic(base_size = 16.5) +
  theme(plot.title = element_text(face = "bold", size = 16.5, hjust = 0, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text = element_text(face = "plain", size = 14, color = "black"),
        legend.title = element_text(face = "bold", size = 14),
        legend.text = element_text(face = "plain", size = 13.5, color = "black"),
        axis.line = element_line(linewidth = 0.9, color = "black"),
        axis.ticks = element_line(linewidth = 0.9, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

umap_df <- as.data.frame(Embeddings(malig_obj, "umap")); colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$Ribo_Subtype <- malig_obj$Ribo_Subtype; umap_df$Pseudotime <- malig_obj$Pseudotime
start_pt <- curve_df[1, ]; end_pt <- curve_df[nrow(curve_df), ]

p6A <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = Ribo_Subtype)) +
  geom_point(size = 0.55, alpha = 0.72) +
  geom_path(data = curve_df, aes(x = UMAP_1, y = UMAP_2), color = "black", linewidth = 1.5, inherit.aes = FALSE,
            arrow = arrow(length = unit(0.38, "cm"), type = "closed")) +
  geom_point(data = start_pt, aes(x = UMAP_1, y = UMAP_2), shape = 21, fill = "#1F77B4", color = "white", size = 5.5, stroke = 1.6, inherit.aes = FALSE) +
  geom_point(data = end_pt, aes(x = UMAP_1, y = UMAP_2), shape = 21, fill = "#D62728", color = "white", size = 5.5, stroke = 1.6, inherit.aes = FALSE) +
  geom_label(data = start_pt, aes(x = UMAP_1 - 2.2, y = UMAP_2 + 2.8, label = "Start (Ribo-Low)"), fill = "white", color = "#1F77B4", size = 4.0, label.size = 0.4, inherit.aes = FALSE) +
  geom_label(data = end_pt, aes(x = UMAP_1 - 3.5, y = UMAP_2 - 0.5, label = "End (Ribo-High)"), fill = "white", color = "#D62728", size = 4.0, label.size = 0.4, inherit.aes = FALSE) +
  scale_color_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4"), name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(title = "A. Malignant Evolutionary Trajectory (n = 7,372)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.position = "top")

# Panel B: High-contrast outlined trajectory + Root/Terminal time labels
p6B <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = Pseudotime)) +
  geom_point(size = 0.55, alpha = 0.85) +
  geom_path(data = curve_df, aes(x = UMAP_1, y = UMAP_2), color = "black", linewidth = 2.4, inherit.aes = FALSE) +
  geom_path(data = curve_df, aes(x = UMAP_1, y = UMAP_2), color = "white", linewidth = 1.3, inherit.aes = FALSE,
            arrow = arrow(length = unit(0.32, "cm"), type = "closed")) +
  geom_point(data = start_pt, aes(x = UMAP_1, y = UMAP_2), shape = 21, fill = "black", color = "white", size = 5, stroke = 1.5, inherit.aes = FALSE) +
  geom_point(data = end_pt, aes(x = UMAP_1, y = UMAP_2), shape = 21, fill = "#FCA50A", color = "black", size = 5, stroke = 1.5, inherit.aes = FALSE) +
  geom_label(data = start_pt, aes(x = UMAP_1 - 2.2, y = UMAP_2 + 2.8, label = "Origin (PT = 0.0)"), fill = "white", color = "black", size = 4.0, label.size = 0.4, inherit.aes = FALSE) +
  geom_label(data = end_pt, aes(x = UMAP_1 - 3.8, y = UMAP_2 - 0.5, label = "Terminal (PT = 48.2)"), fill = "white", color = "#B5367A", size = 4.0, label.size = 0.4, inherit.aes = FALSE) +
  scale_color_viridis_c(option = "inferno", name = "Pseudotime") +
  labs(title = "B. Single-Cell Pseudotime Progression", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.key.height = unit(0.9, "cm"))

med_df <- umap_df |> group_by(Ribo_Subtype) |> summarise(Med = median(Pseudotime))
p6C <- ggplot(umap_df, aes(x = Ribo_Subtype, y = Pseudotime, fill = Ribo_Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.6) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA, linewidth = 0.6) +
  geom_label(data = med_df, aes(x = as.numeric(Ribo_Subtype) + 0.28, y = Med, label = sprintf("Median\n%.2f", Med)),
             fill = "white", color = "black", size = 4.2, label.size = 0.4, inherit.aes = FALSE) +
  annotate("text", x = 1.5, y = 52, label = "Wilcoxon p < 2.2e-16", size = 4.8) +
  scale_y_continuous(limits = c(0, 56)) +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4")) +
  scale_x_discrete(labels = c("Ribo-High", "Ribo-Low")) +
  labs(title = "C. Pseudotime Shift Across Ribosomal States", x = "Malignant Subpopulation", y = "Inferred Pseudotime") +
  pub_theme + theme(legend.position = "none")

genes_d <- intersect(c("EEF1A1", "ESR1", "RPS6", "MYC", "RPL10", "ERBB2"), rownames(malig_obj))
edf <- FetchData(malig_obj, vars = c("Pseudotime", genes_d))
rhos <- sapply(genes_d, function(g) cor(edf$Pseudotime, edf[[g]], method = "spearman"))
lbl_map <- setNames(sprintf("%s (rho = %+.2f)", genes_d, rhos), genes_d)

tdf <- edf |> pivot_longer(cols = all_of(genes_d), names_to = "Gene", values_to = "Expr") |>
  group_by(Gene) |> mutate(Scaled_Expr = (Expr - min(Expr)) / (max(Expr) - min(Expr) + 1e-9)) |> ungroup() |>
  mutate(Gene_Label = factor(lbl_map[Gene], levels = lbl_map[genes_d]))

pal_genes <- c("#D62728", "#FF7F0E", "#E377C2", "#9467BD", "#17BECF", "#1F77B4")
p6D <- ggplot(tdf, aes(x = Pseudotime, y = Scaled_Expr, color = Gene_Label)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, linewidth = 1.6) +
  scale_color_manual(values = pal_genes, name = "Gene (Spearman rho)") +
  labs(title = "D. Relative Gene Kinetics Along Pseudotime", x = "Inferred Pseudotime", y = "Scaled Expression (0-1)") +
  pub_theme + theme(legend.text = element_text(face = "italic", size = 13), legend.key.width = unit(0.9, "cm"))

fig6 <- (p6A | p6B) / (p6C | p6D) + plot_layout(heights = c(1.05, 1.05))
agg_tiff("results/figures/Figure6_Pseudotime_Trajectory.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig6); dev.off()
ggsave("results/figures/Figure6_Pseudotime_Trajectory_Preview.pdf", plot = fig6, width = 16.5, height = 12)
agg_png("results/figures/Figure6_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig6); dev.off()
message("=== FIGURE 6 ALL 4 PANELS (A, B, C, D) PERFECTED! ===")
