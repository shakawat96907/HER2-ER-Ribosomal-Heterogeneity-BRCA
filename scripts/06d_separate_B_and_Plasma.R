suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel); library(ragg)
})

merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")

pal_cells <- c(
  "Epithelial"   = "#E64B35",
  "T Cells"      = "#4DBBD5",
  "NK Cells"     = "#91D1C2",
  "B Cells"      = "#3C5488",
  "Plasma Cells" = "#7E6148",
  "Myeloid"      = "#00A087",
  "Fibroblasts"  = "#F39B7F",
  "Endothelial"  = "#8491B4"
)

sample_order <- c("GSM4909294", "GSM4909293", "GSM4909289", "GSM5354513", "GSM5354521")
merged$sample_id <- factor(merged$sample_id, levels = sample_order)

pub_theme <- theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 10)),
    axis.title = element_text(face = "bold", size = 14, color = "black"),
    axis.text = element_text(face = "bold", size = 12.5, color = "black"),
    legend.title = element_text(face = "bold", size = 12.5),
    legend.text = element_text(size = 11.5, face = "bold"),
    axis.line = element_line(linewidth = 0.9, color = "black"),
    axis.ticks = element_line(linewidth = 0.9, color = "black")
  )

df_qc <- merged@meta.data |> group_by(sample_id, dataset) |> summarise(Cells = n(), .groups = "drop")
pA <- ggplot(df_qc, aes(x = factor(sample_id, levels = rev(sample_order)), y = Cells, fill = dataset)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.7) +
  geom_text(aes(label = format(Cells, big.mark = ",")), hjust = -0.15, size = 4.8, fontface = "bold", color = "black") +
  coord_flip() + scale_fill_manual(values = c("GSE161529" = "#00A087", "GSE176078" = "#3C5488"), name = "Cohort:") +
  scale_y_continuous(limits = c(0, 21000), expand = expansion(mult = c(0, 0.04)), labels = scales::comma) +
  labs(title = "A. High-Quality Singlets per Tumor (n = 5)", x = "Patient Sample ID", y = "Retained Singlets (Cells)") +
  pub_theme + theme(legend.position = "top", legend.background = element_rect(color = "grey75", linewidth = 0.5), plot.margin = margin(t = 10, r = 22, b = 10, l = 10))

pB <- DimPlot(merged, reduction = "umap", group.by = "CellType_Clean", cols = pal_cells, pt.size = 0.35, label = TRUE, repel = TRUE, label.size = 4.3, label.box = TRUE) +
  labs(title = "B. Harmony-Integrated TME Atlas (n = 36,118)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.title = element_blank(), legend.position = "right", legend.key.size = unit(0.6, "cm")) +
  guides(color = guide_legend(override.aes = list(size = 5)))
dot_genes <- intersect(c("EPCAM", "KRT18", "ERBB2", "ESR1", "CD3D", "CD3E", "NKG7", "GNLY", "MS4A1", "CD79A", "MZB1", "JCHAIN", "CD68", "LYZ", "COL1A1", "DCN", "PECAM1", "VWF"), rownames(merged))
pC <- DotPlot(merged, features = dot_genes, group.by = "CellType_Clean", cols = c("#E8ECEF", "#B2182B"), dot.scale = 6.5) +
  labs(title = "C. Canonical Lineage & Receptor Markers", x = "Marker Genes", y = "Cell Lineage") +
  pub_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold.italic", size = 12), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9), legend.position = "right")

# Panel D: Show ALL non-zero percentages cleanly + explicit Cell Lineage Legend
df_prop <- merged@meta.data |>
  count(sample_id, CellType_Clean) |>
  group_by(sample_id) |>
  arrange(sample_id, desc(CellType_Clean)) |>
  mutate(
    Pct = n / sum(n) * 100,
    ypos = cumsum(Pct) - 0.5 * Pct,
    lbl = ifelse(Pct > 0, paste0(round(Pct, 1), "%"), "")
  )

pD <- ggplot(df_prop, aes(x = sample_id, y = Pct, fill = CellType_Clean)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.6) +
  geom_text(data = subset(df_prop, Pct >= 6.5),
            aes(y = ypos, label = lbl), size = 4.0, fontface = "bold", color = "black") +
  geom_text_repel(data = subset(df_prop, Pct > 0 & Pct < 6.5),
                  aes(y = ypos, label = lbl),
                  size = 3.5, fontface = "bold", color = "black",
                  direction = "y", nudge_x = 0.36, segment.size = 0.4,
                  segment.color = "grey30", min.segment.length = 0, max.overlaps = 30) +
  scale_fill_manual(values = pal_cells, name = "Cell Lineage") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  labs(title = "D. Cellular Composition per Tumor (n = 5)", x = "Patient Sample ID", y = "Relative Proportion (%)") +
  pub_theme +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 12.5),
        legend.position = "right",
        legend.key.size = unit(0.55, "cm"))

fig2_v7 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.12), widths = c(1, 1.22))
agg_tiff("results/figures/Figure2_scRNA_Landscape.tiff", width = 17.5, height = 13.5, units = "in", res = 1000, compression = "lzw"); print(fig2_v7); dev.off()
ggsave("results/figures/Figure2_scRNA_Landscape_Preview.pdf", plot = fig2_v7, width = 17.5, height = 13.5)
agg_png("results/figures/Figure2_Word.png", width = 17.5, height = 13.5, units = "in", res = 300); print(fig2_v7); dev.off()
message("=== Figure 2D Legend & All Percentages Updated! ===")