suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ragg)
})

merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")

# Replace underscores with clean publication labels
clean_labels <- c(
  "Epithelial"  = "Epithelial",
  "T_NK_Cells"  = "T/NK Cells",
  "Myeloid"     = "Myeloid",
  "B_Plasma"    = "B/Plasma",
  "Fibroblasts" = "Fibroblasts",
  "Endothelial" = "Endothelial"
)
merged$CellType_Clean <- factor(unname(clean_labels[as.character(merged$CellType)]),
                                levels = c("Epithelial", "T/NK Cells", "Myeloid", "B/Plasma", "Fibroblasts", "Endothelial"))

pal_cells <- c(
  "Epithelial"  = "#E64B35",
  "T/NK Cells"  = "#4DBBD5",
  "Myeloid"     = "#00A087",
  "B/Plasma"    = "#3C5488",
  "Fibroblasts" = "#F39B7F",
  "Endothelial" = "#8491B4"
)

sample_order <- c("GSM4909294", "GSM4909293", "GSM4909289", "GSM5354513", "GSM5354521")
merged$sample_id <- factor(merged$sample_id, levels = sample_order)

pub_theme <- theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 10)),
    axis.title = element_text(face = "bold", size = 14, color = "black"),
    axis.text = element_text(face = "bold", size = 13, color = "black"),
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12.5, face = "bold"),
    axis.line = element_line(linewidth = 0.9, color = "black"),
    axis.ticks = element_line(linewidth = 0.9, color = "black")
  )

# Panel A: Fixed right margin so 20,000 never clips
df_qc <- merged@meta.data |>
  group_by(sample_id, dataset) |>
  summarise(Cells = n(), .groups = "drop")

pA <- ggplot(df_qc, aes(x = factor(sample_id, levels = rev(sample_order)), y = Cells, fill = dataset)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.7) +
  geom_text(aes(label = format(Cells, big.mark = ",")), hjust = -0.15, size = 4.8, fontface = "bold", color = "black") +
  coord_flip() +
  scale_fill_manual(values = c("GSE161529" = "#00A087", "GSE176078" = "#3C5488"), name = "Cohort:") +
  scale_y_continuous(limits = c(0, 21000), expand = expansion(mult = c(0, 0.04)), labels = scales::comma) +
  labs(title = "A. High-Quality Singlets per Tumor (n = 5)",
       x = "Patient Sample ID", y = "Retained Singlets (Cells)") +
  pub_theme +
  theme(legend.position = "top",
        legend.background = element_rect(color = "grey75", linewidth = 0.5),
        plot.margin = margin(t = 10, r = 22, b = 10, l = 10))

# Panel B: UMAP with direct cluster labels on top + clean legend
pB <- DimPlot(merged, reduction = "umap", group.by = "CellType_Clean", cols = pal_cells,
              pt.size = 0.35, label = TRUE, repel = TRUE, label.size = 4.8, label.box = TRUE) +
  labs(title = "B. Harmony-Integrated TME Atlas (n = 36,118)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme +
  theme(legend.title = element_blank(),
        legend.position = "right",
        legend.key.size = unit(0.7, "cm")) +
  guides(color = guide_legend(override.aes = list(size = 5.5)))

# Panel C: DotPlot with clean lineage names (no underscores)
dot_genes <- intersect(c("EPCAM", "KRT18", "ERBB2", "ESR1", "CD3D", "NKG7", "CD68", "LYZ", "CD79A", "MZB1", "COL1A1", "DCN", "PECAM1", "VWF"), rownames(merged))

pC <- DotPlot(merged, features = dot_genes, group.by = "CellType_Clean", cols = c("#E8ECEF", "#B2182B"), dot.scale = 7.5) +
  labs(title = "C. Canonical Lineage & Receptor Markers", x = "Marker Genes", y = "Cell Lineage") +
  pub_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold.italic", size = 13),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9),
        legend.position = "right")

# Panel D: Cellular Composition with BLACK percentage labels
df_prop <- merged@meta.data |>
  count(sample_id, CellType_Clean) |>
  group_by(sample_id) |>
  mutate(Pct = n / sum(n) * 100)

pD <- ggplot(df_prop, aes(x = sample_id, y = Pct, fill = CellType_Clean)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.6) +
  geom_text(aes(label = ifelse(Pct >= 7.5, paste0(round(Pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 4.3, fontface = "bold", color = "black") +
  scale_fill_manual(values = pal_cells, name = "Cell Lineage") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100.5)) +
  labs(title = "D. Cellular Composition per Tumor (n = 5)",
       x = "Patient Sample ID", y = "Relative Proportion (%)") +
  pub_theme +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 12.5),
        legend.position = "none")

fig2_v4 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.1), widths = c(1, 1.18))

agg_tiff("results/figures/Figure2_scRNA_Landscape.tiff", width = 16.5, height = 13, units = "in", res = 1000, compression = "lzw")
print(fig2_v4)
dev.off()

ggsave("results/figures/Figure2_scRNA_Landscape_Preview.pdf", plot = fig2_v4, width = 16.5, height = 13)
message("Figure 2 updated with on-cluster labels & underscore-free names!")