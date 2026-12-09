suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ragg)
})

merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")

pal_cells <- c(
  "Epithelial"  = "#E64B35",
  "T_NK_Cells"  = "#4DBBD5",
  "Myeloid"     = "#00A087",
  "B_Plasma"    = "#3C5488",
  "Fibroblasts" = "#F39B7F",
  "Endothelial" = "#8491B4"
)

# Consistent sample ordering across Panel A and Panel D
sample_order <- c("GSM4909294", "GSM4909293", "GSM4909289", "GSM5354513", "GSM5354521")
merged$sample_id <- factor(merged$sample_id, levels = sample_order)

pub_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0, margin = margin(b = 8)),
    axis.title = element_text(face = "bold", size = 12, color = "black"),
    axis.text = element_text(face = "bold", size = 11, color = "black"),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 11, face = "bold"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black")
  )

# Panel A: High-Quality Singlets per Sample (All 5 Samples Clearly Labeled)
df_qc <- merged@meta.data |>
  group_by(sample_id, dataset) |>
  summarise(Cells = n(), .groups = "drop")

pA <- ggplot(df_qc, aes(x = factor(sample_id, levels = rev(sample_order)), y = Cells, fill = dataset)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.6) +
  geom_text(aes(label = format(Cells, big.mark = ",")), hjust = -0.15, size = 4.2, fontface = "bold") +
  coord_flip() +
  scale_fill_manual(values = c("GSE161529" = "#00A087", "GSE176078" = "#3C5488"), name = "Dataset Cohort:") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22)), labels = scales::comma) +
  labs(title = "A. High-Quality Singlets Across Confirmed HER2+/ER+ Tumors (n = 5)",
       x = "Patient Sample ID", y = "Retained Singlets (Cells)") +
  pub_theme +
  theme(legend.position = "top", legend.background = element_rect(color = "grey80", linewidth = 0.4))

# Panel B: Harmony UMAP
pB <- DimPlot(merged, reduction = "umap", group.by = "CellType", cols = pal_cells, pt.size = 0.3) +
  labs(title = "B. Harmony-Integrated TME Atlas (n = 36,118 Cells)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme +
  theme(legend.title = element_blank(),
        legend.position = "right",
        legend.key.size = unit(0.6, "cm")) +
  guides(color = guide_legend(override.aes = list(size = 4.5)))

# Panel C: Canonical Lineage & Receptor DotPlot
dot_genes <- intersect(c("EPCAM", "KRT18", "ERBB2", "ESR1", "CD3D", "NKG7", "CD68", "LYZ", "CD79A", "MZB1", "COL1A1", "DCN", "PECAM1", "VWF"), rownames(merged))

pC <- DotPlot(merged, features = dot_genes, group.by = "CellType", cols = c("#E8ECEF", "#B2182B"), dot.scale = 6.5) +
  labs(title = "C. Canonical Lineage & Receptor Marker Expression", x = "Marker Genes", y = "Annotated Cell Lineage") +
  pub_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold.italic", size = 11.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
        legend.position = "right")

# Panel D: Cellular Composition Across All 5 Patients (With Black Borders & Clear Labels)
df_prop <- merged@meta.data |>
  count(sample_id, CellType) |>
  group_by(sample_id) |>
  mutate(Pct = n / sum(n) * 100)

pD <- ggplot(df_prop, aes(x = sample_id, y = Pct, fill = CellType)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.5) +
  geom_text(aes(label = ifelse(Pct >= 8, paste0(round(Pct, 1), "%"), "")),
            position = position_stack(vjust = 0.5), size = 3.6, fontface = "bold", color = "white") +
  scale_fill_manual(values = pal_cells, name = "Cell Lineage") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 100.5)) +
  labs(title = "D. Cellular Composition per HER2+/ER+ Tumor (n = 5)",
       x = "Patient Sample ID", y = "Relative Proportion (%)") +
  pub_theme +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 11),
        legend.position = "none")

fig2_new <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.08), widths = c(1, 1.15))

agg_tiff("results/figures/Figure2_scRNA_Landscape.tiff", width = 15.5, height = 12, units = "in", res = 1000, compression = "lzw")
print(fig2_new)
dev.off()

ggsave("results/figures/Figure2_scRNA_Landscape_Preview.pdf", plot = fig2_new, width = 15.5, height = 12)
message("Publication-grade Figure 2 updated at 1000 DPI TIFF!")