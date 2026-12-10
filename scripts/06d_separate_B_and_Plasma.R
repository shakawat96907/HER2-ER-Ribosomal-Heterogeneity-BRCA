suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ragg); library(officer); library(flextable)
})

merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")

# Split B Cells (MS4A1/CD19/CD79A+) vs Plasma Cells (MZB1/JCHAIN/IGHG1 high)
merged$CellType_Clean <- as.character(merged$CellType_Clean)
bp_cells <- which(merged$CellType_Clean == "B/Plasma")

b_exp <- colMeans(GetAssayData(merged, assay = "RNA", layer = "data")[intersect(c("MS4A1", "CD19", "CD79A"), rownames(merged)), bp_cells, drop = FALSE])
p_exp <- colMeans(GetAssayData(merged, assay = "RNA", layer = "data")[intersect(c("MZB1", "JCHAIN", "IGHG1", "XBP1"), rownames(merged)), bp_cells, drop = FALSE])

merged$CellType_Clean[bp_cells] <- ifelse(p_exp > b_exp, "Plasma Cells", "B Cells")

clean_levels <- c("Epithelial", "T Cells", "NK Cells", "B Cells", "Plasma Cells", "Myeloid", "Fibroblasts", "Endothelial")
merged$CellType_Clean <- factor(merged$CellType_Clean, levels = clean_levels)
saveRDS(merged, "results/rds/01_integrated_HER2_ER_seurat.rds")

# Update Table 1 CSV
sample_order <- c("GSM4909294", "GSM4909293", "GSM4909289", "GSM5354513", "GSM5354521")
merged$sample_id <- factor(merged$sample_id, levels = sample_order)
tab1 <- as.data.frame.matrix(table(merged$sample_id, merged$CellType_Clean))
tab1$Total_Cells <- rowSums(tab1)
write.csv(tab1, "results/tables/Table1_HER2_ER_Cohort_CellCounts.csv")
print(tab1)
print(colSums(tab1))
print(round(prop.table(table(merged$CellType_Clean)) * 100, 2))

# Regenerate Figure 2 (1000 DPI TIFF + PDF + Word PNG)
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

pub_theme <- theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 10)),
    axis.title = element_text(face = "bold", size = 14, color = "black"),
    axis.text = element_text(face = "bold", size = 12.5, color = "black"),
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12, face = "bold"),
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

df_prop <- merged@meta.data |> count(sample_id, CellType_Clean) |> group_by(sample_id) |> mutate(Pct = n / sum(n) * 100)
pD <- ggplot(df_prop, aes(x = sample_id, y = Pct, fill = CellType_Clean)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.6) +
  geom_text(aes(label = ifelse(Pct >= 7.5, paste0(round(Pct, 1), "%"), "")), position = position_stack(vjust = 0.5), size = 4.3, fontface = "bold", color = "black") +
  scale_fill_manual(values = pal_cells) + scale_y_continuous(expand = c(0, 0), limits = c(0, 100.5)) +
  labs(title = "D. Cellular Composition per Tumor (n = 5)", x = "Patient Sample ID", y = "Relative Proportion (%)") +
  pub_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 12.5), legend.position = "none")

fig2_v6 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1, 1.1), widths = c(1, 1.18))
agg_tiff("results/figures/Figure2_scRNA_Landscape.tiff", width = 17, height = 13.5, units = "in", res = 1000, compression = "lzw"); print(fig2_v6); dev.off()
ggsave("results/figures/Figure2_scRNA_Landscape_Preview.pdf", plot = fig2_v6, width = 17, height = 13.5)
agg_png("results/figures/Figure2_Word.png", width = 17, height = 13.5, units = "in", res = 300); print(fig2_v6); dev.off()
message("=== All 8 Cell Lineages Separated & Figure 2 Updated! ===")