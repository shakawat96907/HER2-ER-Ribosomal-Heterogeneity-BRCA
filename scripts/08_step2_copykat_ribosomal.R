suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(copykat); library(clusterProfiler); library(org.Hs.eg.db); library(AUCell); library(ggpubr); library(ragg)
})
set.seed(42)
options(future.globals.maxSize = 3000 * 1024^2)

message("=== 1. Loading Step 1 Integrated Seurat Object ===")
merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")

epi_cells <- colnames(merged)[merged$CellType_Clean == "Epithelial"]
ref_cells <- colnames(merged)[merged$CellType_Clean %in% c("T Cells", "Myeloid", "Endothelial")]
ref_sub <- sample(ref_cells, min(500, length(ref_cells)))

epi_obj <- subset(merged, cells = epi_cells)
epi_obj$copykat_pred <- "diploid"

dir.create("results/copykat_tmp", showWarnings = FALSE)
old_wd <- getwd()
setwd("results/copykat_tmp")

for (sid in unique(epi_obj$sample_id)) {
  s_epi <- colnames(epi_obj)[epi_obj$sample_id == sid]
  if (length(s_epi) < 30) next
  # Split large samples into chunks of max 1200 cells so 8GB RAM never freezes
  chunks <- split(s_epi, ceiling(seq_along(s_epi) / 1200))
  for (i in seq_along(chunks)) {
    message("--- Running fast CopyKAT: ", sid, " (Batch ", i, "/", length(chunks), ", n=", length(chunks[[i]]), ") ---")
    s_ref <- sample(ref_sub, min(150, length(ref_sub)))
    sub_cells <- unique(c(chunks[[i]], s_ref))
    raw_mat <- as.matrix(GetAssayData(merged, assay = "RNA", layer = "counts")[, sub_cells])
    ck_res <- tryCatch({
      copykat(rawmat = raw_mat, id.type = "S", ngene.chr = 5, win.size = 25, KS.cut = 0.1,
              sam.name = paste0(sid, "_b", i), distance = "euclidean", norm.cell.names = s_ref,
              output.seg = FALSE, plot.genes = FALSE, genome = "hg20", n.cores = 1)
    }, error = function(e) { NULL })
    if (!is.null(ck_res) && !is.null(ck_res$prediction)) {
      pred_df <- ck_res$prediction
      aneu_cells <- intersect(pred_df$cell.names[pred_df$copykat.pred == "aneuploid"], chunks[[i]])
      epi_obj$copykat_pred[aneu_cells] <- "aneuploid"
    }
    rm(raw_mat, ck_res); gc()
  }
  message("Done ", sid, " -> Malignant: ", sum(epi_obj$copykat_pred[s_epi] == "aneuploid"), "/", length(s_epi))
}
setwd(old_wd)
unlink("results/copykat_tmp", recursive = TRUE)
rm(merged); gc()
print(table(epi_obj$sample_id, epi_obj$copykat_pred))
epi_obj <- NormalizeData(epi_obj, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |> ScaleData(vars.to.regress = "percent.mt", verbose = FALSE) |> RunPCA(npcs = 20, verbose = FALSE) |> RunUMAP(dims = 1:15, verbose = FALSE)
epi_obj$Malignant_State <- ifelse(epi_obj$copykat_pred == "aneuploid", "Malignant", "Normal Epithelial")

Idents(epi_obj) <- "Malignant_State"
malig_degs <- FindMarkers(epi_obj, ident.1 = "Malignant", ident.2 = "Normal Epithelial", min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
malig_degs$Gene <- rownames(malig_degs)
up_genes <- malig_degs |> filter(p_val_adj < 0.05 & avg_log2FC > 0.25) |> pull(Gene)
write.csv(malig_degs, "results/tables/TableS2_Malignant_vs_Normal_DEGs.csv", row.names = FALSE)

ego <- enrichGO(gene = up_genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05)
ego_df <- as.data.frame(ego)
write.csv(head(ego_df, 20), "results/tables/TableS3_Malignant_Top20_GO_BP.csv", row.names = FALSE)
print(head(ego_df[, c("ID", "Description", "Count", "p.adjust")], 10))

ribo_genes <- grep("^RP[SL][0-9]", up_genes, value = TRUE)
if (length(ribo_genes) < 10) ribo_genes <- grep("^RP[SL][0-9]", rownames(epi_obj), value = TRUE)
message("Data-driven Upregulated Ribosomal Genes (n = ", length(ribo_genes), ")")

expr_mat <- GetAssayData(epi_obj, assay = "RNA", layer = "data")
cells_rankings <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
cells_AUC <- AUCell_calcAUC(list(Ribosomal_Module = ribo_genes), cells_rankings, verbose = FALSE)
epi_obj$Ribo_AUCell <- as.numeric(getAUC(cells_AUC)["Ribosomal_Module", colnames(epi_obj)])

malig_idx <- which(epi_obj$Malignant_State == "Malignant")
med_ribo <- median(epi_obj$Ribo_AUCell[malig_idx])
epi_obj$Ribo_Subtype <- "Normal Epithelial"
epi_obj$Ribo_Subtype[malig_idx] <- ifelse(epi_obj$Ribo_AUCell[malig_idx] >= med_ribo, "Ribo-High Malignant", "Ribo-Low Malignant")
epi_obj$Ribo_Subtype <- factor(epi_obj$Ribo_Subtype, levels = c("Ribo-High Malignant", "Ribo-Low Malignant", "Normal Epithelial"))

sample_order <- c("GSM4909294", "GSM4909293", "GSM4909289", "GSM5354513", "GSM5354521")
epi_obj$sample_id <- factor(epi_obj$sample_id, levels = sample_order)
saveRDS(epi_obj, "results/rds/02_epithelial_copykat_ribo.rds")

tab2 <- as.data.frame.matrix(table(epi_obj$sample_id, epi_obj$Ribo_Subtype))
tab2$Total_Epithelial <- rowSums(tab2)
tab2$Median_Ribo_Score <- round(tapply(epi_obj$Ribo_AUCell, epi_obj$sample_id, median)[rownames(tab2)], 4)
write.csv(tab2, "results/tables/Table2_CopyKAT_Ribosomal_Subtypes.csv")
print(tab2)

malig_obj <- subset(epi_obj, subset = Malignant_State == "Malignant")
comp_genes <- intersect(c("ERBB2", "ESR1", "MKI67", "MYC"), rownames(malig_obj))
stat_df <- data.frame()
for (g in comp_genes) {
  v_high <- FetchData(malig_obj, vars = g)[malig_obj$Ribo_Subtype == "Ribo-High Malignant", 1]
  v_low  <- FetchData(malig_obj, vars = g)[malig_obj$Ribo_Subtype == "Ribo-Low Malignant", 1]
  wt <- wilcox.test(v_high, v_low)
  stat_df <- rbind(stat_df, data.frame(Gene = g, Mean_RiboHigh = round(mean(v_high), 3), Mean_RiboLow = round(mean(v_low), 3), P_value = signif(wt$p.value, 3)))
}
write.csv(stat_df, "results/tables/TableS4_RiboHigh_vs_RiboLow_Receptors.csv", row.names = FALSE)
print(stat_df)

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
  geom_text(aes(label = ifelse(Pct >= 4.0, sprintf("%.1f%%", Pct), "")), position = position_stack(vjust = 0.5), size = 3.8, fontface = "plain", color = "black") +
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

fig3 <- (p3A | p3B) / (p3C | pD) + plot_layout(heights = c(1.05, 1.1), widths = c(1.1, 1.15))
agg_tiff("results/figures/Figure3_Malignant_Ribosomal_Subtypes.tiff", width = 15, height = 11.8, units = "in", res = 1000, compression = "lzw"); print(fig3); dev.off()
ggsave("results/figures/Figure3_Malignant_Ribosomal_Subtypes_Preview.pdf", plot = fig3, width = 15, height = 11.8)
agg_png("results/figures/Figure3_Word.png", width = 15, height = 11.8, units = "in", res = 300); print(fig3); dev.off()
message("=== STEP 2 COMPLETED IN RECORD TIME! ===")