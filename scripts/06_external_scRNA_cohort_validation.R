suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(AUCell); library(clusterProfiler); library(msigdbr); library(ggpubr); library(ragg)
})
set.seed(42)
options(future.globals.maxSize = 3500 * 1024^2)

ext_dir <- "data/external_GSE180286"
txt_files <- list.files(ext_dir, pattern = "\\.expression_matrix\\.txt\\.gz$", full.names = TRUE)
# Keep only primary tumors (*-1.expression_matrix.txt.gz; -2 and -3 are lymph node metastases)
pt_files <- txt_files[grepl("-1\\.expression_matrix", basename(txt_files))]
if (length(pt_files) == 0) pt_files <- txt_files

screen_df <- data.frame()
valid_objs <- list()

for (tf in pt_files) {
  sid <- sub("_.*$", "", basename(tf))
  message("Screening external tumor: ", sid)
  mat <- data.table::fread(tf, data.table = FALSE)
  rownames(mat) <- make.unique(as.character(mat[, 1]))
  mat <- as.matrix(mat[, -1])
  obj <- CreateSeuratObject(counts = mat, project = sid, min.cells = 3, min.features = 200)
  rm(mat); gc()
  obj$sample_id <- sid
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj <- subset(obj, subset = nFeature_RNA >= 200 & nFeature_RNA <= 7500 & nCount_RNA >= 500 & percent.mt < 20)
  obj <- NormalizeData(obj, verbose = FALSE)
  
  epi_markers <- intersect(c("EPCAM", "KRT18", "KRT8", "KRT19"), rownames(obj))
  if (length(epi_markers) == 0) next
  epi_expr <- colSums(GetAssayData(obj, layer = "data")[epi_markers, , drop = FALSE])
  epi_cells <- names(epi_expr)[epi_expr > 0]
  n_epi <- length(epi_cells)
  
  esr1_pct <- if (n_epi > 0 && "ESR1" %in% rownames(obj)) round(mean(GetAssayData(obj, layer = "data")["ESR1", epi_cells] > 0) * 100, 2) else 0
  erbb2_pct <- if (n_epi > 0 && "ERBB2" %in% rownames(obj)) round(mean(GetAssayData(obj, layer = "data")["ERBB2", epi_cells] > 0) * 100, 2) else 0
  is_dp <- (n_epi >= 50 && esr1_pct >= 5.0 && erbb2_pct >= 10.0)
  
  screen_df <- rbind(screen_df, data.frame(Sample = sid, Total_Cells = ncol(obj), Epi_Cells = n_epi, ESR1_Pos_Pct = esr1_pct, ERBB2_Pos_Pct = erbb2_pct, Status = ifelse(is_dp, "Retained (HER2+/ER+)", "Excluded")))
  if (is_dp) valid_objs[[sid]] <- subset(obj, cells = epi_cells)
  rm(obj); gc()
}

write.csv(screen_df, "results/tables/TableS8_External_GSE180286_Screening.csv", row.names = FALSE)
print(screen_df)
if (length(valid_objs) == 0) stop("No HER2+/ER+ samples matched in GSE180286.")
ext_epi <- if (length(valid_objs) == 1) valid_objs[[1]] else merge(valid_objs[[1]], y = valid_objs[-1])
rm(valid_objs); gc()

ext_epi <- JoinLayers(ext_epi)
ext_epi <- NormalizeData(ext_epi, verbose = FALSE) |>
  FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
  ScaleData(vars.to.regress = "percent.mt", verbose = FALSE) |>
  RunPCA(npcs = 20, verbose = FALSE) |>
  RunUMAP(dims = 1:15, verbose = FALSE)

ribo_genes <- grep("^RP[SL][0-9]", rownames(ext_epi), value = TRUE)
expr_mat <- GetAssayData(ext_epi, assay = "RNA", layer = "data")
ranks <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
auc_res <- AUCell_calcAUC(list(Ribosomal_Module = ribo_genes), ranks, verbose = FALSE)
ext_epi$Ribo_AUCell <- as.numeric(getAUC(auc_res)["Ribosomal_Module", colnames(ext_epi)])

med_ext <- median(ext_epi$Ribo_AUCell)
ext_epi$Ribo_Subtype <- factor(ifelse(ext_epi$Ribo_AUCell >= med_ext, "Ribo-High", "Ribo-Low"), levels = c("Ribo-High", "Ribo-Low"))
saveRDS(ext_epi, "results/rds/06_external_GSE180286_epi.rds")

tab6 <- as.data.frame.matrix(table(ext_epi$sample_id, ext_epi$Ribo_Subtype))
tab6$Total_Epithelial <- rowSums(tab6)
tab6$Median_Ribo_AUCell <- round(tapply(ext_epi$Ribo_AUCell, ext_epi$sample_id, median)[rownames(tab6)], 4)
write.csv(tab6, "results/tables/Table6_External_Cohort_Validation.csv")
print(tab6)

rep_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2"), rownames(ext_epi))
rep_stats <- lapply(rep_genes, function(g) {
  v1 <- FetchData(ext_epi, vars = g)[ext_epi$Ribo_Subtype == "Ribo-High", 1]
  v2 <- FetchData(ext_epi, vars = g)[ext_epi$Ribo_Subtype == "Ribo-Low", 1]
  wt <- wilcox.test(v1, v2)
  data.frame(Gene = g, Mean_RiboHigh = round(mean(v1), 3), Mean_RiboLow = round(mean(v2), 3), P_value = signif(wt$p.value, 3))
}) |> bind_rows()
write.csv(rep_stats, "results/tables/TableS9_External_Receptor_Replication.csv", row.names = FALSE)
print(rep_stats)

Idents(ext_epi) <- "Ribo_Subtype"
ext_degs <- FindMarkers(ext_epi, ident.1 = "Ribo-High", ident.2 = "Ribo-Low", min.pct = 0.1, logfc.threshold = 0.1, verbose = FALSE)
glist <- sort(setNames(ext_degs$avg_log2FC, rownames(ext_degs)), decreasing = TRUE)
h_sets <- msigdbr(species = "Homo sapiens", category = "H") |> dplyr::select(gs_name, gene_symbol)
ext_gsea <- as.data.frame(GSEA(geneList = glist, TERM2GENE = h_sets, pvalueCutoff = 0.05, verbose = FALSE, seed = 42))
ext_gsea$Pathway <- gsub("^HALLMARK_", "", ext_gsea$Description) |> gsub("_", " ", x = _)
write.csv(ext_gsea, "results/tables/TableS10_External_Hallmark_GSEA.csv", row.names = FALSE)
print(head(ext_gsea[, c("Pathway", "NES", "p.adjust")], 10))

pub_theme <- theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 15.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 14, color = "black"),
        axis.text = element_text(face = "plain", size = 13, color = "black"),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(face = "plain", size = 12.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

p7A <- DimPlot(ext_epi, reduction = "umap", group.by = "Ribo_Subtype", cols = c("Ribo-High" = "#D62728", "Ribo-Low" = "#1F77B4"), pt.size = 0.5) +
  labs(title = paste0("A. External GSE180286 Cohort (n = ", ncol(ext_epi), ")"), x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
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
  pub_theme + theme(strip.text = element_text(face = "italic", size = 13), legend.position = "none")

top_eg <- bind_rows(ext_gsea |> filter(NES > 0) |> arrange(desc(NES)) |> head(5),
                    ext_gsea |> filter(NES < 0) |> arrange(NES) |> head(5)) |>
  mutate(Dir = ifelse(NES > 0, "Enriched in Ribo-High", "Enriched in Ribo-Low"), hj = ifelse(NES > 0, -0.15, 1.15))

p7D <- ggplot(top_eg, aes(x = reorder(Pathway, NES), y = NES, fill = Dir)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", NES), hjust = hj), size = 3.8, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(min(top_eg$NES) - 0.6, max(top_eg$NES) + 0.6)) +
  scale_fill_manual(values = c("Enriched in Ribo-High" = "#D62728", "Enriched in Ribo-Low" = "#1F77B4"), name = NULL) +
  labs(title = "D. External Hallmark Pathway Concordance", x = NULL, y = "Normalized Enrichment Score (NES)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(size = 11))

fig7 <- (p7A | p7B) / (p7C | p7D) + plot_layout(heights = c(1.05, 1.08), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure7_External_scRNA_Validation.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig7); dev.off()
ggsave("results/figures/Figure7_External_scRNA_Validation_Preview.pdf", plot = fig7, width = 16.5, height = 12)
agg_png("results/figures/Figure7_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig7); dev.off()
message("=== STEP 6 COMPLETED SUCCESSFULLY! ===")
