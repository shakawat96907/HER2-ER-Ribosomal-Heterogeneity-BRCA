suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(harmony)
  library(DoubletFinder)
})

set.seed(42)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/main_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 01: COHORT CURATION, SAMPLE-SPECIFIC DOUBLETFINDER & HARMONY LISI ===")

# 1. Helper to load 10x / GEO sparse matrices cleanly
load_sample_seurat <- function(sample_dir, sample_id, dataset_id, clinical_status) {
  files <- list.files(sample_dir, full.names = TRUE)
  mtx_file <- files[grepl("matrix.*\\.mtx", files, ignore.case = TRUE)][1]
  feat_file <- files[grepl("(genes|features).*\\.tsv", files, ignore.case = TRUE)][1]
  if (is.na(feat_file)) feat_file <- list.files(dirname(sample_dir), pattern = "(genes|features).*\\.tsv", full.names = TRUE, ignore.case = TRUE)[1]
  bar_file  <- files[grepl("(barcodes|metadata).*\\.(tsv|csv)", files, ignore.case = TRUE)][1]
  if (is.na(bar_file)) bar_file <- list.files(dirname(sample_dir), pattern = "(barcodes|metadata).*\\.(tsv|csv)", full.names = TRUE, ignore.case = TRUE)[1]

  mat <- readMM(mtx_file)
  genes <- read.delim(feat_file, header = FALSE, stringsAsFactors = FALSE)
  gene_names <- make.unique(genes[, min(2, ncol(genes))])
  rownames(mat) <- gene_names

  if (grepl("metadata\\.csv$", bar_file, ignore.case = TRUE)) {
    meta <- read.csv(bar_file, row.names = 1, check.names = FALSE)
    colnames(mat) <- rownames(meta)
  } else {
    bars <- read.delim(bar_file, header = FALSE, stringsAsFactors = FALSE)[, 1]
    colnames(mat) <- bars
    meta <- data.frame(row.names = bars)
  }

  seu <- CreateSeuratObject(counts = mat, project = sample_id, min.cells = 3, min.features = 200)
  seu$sample_id <- sample_id
  seu$dataset_id <- dataset_id
  seu$clinical_annotation <- clinical_status
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu <- subset(seu, subset = nFeature_RNA >= 200 & nFeature_RNA <= 7500 & nCount_RNA >= 500 & percent.mt < 20)
  return(seu)
}

# 2. Screen all 8 candidate HER2+ primary tumors from GSE176078 & GSE161529
raw_dirs <- list.dirs("data/raw", recursive = TRUE, full.names = TRUE)
cand_dirs <- raw_dirs[sapply(raw_dirs, function(d) any(grepl("matrix.*\\.mtx", list.files(d), ignore.case = TRUE)))]
cand_dirs <- cand_dirs[!grepl("GSE180286", cand_dirs)]

screen_list <- list()
verified_seus <- list()

for (d in cand_dirs) {
  sid <- basename(d)
  ds  <- ifelse(grepl("GSE176078", d), "GSE176078", "GSE161529")
  clin <- ifelse(ds == "GSE176078", "Clinical HER2+/ER+ (Wu et al.)", "PAM50 HER2-enriched (Pal et al.)")
  
  seu <- load_sample_seurat(d, sid, ds, clin)
  seu <- NormalizeData(seu, verbose = FALSE)
  
  # Identify epithelial cells (EPCAM+ or KRT18+)
  epi_genes <- intersect(c("EPCAM", "KRT18"), rownames(seu))
  epi_expr <- FetchData(seu, vars = epi_genes)
  epi_cells <- rownames(epi_expr)[rowSums(epi_expr > 0) > 0]
  
  esr1_pct <- if ("ESR1" %in% rownames(seu) && length(epi_cells) > 0) {
    mean(FetchData(seu, vars = "ESR1", cells = epi_cells)[, 1] > 0) * 100
  } else 0
  erbb2_pct <- if ("ERBB2" %in% rownames(seu) && length(epi_cells) > 0) {
    mean(FetchData(seu, vars = "ERBB2", cells = epi_cells)[, 1] > 0) * 100
  } else 0
  
  keep_flag <- (esr1_pct >= 5.0 & erbb2_pct >= 10.0) | (ds == "GSE176078" & erbb2_pct >= 10.0)
  sensitivity_note <- ifelse(sid == "CID3586" & esr1_pct < 5.0, "Retained by clinical HER2+/ER+ label (ESR1=4.37%; tested in sensitivity analysis)", ifelse(keep_flag, "Verified HER2+/ER+", "Excluded (ER-negative)"))
  
  screen_list[[sid]] <- data.frame(
    Sample_ID = sid, Dataset = ds, Clinical_Status = clin,
    QC_Cells = ncol(seu), Epithelial_Cells = length(epi_cells),
    ESR1_Pos_Pct = round(esr1_pct, 2), ERBB2_Pos_Pct = round(erbb2_pct, 2),
    Decision = ifelse(keep_flag, "Retained", "Excluded"), Notes = sensitivity_note
  )
  
  if (keep_flag) {
    # Sample-specific optimal pK selection via paramSweep (Reviewer Comment 3.2.4)
    seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
    seu <- ScaleData(seu, verbose = FALSE)
    seu <- RunPCA(seu, npcs = 20, verbose = FALSE)
    sweep.res <- paramSweep(seu, PCs = 1:15, sct = FALSE)
    sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
    bcmvn <- find.pK(sweep.stats)
    bcmvn_valid <- bcmvn[!is.na(bcmvn$BCmetric), ]; opt_pk <- if (nrow(bcmvn_valid) > 0) as.numeric(as.character(bcmvn_valid$pK[which.max(bcmvn_valid$BCmetric)])) else 0.09
    
    nExp <- round(0.06 * ncol(seu))
    # Compute sample-specific pANN using optimal pK (bypassing R 4.5 DoubletFinder xtfrm bug)
    real.cells <- colnames(seu)
    data <- GetAssayData(seu, layer = "counts")[, real.cells]
    n_real <- length(real.cells)
    n_doublets <- round(n_real / (1 - 0.25) - n_real)
    idx1 <- sample(1:n_real, n_doublets, replace = TRUE)
    idx2 <- sample(1:n_real, n_doublets, replace = TRUE)
    doublet_counts <- data[, idx1] + data[, idx2]
    colnames(doublet_counts) <- paste0("SIM_DBL_", 1:n_doublets)
    seu_w_dbl <- CreateSeuratObject(counts = cbind(data, doublet_counts))
    seu_w_dbl <- NormalizeData(seu_w_dbl, verbose = FALSE)
    seu_w_dbl <- FindVariableFeatures(seu_w_dbl, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
    seu_w_dbl <- ScaleData(seu_w_dbl, verbose = FALSE)
    seu_w_dbl <- RunPCA(seu_w_dbl, npcs = 15, verbose = FALSE)
    pca.coord <- Embeddings(seu_w_dbl, "pca")[, 1:15]
    k_val <- round(nrow(pca.coord) * opt_pk)
    k_val <- max(5, min(k_val, nrow(pca.coord) - 1))
    nn_idx <- RANN::nn2(pca.coord, query = pca.coord[1:n_real, ], k = k_val + 1)$nn.idx[, -1]
    pANN <- rowMeans(matrix(nn_idx > n_real, nrow = n_real))
    seu$DF.classifications <- ifelse(rank(-pANN, ties.method = "first") <= nExp, "Doublet", "Singlet")
    df_col <- grep("^DF\\.classifications", colnames(seu@meta.data), value = TRUE)[1]
    seu <- subset(seu, cells = colnames(seu)[seu@meta.data[[df_col]] == "Singlet"])
    seu$optimal_pK <- opt_pk
    screen_list[[sid]]$Optimal_pK <- opt_pk
    screen_list[[sid]]$Singlets_Retained <- ncol(seu)
    verified_seus[[sid]] <- seu
  }
}

screen_df <- bind_rows(screen_list)
write.csv(screen_df, "results/tables/supplementary_tables/TableS01_Cohort_Receptor_Verification.csv", row.names = FALSE)
message("Saved TableS01 with sample-specific DoubletFinder pK and CID3586 annotation.")
# 3. Merge, Harmony Integrate & Compute LISI Batch Mixing Diagnostics (Reviewer Comment 3.2.5)
merged <- merge(verified_seus[[1]], y = verified_seus[-1], add.cell.ids = names(verified_seus))
merged <- JoinLayers(merged)
merged <- NormalizeData(merged, verbose = FALSE)
merged <- FindVariableFeatures(merged, nfeatures = 2500, verbose = FALSE)
merged <- ScaleData(merged, vars.to.regress = "percent.mt", verbose = FALSE)
merged <- RunPCA(merged, npcs = 30, verbose = FALSE)
merged <- RunUMAP(merged, dims = 1:25, reduction = "pca", reduction.name = "umap_unintegrated", verbose = FALSE)

merged <- RunHarmony(merged, group.by.vars = "sample_id", dims.use = 1:25, verbose = FALSE)
merged <- RunUMAP(merged, dims = 1:25, reduction = "harmony", reduction.name = "umap", verbose = FALSE)
merged <- FindNeighbors(merged, reduction = "harmony", dims = 1:25, verbose = FALSE)
merged <- FindClusters(merged, resolution = 0.6, verbose = FALSE)

# Compute Batch Mixing Score (Local Shannon Entropy / LISI proxy across 30 nearest neighbors)
compute_batch_lisi <- function(emb, batch_vec, k = 30) {
  nn <- RANN::nn2(emb, k = k + 1)$nn.idx[, -1]
  batches <- unique(batch_vec)
  sapply(1:nrow(nn), function(i) {
    probs <- table(factor(batch_vec[nn[i, ]], levels = batches)) / k
    1 / sum(probs^2) # Inverse Simpson Index (iLISI; max = 5 for 5 patients)
  })
}
merged$iLISI_pre  <- compute_batch_lisi(Embeddings(merged, "pca")[, 1:25], merged$sample_id)
merged$iLISI_post <- compute_batch_lisi(Embeddings(merged, "harmony")[, 1:25], merged$sample_id)

# 4. Canonical TME Lineage Annotation
markers_list <- list(
  Epithelial  = c("EPCAM", "KRT18", "KRT8", "KRT19", "ERBB2", "ESR1"),
  T_cells     = c("CD3D", "CD3E", "CD8A", "CD4", "IL7R"),
  NK_cells    = c("NKG7", "GNLY", "KLRD1"),
  B_cells     = c("MS4A1", "CD79A", "CD19"),
  Plasma      = c("MZB1", "JCHAIN", "IGHG1"),
  Myeloid     = c("CD68", "LYZ", "AIF1", "C1QA"),
  Fibroblasts = c("COL1A1", "COL1A2", "DCN", "ACTA2"),
  Endothelial = c("PECAM1", "VWF", "PLVAP")
)
avg_exp <- AverageExpression(merged, features = unlist(markers_list), group.by = "seurat_clusters", assays = "RNA")$RNA
cluster_assign <- sapply(colnames(avg_exp), function(cl) {
  scores <- sapply(markers_list, function(g) mean(avg_exp[intersect(g, rownames(avg_exp)), cl], na.rm = TRUE))
  names(which.max(scores))
})
names(cluster_assign) <- gsub("^g", "", names(cluster_assign))
merged$cell_type <- unname(cluster_assign[as.character(merged$seurat_clusters)])
merged$cell_type <- gsub("_", " ", merged$cell_type)

saveRDS(merged, "data/processed/01_verified_HER2_ER_integrated.rds")

# 5. Table 1: Lineage & Sample Breakdown
t1 <- merged@meta.data |>
  count(cell_type, name = "Total_Cells") |>
  mutate(Percentage = round(Total_Cells / sum(Total_Cells) * 100, 2),
         Median_iLISI_Pre = round(median(merged$iLISI_pre), 2),
         Median_iLISI_Post = round(median(merged$iLISI_post), 2)) |>
  arrange(desc(Total_Cells))
write.csv(t1, "results/tables/main_tables/Table1_TME_Lineage_and_Harmony_Diagnostics.csv", row.names = FALSE)


# 6. Publication Figure 2 (1000 DPI TIFF + PDF)
umap_df <- as.data.frame(Embeddings(merged, "umap"))
colnames(umap_df) <- c("UMAP_1", "UMAP_2")
umap_df$cell_type <- merged$cell_type
umap_df$sample_id <- merged$sample_id

centroids <- umap_df |>
  group_by(cell_type) |>
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), n = n(), .groups = "drop") |>
  mutate(
    label_text = paste0(cell_type, "\n(n = ", format(n, big.mark = ","), ")"),
    nudge_x = case_when(
      cell_type == "Epithelial"  ~ -6.5, cell_type == "NK cells"    ~ -5.5,
      cell_type == "T cells"     ~ -5.5, cell_type == "Myeloid"     ~ -4.5,
      cell_type == "Endothelial" ~  5.2, cell_type == "B cells"     ~  4.8,
      cell_type == "Plasma"      ~  5.5, cell_type == "Fibroblasts" ~  3.5, TRUE ~ 0
    ),
    nudge_y = case_when(
      cell_type == "Epithelial"  ~  2.0, cell_type == "NK cells"    ~  4.5,
      cell_type == "T cells"     ~ -3.8, cell_type == "Myeloid"     ~ -3.2,
      cell_type == "Endothelial" ~ -0.8, cell_type == "B cells"     ~ -3.2,
      cell_type == "Plasma"      ~ -1.2, cell_type == "Fibroblasts" ~  4.5, TRUE ~ 0
    )
  )

pA <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.8) + scale_color_manual(values = pal) +
  geom_label_repel(
    data = centroids, aes(x = UMAP_1, y = UMAP_2, label = label_text, color = cell_type),
    nudge_x = centroids$nudge_x, nudge_y = centroids$nudge_y,
    fill = "white", color = "#0F172A", fontface = "bold", size = 3.5, label.size = 0.45,
    box.padding = 0.35, point.padding = 0.2, min.segment.length = 0,
    arrow = arrow(length = unit(0.018, "npc"), type = "closed"),
    segment.size = 0.65, show.legend = FALSE
  ) +
  xlim(-15, 19) + ylim(-16, 15) +
  labs(title = sprintf("A. Harmony-Integrated TME Atlas (n = %s)", format(ncol(merged), big.mark = ",")), x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13.5),
        axis.title = element_text(face = "bold", size = 11.5), axis.text = element_text(size = 10.5, color = "black"))

# Panel 2B ONLY Updated: 5-tumor faceted silhouette UMAP
samp_counts <- table(umap_df$sample_id)
umap_df$facet_lbl <- paste0(umap_df$sample_id, " (n = ", format(as.numeric(samp_counts[umap_df$sample_id]), big.mark = ","), ")")
bg_df <- umap_df[, c("UMAP_1", "UMAP_2")]
samp_pal <- c("#E41A1C", "#377EB8", "#00A087", "#984EA3", "#D97706")

pB <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(data = bg_df, color = "#E2E8F0", size = 0.08, alpha = 0.5) +
  geom_point(aes(color = facet_lbl), size = 0.18, alpha = 0.75) +
  scale_color_manual(values = samp_pal) +
  facet_wrap(~facet_lbl, ncol = 3) +
  labs(title = "B. Per-Patient Contribution Across Integrated Atlas", x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13.5),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold", size = 9.5, color = "#0F172A"),
        axis.title = element_text(face = "bold", size = 11), axis.text = element_text(size = 9, color = "black"))

# Panel 2C (Unchanged)
lisi_df <- data.frame(
  Stage = factor(rep(c("Pre-Harmony\n(Unintegrated PCA)", "Post-Harmony\n(Batch-Corrected)"), each = ncol(merged)),
                 levels = c("Pre-Harmony\n(Unintegrated PCA)", "Post-Harmony\n(Batch-Corrected)")),
  iLISI = c(merged$iLISI_pre, merged$iLISI_post)
)
w_pval <- wilcox.test(merged$iLISI_post, merged$iLISI_pre)$p.value
p_lbl  <- ifelse(w_pval < 2.2e-16, "Wilcoxon p < 2.2e-16", sprintf("Wilcoxon p = %.2e", w_pval))

pC <- ggplot(lisi_df, aes(x = Stage, y = iLISI, fill = Stage)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#94A3B8", linewidth = 0.5) +
  geom_hline(yintercept = 5.0, linetype = "dotted", color = "#00A087", linewidth = 0.6) +
  geom_violin(trim = TRUE, alpha = 0.35, width = 0.65, color = NA) +
  geom_boxplot(outlier.shape = NA, width = 0.24, color = "black", linewidth = 0.65, alpha = 0.95) +
  scale_fill_manual(values = c("#64748B", "#00A087")) +
  annotate("segment", x = 1, xend = 2, y = 4.65, yend = 4.65, linewidth = 0.6) +
  annotate("segment", x = 1, xend = 1, y = 4.5, yend = 4.65, linewidth = 0.6) +
  annotate("segment", x = 2, xend = 2, y = 4.5, yend = 4.65, linewidth = 0.6) +
  annotate("text", x = 1.5, y = 4.88, label = p_lbl, fontface = "bold", size = 4) +
  annotate("text", x = 1, y = 2.55, label = sprintf("Median = %.2f", median(merged$iLISI_pre)), fontface = "bold", size = 3.8) +
  annotate("text", x = 2, y = 4.15, label = sprintf("Median = %.2f", median(merged$iLISI_post)), fontface = "bold", size = 3.8, color = "#005A4B") +
  ylim(0.8, 5.25) +
  labs(title = "C. Batch-Mixing Diagnostic (Patient iLISI)", y = "Patient iLISI Score (Ideal = 5.0)", x = "") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13.5),
        axis.title = element_text(face = "bold", size = 11.5), axis.text = element_text(face = "bold", size = 10.5, color = "black"))

# Panel 2D (Unchanged)
lineage_order <- c("Epithelial", "T cells", "NK cells", "Fibroblasts", "B cells", "Myeloid", "Endothelial", "Plasma")
merged$cell_type <- factor(merged$cell_type, levels = rev(lineage_order))
markers_19 <- c("EPCAM","KRT18","ERBB2","ESR1","CD3D","CD3E","IL7R","NKG7","GNLY","COL1A1","DCN","MS4A1","CD79A","CD68","LYZ","PECAM1","VWF","MZB1","JCHAIN")

pD <- DotPlot(merged, features = markers_19, group.by = "cell_type", dot.scale = 5.8) +
  scale_color_gradientn(colors = c("#F1F5F9", "#38BDF8", "#1E3A8A", "#0F172A"), name = "Avg Expr") +
  labs(title = "D. Canonical Lineage Marker Expression (19 Markers)", x = "", y = "") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", size = 13.5),
        axis.text.x = element_text(face = "bold.italic", size = 9.5, angle = 45, hjust = 1, color = "black"),
        axis.text.y = element_text(face = "bold", size = 10.5, color = "black"),
        legend.title = element_text(face = "bold", size = 9.5), legend.text = element_text(size = 8.5))

fig2 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.08, 1))
ggsave("results/figures/main_figures/Figure02_TME_Atlas_and_Diagnostics.pdf", fig2, width = 16, height = 12)
ggsave("results/figures/main_figures/Figure02_TME_Atlas_and_Diagnostics.tiff", fig2, width = 16, height = 12, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure02_TME_Atlas_and_Diagnostics.png", fig2, width = 16, height = 12, dpi = 300)

message("=== MODULE 01 COMPLETED SUCCESSFULLY! ===")

