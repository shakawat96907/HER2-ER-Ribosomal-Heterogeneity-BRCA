suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(harmony); library(DoubletFinder); library(GEOquery); library(Matrix); library(data.table); library(ragg)
})
set.seed(42); options(timeout = 3600); options(future.globals.maxSize = 4000 * 1024^2)
dir.create("results/rds", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

message("=== 1. Extracting GSE176078 & fetching GSE161529 features ===")
for (tf in list.files("data/raw/GSE176078", pattern = "\\.tar\\.gz$", recursive = TRUE, full.names = TRUE)) untar(tf, exdir = dirname(tf))
feat_161529 <- list.files("data/raw/GSE161529", pattern = "features|genes", recursive = TRUE, full.names = TRUE)
if (length(feat_161529) == 0) {
  getGEOSuppFiles("GSE161529", baseDir = "data/raw", makeDirectory = TRUE, filter_regex = "features|genes")
  feat_161529 <- list.files("data/raw/GSE161529", pattern = "features|genes", recursive = TRUE, full.names = TRUE)
}
shared_features_file <- feat_161529[1]

load_10x_sample <- function(sample_dir, sample_id, dataset_name, shared_feat = NULL) {
  files <- list.files(sample_dir, recursive = TRUE, full.names = TRUE)
  mtx <- files[grepl("matrix.*\\.mtx", basename(files))][1]
  bc  <- files[grepl("barcodes.*\\.tsv", basename(files))][1]
  ft  <- files[grepl("features.*\\.tsv|genes.*\\.tsv", basename(files))][1]
  if (is.na(ft) && !is.null(shared_feat)) ft <- shared_feat
  feat_col <- ifelse(ncol(fread(ft, nrows = 5, header = FALSE)) >= 2, 2, 1)
  mat <- ReadMtx(mtx = mtx, cells = bc, features = ft, feature.column = feat_col)
  obj <- CreateSeuratObject(counts = mat, project = sample_id, min.cells = 3, min.features = 200)
  obj$sample_id <- sample_id; obj$dataset <- dataset_name
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
  return(obj)
}

seu_list <- list()
for (d in list.dirs("data/raw/GSE176078", recursive = FALSE)) {
  sid <- basename(d); message("Loading ", sid); seu_list[[sid]] <- load_10x_sample(d, sid, "GSE176078")
}

screen_summary <- data.frame()
for (d in list.dirs("data/raw/GSE161529", recursive = FALSE)) {
  sid <- basename(d); message("Screening ", sid)
  obj <- load_10x_sample(d, sid, "GSE161529", shared_feat = shared_features_file)
  obj <- subset(obj, subset = nFeature_RNA > 200 & nCount_RNA > 500 & percent.mt < 20)
  obj <- NormalizeData(obj, verbose = FALSE)
  epcam <- if ("EPCAM" %in% rownames(obj)) FetchData(obj, vars = "EPCAM")[,1] else rep(0, ncol(obj))
  krt18 <- if ("KRT18" %in% rownames(obj)) FetchData(obj, vars = "KRT18")[,1] else rep(0, ncol(obj))
  epi <- which(epcam > 0 | krt18 > 0)
  esr1_p <- if (length(epi) > 10 && "ESR1" %in% rownames(obj)) mean(FetchData(obj, vars = "ESR1")[epi, 1] > 0) * 100 else 0
  erbb2_p <- if (length(epi) > 10 && "ERBB2" %in% rownames(obj)) mean(FetchData(obj, vars = "ERBB2")[epi, 1] > 0) * 100 else 0
  st <- ifelse(esr1_p >= 5 & erbb2_p >= 10, "Included (HER2+/ER+)", "Excluded (HER2+/ER-low)")
  screen_summary <- rbind(screen_summary, data.frame(Sample = sid, Total_Cells = ncol(obj), Epi_Cells = length(epi), ESR1_Pos_Pct = round(esr1_p, 2), ERBB2_Pos_Pct = round(erbb2_p, 2), Status = st))
  if (esr1_p >= 5 & erbb2_p >= 10) { seu_list[[sid]] <- obj } else { rm(obj); gc() }
}
write.csv(screen_summary, "results/tables/TableS1_GSE161529_ER_HER2_Screening.csv", row.names = FALSE)
print(screen_summary)
clean_list <- list()
for (sid in names(seu_list)) {
  obj <- subset(seu_list[[sid]], subset = nFeature_RNA > 200 & nFeature_RNA < 7500 & nCount_RNA > 500 & percent.mt < 20)
  obj <- NormalizeData(obj, verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |> ScaleData(verbose = FALSE) |> RunPCA(npcs = 20, verbose = FALSE) |> RunUMAP(dims = 1:15, verbose = FALSE)
  nExp <- round(0.06 * ncol(obj))
  if (nExp >= 5 && ncol(obj) > 100) {
    obj <- doubletFinder(obj, PCs = 1:15, pN = 0.25, pK = 0.09, nExp = nExp, reuse.pANN = NULL, sct = FALSE)
    df_col <- grep("^DF\\.classifications", colnames(obj@meta.data), value = TRUE)[1]
    obj <- subset(obj, cells = rownames(obj@meta.data)[obj@meta.data[[df_col]] == "Singlet"])
  }
  clean_list[[sid]] <- obj; message("Retained singlets in ", sid, ": ", ncol(obj)); gc()
}
rm(seu_list); gc()

merged <- merge(clean_list[[1]], y = clean_list[-1], add.cell.ids = names(clean_list), project = "HER2_ER_BRCA")
rm(clean_list); gc()
merged <- JoinLayers(merged) |> NormalizeData(verbose = FALSE) |> FindVariableFeatures(nfeatures = 2500, verbose = FALSE) |> ScaleData(vars.to.regress = "percent.mt", verbose = FALSE) |> RunPCA(npcs = 30, verbose = FALSE)
merged <- RunHarmony(merged, group.by.vars = "sample_id", plot_convergence = FALSE) |> RunUMAP(reduction = "harmony", dims = 1:25, verbose = FALSE) |> FindNeighbors(reduction = "harmony", dims = 1:25, verbose = FALSE) |> FindClusters(resolution = 0.6, verbose = FALSE)

markers_list <- list(Epithelial = c("EPCAM","KRT8","KRT18","KRT19","ERBB2","ESR1"), T_NK_Cells = c("CD3D","CD3E","CD8A","CD4","IL7R","NKG7"), B_Plasma = c("CD79A","MS4A1","MZB1","JCHAIN","IGHG1"), Myeloid = c("CD68","LYZ","AIF1","C1QA","FCGR3A"), Fibroblasts = c("COL1A1","COL1A2","DCN","ACTA2","FAP"), Endothelial = c("PECAM1","VWF","PLVAP","CLDN5"))
avg_exp <- AverageExpression(merged, features = unlist(markers_list), group.by = "seurat_clusters", layer = "data")$RNA
cluster_anno <- sapply(colnames(avg_exp), function(cl) names(which.max(sapply(markers_list, function(g) { vg <- intersect(g, rownames(avg_exp)); if(length(vg)==0) 0 else mean(avg_exp[vg, cl]) }))))
names(cluster_anno) <- gsub("^g", "", names(cluster_anno))
merged$CellType <- factor(unname(cluster_anno[as.character(merged$seurat_clusters)]), levels = names(markers_list))
saveRDS(merged, "results/rds/01_integrated_HER2_ER_seurat.rds")

comp_tab <- as.data.frame.matrix(table(merged$sample_id, merged$CellType)); comp_tab$Total_Cells <- rowSums(comp_tab)
write.csv(comp_tab, "results/tables/Table1_HER2_ER_Cohort_CellCounts.csv"); print(comp_tab)

pal_cells <- c(Epithelial="#E64B35", T_NK_Cells="#4DBBD5", Myeloid="#00A087", B_Plasma="#3C5488", Fibroblasts="#F39B7F", Endothelial="#8491B4")
df_qc <- merged@meta.data |> group_by(sample_id, dataset) |> summarise(Cells = n(), .groups = "drop")
pA <- ggplot(df_qc, aes(x = reorder(sample_id, Cells), y = Cells, fill = dataset)) + geom_col(width = 0.7, color = "black", linewidth = 0.3) + geom_text(aes(label = Cells), hjust = -0.15, size = 3.2, fontface = "bold") + coord_flip() + scale_fill_manual(values = c(GSE176078="#3C5488", GSE161529="#00A087"), name = "Cohort") + scale_y_continuous(expand = expansion(mult = c(0, 0.18))) + labs(title = "A. High-Quality Singlets per HER2+/ER+ Tumor", x = NULL, y = "Number of Singlets") + theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 11), legend.position = "top")
pB <- DimPlot(merged, reduction = "umap", group.by = "CellType", cols = pal_cells, pt.size = 0.25) + labs(title = paste0("B. Integrated HER2+/ER+ TME (n = ", ncol(merged), " cells)"), x = "UMAP 1", y = "UMAP 2") + theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 11), legend.title = element_blank())
pC <- DotPlot(merged, features = intersect(c("EPCAM","KRT18","ERBB2","ESR1","CD3D","NKG7","CD68","LYZ","CD79A","MZB1","COL1A1","DCN","PECAM1","VWF"), rownames(merged)), group.by = "CellType", cols = c("#F0F0F0", "#B2182B"), dot.scale = 5.5) + RotatedAxis() + labs(title = "C. Canonical Lineage & Receptor Markers", x = NULL, y = NULL) + theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 11), axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 9.5))
df_prop <- merged@meta.data |> count(sample_id, CellType) |> group_by(sample_id) |> mutate(Pct = n / sum(n) * 100)
pD <- ggplot(df_prop, aes(x = sample_id, y = Pct, fill = CellType)) + geom_col(width = 0.72, color = "white", linewidth = 0.2) + scale_fill_manual(values = pal_cells) + labs(title = "D. Cellular Composition Across HER2+/ER+ Patients", x = NULL, y = "Proportion (%)") + theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold", size = 11), axis.text.x = element_text(angle = 35, hjust = 1, size = 9), legend.position = "none")

fig2 <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.05, 1))
agg_tiff("results/figures/Figure2_scRNA_Landscape.tiff", width = 13, height = 10, units = "in", res = 1000, compression = "lzw"); print(fig2); dev.off()
ggsave("results/figures/Figure2_scRNA_Landscape_Preview.pdf", plot = fig2, width = 13, height = 10)
message("=== STEP 1 COMPLETED! ===")