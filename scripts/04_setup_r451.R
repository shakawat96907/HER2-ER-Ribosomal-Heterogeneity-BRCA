options(repos = c(CRAN = "https://r-project.org"))
options(timeout = 3600)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs <- c("Seurat", "dplyr", "tidyr", "ggplot2", "patchwork", "cowplot", "ragg", "RColorBrewer", "pheatmap", "ggpubr", "survival", "survminer", "glmnet", "rms", "timeROC", "meta", "harmony", "remotes", "fields", "parallelDist", "dlm", "MCMCpack", "transport", "data.table")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing binary package: ", p)
    install.packages(p, type = "binary")
  }
}

bioc <- c("GEOquery", "SingleR", "celldex", "clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot", "TCGAbiolinks", "SummarizedExperiment", "GSVA", "AUCell", "RcisTarget", "GENIE3")
for (p in bioc) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing Bioconductor pkg: ", p)
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

if (!requireNamespace("DoubletFinder", quietly = TRUE)) remotes::install_github("chris-mcginnis-ucsf/DoubletFinder", upgrade = "never")
if (!requireNamespace("copykat", quietly = TRUE)) remotes::install_github("navinlabcode/copykat", upgrade = "never")
if (!requireNamespace("CellChat", quietly = TRUE)) remotes::install_github("jinworks/CellChat", upgrade = "never")

message("ALL PACKAGES READY IN R 4.5.1!")