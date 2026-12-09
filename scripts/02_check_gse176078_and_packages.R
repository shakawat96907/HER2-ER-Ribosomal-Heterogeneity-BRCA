# ১. GSE176078 মেটাডেটা প্রিন্ট করা
m1 <- read.csv("results/GSE176078_metadata.csv")
cols <- c("geo_accession", "title", grep("characteristics", colnames(m1), value=TRUE)[1:3])
print(m1[, cols])

# ২. কোর প্যাকেজ চেক ও ইনস্টল (8GB RAM অপ্টিমাইজড)
options(repos = c(CRAN = "https://r-project.org"))
options(timeout = 1200)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

cran_pkgs <- c("Seurat", "dplyr", "tidyr", "ggplot2", "patchwork", "cowplot", "ragg", "RColorBrewer", "pheatmap", "ggpubr", "survival", "survminer", "glmnet", "rms", "timeROC", "meta", "harmony", "remotes")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing: ", p)
    install.packages(p, dependencies = TRUE)
  }
}

bioc_pkgs <- c("SingleR", "celldex", "clusterProfiler", "org.Hs.eg.db", "ReactomePA", "enrichplot", "TCGAbiolinks", "SummarizedExperiment", "GSVA", "AUCell", "RcisTarget", "GENIE3")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing Bioconductor pkg: ", p)
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
}

message("Step 02 complete! All core packages ready.")