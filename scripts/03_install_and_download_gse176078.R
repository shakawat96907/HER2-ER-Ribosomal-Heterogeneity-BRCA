# ১. সঠিক CRAN মিরর সেট করে বাকি প্যাকেজ ইনস্টল করা
options(repos = c(CRAN = "https://r-project.org"))
options(timeout = 1800)

missing_cran <- c("ggpubr", "survminer", "glmnet", "rms", "timeROC", "meta", "ggraph", "jsonvalidate")
for (p in missing_cran) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("Installing CRAN package: ", p)
    install.packages(p, dependencies = TRUE)
  }
}

# GitHub থেকে RcisTarget, DoubletFinder, CopyKAT, CellChat ইনস্টল
if (!requireNamespace("RcisTarget", quietly = TRUE)) remotes::install_github("aertslab/RcisTarget", upgrade = "never")
if (!requireNamespace("DoubletFinder", quietly = TRUE)) remotes::install_github("chris-mcginnis-ucsf/DoubletFinder", upgrade = "never")
if (!requireNamespace("copykat", quietly = TRUE)) remotes::install_github("navinlabcode/copykat", upgrade = "never")
if (!requireNamespace("CellChat", quietly = TRUE)) remotes::install_github("jinworks/CellChat", upgrade = "never")

# ২. GSE176078 থেকে আসল HER2+/ER+ স্যাম্পল (GSM5354513 এবং GSM5354521) ডাউনলোড করা
library(GEOquery)
dir.create("data/raw/GSE176078", recursive = TRUE, showWarnings = FALSE)

target_gsms <- c("GSM5354513", "GSM5354521") # CID3586 এবং CID4066
for (gsm in target_gsms) {
  message("Downloading supplementary files for: ", gsm)
  getGEOSuppFiles(gsm, baseDir = "data/raw/GSE176078", makeDirectory = TRUE)
}

message("Step 03 complete! Packages installed and GSE176078 HER2+/ER+ raw files downloaded.")