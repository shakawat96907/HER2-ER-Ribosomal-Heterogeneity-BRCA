library(GEOquery)
options(timeout = 3600)

# ১. GSE176078 থেকে আসল HER2+/ER+ স্যাম্পল (CID3586 এবং CID4066) ডাউনলোড
dir.create("data/raw/GSE176078", recursive = TRUE, showWarnings = FALSE)
for (gsm in c("GSM5354513", "GSM5354521")) {
  message("Downloading GSE176078 sample: ", gsm)
  getGEOSuppFiles(gsm, baseDir = "data/raw/GSE176078", makeDirectory = TRUE)
}

# ২. GSE161529 থেকে ৬টি HER2+ স্যাম্পল ডাউনলোড (যাতে আমরা ER+HER2+ স্যাম্পলগুলো বাছাই করতে পারি)
dir.create("data/raw/GSE161529", recursive = TRUE, showWarnings = FALSE)
gse161529_her2 <- c("GSM4909289", "GSM4909290", "GSM4909291", "GSM4909292", "GSM4909293", "GSM4909294")
for (gsm in gse161529_her2) {
  message("Downloading GSE161529 sample: ", gsm)
  getGEOSuppFiles(gsm, baseDir = "data/raw/GSE161529", makeDirectory = TRUE)
}

message("All raw scRNA-seq files downloaded successfully!")