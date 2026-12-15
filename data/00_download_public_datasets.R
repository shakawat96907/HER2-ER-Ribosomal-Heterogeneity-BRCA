# Reproducible Data Retrieval Script from NCBI GEO
library(GEOquery)
options(timeout = 1200)

dir.create("data/raw_geo", recursive = TRUE, showWarnings = FALSE)
accessions <- c("GSE176078", "GSE161529", "GSE180286", "GSE20685", "GSE1456", "GSE25066")

for (acc in accessions) {
  message("Retrieving supplementary/matrix files for: ", acc)
  tryCatch(getGEOSuppFiles(acc, baseDir = "data/raw_geo"), error = function(e) message("Check matrix for ", acc))
}
