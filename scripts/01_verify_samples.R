if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="https://r-project.org")
if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery", update=FALSE, ask=FALSE)

library(GEOquery)

message("--- Checking GSE176078 Metadata ---")
gse176078 <- getGEO("GSE176078", GSEMatrix = TRUE)
meta1 <- pData(phenoData(gse176078[[1]]))
print(meta1[, c("geo_accession", "title", grep("characteristics", colnames(meta1), value=TRUE)[1:3])])

message("--- Checking GSE161529 Metadata (HER2+ samples) ---")
gse161529 <- getGEO("GSE161529", GSEMatrix = TRUE)
meta2 <- pData(phenoData(gse161529[[1]]))
her2_idx <- grep("HER2", meta2$title, ignore.case = TRUE)
print(meta2[her2_idx, c("geo_accession", "title", grep("characteristics", colnames(meta2), value=TRUE)[1:3])])

write.csv(meta1, "results/GSE176078_metadata.csv")
write.csv(meta2[her2_idx, ], "results/GSE161529_HER2_metadata.csv")
message("Metadata saved successfully to results/ folder!")