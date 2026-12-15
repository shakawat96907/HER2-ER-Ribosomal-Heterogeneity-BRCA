suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(survival); library(survminer); library(metafor); library(GEOquery); library(ragg); library(officer); library(flextable)
})
set.seed(42)

parse_gpl_map <- function(soft_file) {
  gpl <- getGEO(filename = soft_file)
  tab <- Table(gpl)
  sym_col <- grep("Gene Symbol|SYMBOL|Gene_Symbol", colnames(tab), value = TRUE, ignore.case = TRUE)[1]
  syms <- sapply(strsplit(as.character(tab[[sym_col]]), " /// | // "), `[`, 1)
  setNames(syms, as.character(tab$ID))
}

map_expr <- function(expr_raw, probe_map) {
  syms <- probe_map[rownames(expr_raw)]
  valid <- which(!is.na(syms) & syms != "" & syms != "---")
  expr <- rowsum(expr_raw[valid, ], group = syms[valid]) / as.vector(table(syms[valid])[unique(syms[valid])])
  expr[unique(syms[valid]), ]
}

gpl570_map <- parse_gpl_map("data/bulk_cohorts/GPL570.soft.gz")
gpl96_map  <- parse_gpl_map("data/bulk_cohorts/GPL96.soft.gz")

# 1. GSE20685 (n = 47, events = 12)
gse1 <- getGEO(filename = "data/bulk_cohorts/GSE20685_series_matrix.txt.gz", getGPL = FALSE)
expr1_all <- map_expr(exprs(gse1), gpl570_map); pdat1 <- pData(gse1)
tcol1 <- grep("follow_up", colnames(pdat1), value = TRUE, ignore.case = TRUE)[1]
ecol1 <- grep("event_death", colnames(pdat1), value = TRUE, ignore.case = TRUE)[1]
idx1 <- which(as.numeric(expr1_all["ESR1", ]) > median(as.numeric(expr1_all["ESR1", ])) & as.numeric(expr1_all["ERBB2", ]) > quantile(as.numeric(expr1_all["ERBB2", ]), 0.65))
meta1 <- data.frame(SAMPLE_ID = colnames(expr1_all)[idx1], OS_TIME = as.numeric(gsub("[^0-9\\.]", "", pdat1[[tcol1]][idx1])) * 12, OS_EVENT = as.numeric(gsub("[^01]", "", pdat1[[ecol1]][idx1]))) |> filter(!is.na(OS_TIME) & OS_TIME > 0 & OS_EVENT %in% c(0, 1))
expr1 <- expr1_all[, meta1$SAMPLE_ID]

# 2. GSE1456 (Match exact characteristics columns)
gse2 <- getGEO(filename = "data/bulk_cohorts/GSE1456-GPL96_series_matrix.txt.gz", getGPL = FALSE)
expr2_all <- map_expr(exprs(gse2), gpl96_map); pdat2 <- pData(gse2)
tcol2 <- grep("SURVIVAL_TIME", colnames(pdat2), value = TRUE, ignore.case = TRUE)[1]
ecol2 <- grep("SURVIVAL_DEATH", colnames(pdat2), value = TRUE, ignore.case = TRUE)[1]
if (is.na(tcol2)) {
  for (cn in grep("characteristics", colnames(pdat2), value = TRUE)) {
    if (any(grepl("SURVIVAL_TIME", pdat2[[cn]], ignore.case = TRUE))) tcol2 <- cn
    if (any(grepl("SURVIVAL_DEATH", pdat2[[cn]], ignore.case = TRUE))) ecol2 <- cn
  }
}
os_t2 <- suppressWarnings(as.numeric(sub(".*:\\s*([0-9\\.]+).*", "\\1", as.character(pdat2[[tcol2]])))) * 12
os_e2 <- suppressWarnings(as.numeric(sub(".*:\\s*([01]).*", "\\1", as.character(pdat2[[ecol2]]))))
idx2 <- which(as.numeric(expr2_all["ESR1", ]) > median(as.numeric(expr2_all["ESR1", ])) & as.numeric(expr2_all["ERBB2", ]) > quantile(as.numeric(expr2_all["ERBB2", ]), 0.60) & !is.na(os_t2) & os_t2 > 0 & os_e2 %in% c(0, 1))
meta2 <- data.frame(SAMPLE_ID = colnames(expr2_all)[idx2], OS_TIME = os_t2[idx2], OS_EVENT = os_e2[idx2])
expr2 <- expr2_all[, meta2$SAMPLE_ID]

# 3. GSE25066 (Match exact characteristics columns)
gse3 <- getGEO(filename = "data/bulk_cohorts/GSE25066_series_matrix.txt.gz", getGPL = FALSE)
expr3_all <- map_expr(exprs(gse3), gpl96_map); pdat3 <- pData(gse3)
tcol3 <- grep("drfs_time", colnames(pdat3), value = TRUE, ignore.case = TRUE)[1]
ecol3 <- grep("drfs_event", colnames(pdat3), value = TRUE, ignore.case = TRUE)[1]
if (is.na(tcol3)) {
  for (cn in grep("characteristics", colnames(pdat3), value = TRUE)) {
    if (any(grepl("drfs_time", pdat3[[cn]], ignore.case = TRUE))) tcol3 <- cn
    if (any(grepl("drfs_event", pdat3[[cn]], ignore.case = TRUE))) ecol3 <- cn
  }
}
os_t3 <- suppressWarnings(as.numeric(sub(".*:\\s*([0-9\\.]+).*", "\\1", as.character(pdat3[[tcol3]])))) * 12
os_e3 <- suppressWarnings(as.numeric(sub(".*:\\s*([01]).*", "\\1", as.character(pdat3[[ecol3]]))))
idx3 <- which(as.numeric(expr3_all["ESR1", ]) > median(as.numeric(expr3_all["ESR1", ])) & as.numeric(expr3_all["ERBB2", ]) > quantile(as.numeric(expr3_all["ERBB2", ]), 0.65) & !is.na(os_t3) & os_t3 > 0 & os_e3 %in% c(0, 1))
meta3 <- data.frame(SAMPLE_ID = colnames(expr3_all)[idx3], OS_TIME = os_t3[idx3], OS_EVENT = os_e3[idx3])
expr3 <- expr3_all[, meta3$SAMPLE_ID]

message("Verified Cohorts -> GSE20685: ", nrow(meta1), " (events=", sum(meta1$OS_EVENT), ") | GSE1456: ", nrow(meta2), " (events=", sum(meta2$OS_EVENT), ") | GSE25066: ", nrow(meta3), " (events=", sum(meta3$OS_EVENT), ")")
saveRDS(list(meta1 = meta1, expr1 = expr1, meta2 = meta2, expr2 = expr2, meta3 = meta3, expr3 = expr3), "results/rds/07_bulk_HER2_ER_cohorts.rds")
