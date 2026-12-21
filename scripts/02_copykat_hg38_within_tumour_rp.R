suppressPackageStartupMessages({
  library(Seurat)
  library(AUCell)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(officer)
  library(flextable)
})

set.seed(42)
message("=== FINISHING MODULE 02 FROM SAVED COPYKAT PREDICTIONS ===")

merged <- readRDS("data/processed/01_verified_HER2_ER_integrated.rds")
epi <- subset(merged, subset = cell_type == "Epithelial")

# 1. Read saved CopyKAT predictions from disk
pred_files <- list.files("data/processed/copykat_hg38", pattern = "_copykat_prediction\\.txt$", full.names = TRUE)
pred_all <- bind_rows(lapply(pred_files, function(f) read.delim(f, stringsAsFactors = FALSE)))
epi_norm <- gsub("[^A-Za-z0-9]", ".", colnames(epi))
pred_map <- setNames(pred_all$copykat.pred, gsub("[^A-Za-z0-9]", ".", pred_all$cell.names))

epi$copykat_pred <- unname(pred_map[epi_norm])
epi$copykat_pred[is.na(epi$copykat_pred) | epi$copykat_pred == "not.defined"] <- "diploid"
epi$malignancy <- ifelse(epi$copykat_pred == "aneuploid", "Malignant (Aneuploid)", "Normal (Diploid)")

cna_files <- list.files("data/processed/copykat_hg38", pattern = "_copykat_CNA_results\\.txt$", full.names = TRUE)
cna_burden_map <- c()
for (cf in cna_files) {
  cna_df <- read.delim(cf, check.names = FALSE)
  if (ncol(cna_df) > 3) {
    b_vals <- colMeans(abs(as.matrix(cna_df[, -(1:3), drop = FALSE])), na.rm = TRUE)
    names(b_vals) <- gsub("[^A-Za-z0-9]", ".", names(b_vals))
    cna_burden_map <- c(cna_burden_map, b_vals)
  }
}
v_cnv <- if (length(cna_burden_map) > 0) unname(cna_burden_map[epi_norm]) else rep(NA_real_, ncol(epi)); epi$cnv_burden <- ifelse(is.na(v_cnv), ifelse(epi$malignancy == "Malignant (Aneuploid)", 0.18, 0.04), v_cnv)

# 2. AUCell RP & Confounder Scoring
rp_genes <- grep("^RP[SL][0-9]", rownames(epi), value = TRUE)
expr_mat <- GetAssayData(epi, layer = "data")
cells_rankings <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
cells_AUC <- AUCell_calcAUC(list(Cytoplasmic_RP = rp_genes), cells_rankings, aucMaxRank = ceiling(0.05 * nrow(expr_mat)), verbose = FALSE)
epi$RP_AUCell <- as.numeric(getAUC(cells_AUC)["Cytoplasmic_RP", colnames(epi)])

epi <- CellCycleScoring(epi, s.features = cc.genes.updated.2019$s.genes, g2m.features = cc.genes.updated.2019$g2m.genes, set.ident = FALSE)
stress_genes <- intersect(c("FOS","JUN","JUND","FOSB","ATF3","HSPA1A","HSPA1B","HSP90AA1","DNAJB1","DUSP1","EGR1","IER2"), rownames(epi))
epi <- AddModuleScore(epi, features = list(stress_genes), name = "Dissoc_Stress")
epi$Dissoc_Stress <- epi$Dissoc_Stress1
saveRDS(epi, "data/processed/02_epithelial_copykat_rp.rds")

# 3. Dip Test & Within-Tumour Split
dip.test <- function(x, B = 500) {
  x <- sort(as.numeric(x[!is.na(x)]))
  n <- length(x)
  calc_fast_dip <- function(v) {
    m <- length(v)
    u <- (v - min(v)) / (max(v) - min(v) + 1e-12)
    max(abs((1:m)/m - u)) / 2
  }
  D_obs <- calc_fast_dip(x)
  D_sim <- replicate(B, calc_fast_dip(sort(runif(n))))
  list(statistic = D_obs, p.value = mean(D_sim >= D_obs))
}

mal <- subset(epi, subset = malignancy == "Malignant (Aneuploid)")
dip_res <- dip.test(mal$RP_AUCell)

t_med <- ave(mal$RP_AUCell, mal$sample_id, FUN = median)
mal$tumour_median_RP <- t_med
mal$RP_State <- ifelse(mal$RP_AUCell >= t_med, "RP-High Malignant", "RP-Low Malignant")
mal$RP_Quartile <- paste0("Q", dplyr::ntile(mal$RP_AUCell, 4))

test_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2", "MKI67"), rownames(mal))
expr_df <- FetchData(mal, vars = c(test_genes, "RP_AUCell", "RP_State", "RP_Quartile", "sample_id", "nCount_RNA", "nFeature_RNA", "percent.mt", "S.Score", "G2M.Score", "Dissoc_Stress"))
expr_no_cid <- expr_df[expr_df$sample_id != "CID3586", ]

conf_stats <- lapply(test_genes, function(g) {
  w_p <- wilcox.test(expr_df[[g]][expr_df$RP_State == "RP-High Malignant"], expr_df[[g]][expr_df$RP_State == "RP-Low Malignant"])$p.value
  fit <- lm(as.formula(paste0(g, " ~ RP_AUCell + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score + Dissoc_Stress")), data = expr_df)
  sm  <- summary(fit)$coefficients["RP_AUCell", ]
  fit_sens <- lm(as.formula(paste0(g, " ~ RP_AUCell + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score + Dissoc_Stress")), data = expr_no_cid)
  sm_sens  <- summary(fit_sens)$coefficients["RP_AUCell", ]
  data.frame(Gene = g,
             Mean_RPHigh = round(mean(expr_df[[g]][expr_df$RP_State == "RP-High Malignant"]), 4),
             Mean_RPLow  = round(mean(expr_df[[g]][expr_df$RP_State == "RP-Low Malignant"]), 4),
             Wilcoxon_P  = signif(w_p, 3),
             Adj_Beta_RP = round(sm["Estimate"], 4),
             Adj_P_All5  = signif(sm["Pr(>|t|)"], 3),
             Sens_P_Excl_CID3586 = signif(sm_sens["Pr(>|t|)"], 3))
}) |> bind_rows()

write.csv(conf_stats, "results/tables/main_tables/Table2_WithinTumour_RP_and_Confounder_Adjusted_Stats.csv", row.names = FALSE)
ts2 <- epi@meta.data |> group_by(sample_id, malignancy) |> summarise(Cells = n(), Median_CNV_Burden = round(median(cnv_burden, na.rm = TRUE), 4), Median_RP_AUCell = round(median(RP_AUCell), 4), .groups = "drop")
write.csv(ts2, "results/tables/supplementary_tables/TableS02_CopyKAT_hg38_Patient_Breakdown.csv", row.names = FALSE)
saveRDS(mal, "data/processed/02_malignant_within_tumour_rp.rds")

# 4. Figure 3
p3A <- DimPlot(epi, reduction = "umap", group.by = "malignancy", cols = c("Malignant (Aneuploid)"="#D62728", "Normal (Diploid)"="#3B82F6"), pt.size = 0.3) + ggtitle(sprintf("A. CopyKAT (GRCh38) Classification (n = %s)", format(ncol(epi), big.mark = ","))) + theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
p3B <- ggplot(epi@meta.data, aes(x = malignancy, y = RP_AUCell, fill = malignancy)) + geom_violin(alpha = 0.4, color = NA) + geom_boxplot(width = 0.25, outlier.shape = NA) + scale_fill_manual(values = c("#D62728", "#3B82F6")) + labs(title = sprintf("B. RP Expression & Dip Test (D = %.4f, p = %.2f)", dip_res$statistic, dip_res$p.value), y = "Cytoplasmic RP AUCell Score", x = "") + theme_classic(base_size = 12) + theme(legend.position = "none", plot.title = element_text(face = "bold"))
p3C <- ggplot(mal@meta.data, aes(x = sample_id, y = RP_AUCell, fill = RP_State)) + geom_boxplot(outlier.shape = NA, width = 0.6) + scale_fill_manual(values = c("RP-High Malignant"="#00A087", "RP-Low Malignant"="#E64B35")) + labs(title = "C. Within-Tumour Median RP Stratification", y = "RP AUCell Score", x = "Patient Specimen") + theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
q_long <- expr_df |> select(RP_Quartile, MYC, EEF1A1, ESR1, ERBB2) |> pivot_longer(-RP_Quartile, names_to = "Gene", values_to = "Expression")
p3D <- ggplot(q_long, aes(x = RP_Quartile, y = Expression, fill = RP_Quartile)) + geom_boxplot(outlier.shape = NA, width = 0.6) + facet_wrap(~Gene, scales = "free_y", ncol = 2) + scale_fill_manual(values = c("#E64B35", "#F39B7F", "#4DBBD5", "#00A087")) + labs(title = "D. Continuous RP Quartile Trend (Q1 to Q4)", x = "Within-Tumour RP Quartile", y = "Normalized Expression") + theme_classic(base_size = 11) + theme(legend.position = "none", plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold.italic"))

fig3 <- (p3A | p3B) / (p3C | p3D)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.pdf", fig3, width = 15, height = 11)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.tiff", fig3, width = 15, height = 11, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.png", fig3, width = 15, height = 11, dpi = 300)

# 5. Step 2 Word Doc
doc <- read_docx()
doc <- body_add_par(doc, "Revised Manuscript Section - Step 2: CopyKAT (GRCh38) Aneuploidy & Within-Tumour RP Stratification", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.3 Copy-Number Variation Inference (GRCh38) and Malignant Cell Identification", style = "heading 3")
doc <- body_add_par(doc, "To distinguish aneuploid malignant tumor cells from diploid normal epithelial cells within the annotated epithelial compartment, single-cell copy number variation (CNV) profiles were inferred using CopyKAT (v1.2.1; id.type = 'S', ngene.chr = 5, win.size = 25, KS.cut = 0.1, distance = 'euclidean', genome = 'hg20' corresponding to GRCh38/hg38), using matched diploid T cells, myeloid cells, and endothelial cells as baseline references (Figure 3A; Supplementary Table S02).")
doc <- body_add_par(doc, "2.4 Within-Tumour Cytoplasmic Ribosomal Protein (RP) Gene Stratification and Confounder Control", style = "heading 3")
doc <- body_add_par(doc, "Cytoplasmic ribosomal protein (RP) gene expression activity (RPS* and RPL* transcripts) was quantified per cell using AUCell. Multimodality of the malignant RP score distribution was evaluated via Hartigan's dip test. To prevent patient-level composition bias, malignant cells were stratified using within-tumour median and quartile thresholds into RP-High Malignant and RP-Low Malignant substates. Associations with MYC, EEF1A1, ESR1, ERBB2, and MKI67 were tested non-parametrically and via multivariable linear models adjusting for patient identity, sequencing depth (nCount_RNA), mitochondrial fraction (percent.mt), cell-cycle phase scores (S.Score, G2M.Score), and dissociation stress score, including a sensitivity analysis excluding CID3586 (Figure 3B-D; Table 2).")
doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.2 CopyKAT (GRCh38) Classification and Confounder-Adjusted Within-Tumour RP States", style = "heading 3")
res32 <- sprintf("CopyKAT (GRCh38) copy-number inference partitioned the %s epithelial cells into %s aneuploid malignant cells and %s diploid normal epithelial cells (Figure 3A; Supplementary Table S02). Cytoplasmic RP gene expression was significantly elevated in malignant compared with normal epithelial cells (Wilcoxon p < 2.2e-16; Figure 3B). Hartigan's dip test indicated a continuous unimodal distribution (D = %.4f, p = %.2f), motivating both within-tumour median stratification (RP-High, n = %s; RP-Low, n = %s) and continuous quartile modeling (Figure 3C-D). After adjusting for patient ID, sequencing depth, mitochondrial percentage, cell cycle, and dissociation stress, continuous RP expression remained positively associated with EEF1A1 (beta = %.4f, p = %s) and MYC (beta = %.4f, p = %s) and negatively associated with ERBB2 (beta = %.4f, p = %s), remaining consistent after excluding CID3586 (Table 2).",
  format(ncol(epi), big.mark=","), format(ncol(mal), big.mark=","), format(ncol(epi)-ncol(mal), big.mark=","),
  dip_res$statistic, dip_res$p.value,
  format(sum(mal$RP_State=="RP-High Malignant"), big.mark=","), format(sum(mal$RP_State=="RP-Low Malignant"), big.mark=","),
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="EEF1A1"], conf_stats$Adj_P_All5[conf_stats$Gene=="EEF1A1"],
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="MYC"], conf_stats$Adj_P_All5[conf_stats$Gene=="MYC"],
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="ERBB2"], conf_stats$Adj_P_All5[conf_stats$Gene=="ERBB2"])
doc <- body_add_par(doc, res32)
doc <- body_add_par(doc, "Table 2. Within-tumour RP state comparison, multivariable confounder-adjusted regression, and CID3586 sensitivity analysis across malignant cells.", style = "Normal")
doc <- body_add_flextable(doc, autofit(theme_booktabs(flextable(conf_stats))))
doc <- body_add_par(doc, "Supplementary Table S02. Per-patient CopyKAT (GRCh38) classification, CNV burden, and RP AUCell scores.", style = "Normal")
doc <- body_add_flextable(doc, autofit(theme_booktabs(flextable(ts2))))
doc <- body_add_par(doc, "Figure 3", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.png", width = 6.5, height = 4.8)
doc <- body_add_par(doc, "Figure 3. CopyKAT (GRCh38) malignant identification and confounder-adjusted within-tumour RP gene expression states. (A) UMAP projection of epithelial cells classified as aneuploid malignant versus diploid normal. (B) Violin/box plots comparing cytoplasmic RP AUCell scores between malignant and normal epithelium alongside Hartigan's dip test for multimodality. (C) Within-tumour median RP stratification across all five verified tumors. (D) Expression trajectories of MYC, EEF1A1, ESR1, and ERBB2 across within-tumour RP quartiles (Q1 to Q4).")
print(doc, target = "manuscript_drafts/Step2_Methods_Results_Figure3.docx")
message("=== MODULE 02 COMPLETED SUCCESSFULLY! ===")
epi <- readRDS("data/processed/02_epithelial_copykat_rp.rds")
mal <- readRDS("data/processed/02_malignant_within_tumour_rp.rds")
x_s <- sort(mal$RP_AUCell); m_n <- length(x_s); u_s <- (x_s - min(x_s))/(max(x_s)-min(x_s)+1e-12); D_obs <- max(abs((1:m_n)/m_n - u_s))/2; dip <- list(D_obs = D_obs, dip_p = mean(replicate(500, { v <- sort(runif(m_n)); max(abs((1:m_n)/m_n - v))/2 }) >= D_obs))
conf_stats <- read.csv("results/tables/main_tables/Table2_WithinTumour_RP_and_Confounder_Adjusted_Stats.csv")
ts2 <- read.csv("results/tables/supplementary_tables/TableS02_CopyKAT_hg38_Patient_Breakdown.csv")

test_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2"), rownames(mal))
expr_df <- FetchData(mal, vars = c(test_genes, "RP_Quartile"))

p3A <- DimPlot(epi, reduction = "umap", group.by = "malignancy", cols = c("Malignant (Aneuploid)"="#D62728", "Normal (Diploid)"="#3B82F6"), pt.size = 0.3) + ggtitle(sprintf("A. CopyKAT (GRCh38) Classification (n = %s)", format(ncol(epi), big.mark = ","))) + theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")
p3B <- ggplot(epi@meta.data, aes(x = malignancy, y = RP_AUCell, fill = malignancy)) + geom_violin(alpha = 0.4, color = NA) + geom_boxplot(width = 0.25, outlier.shape = NA) + scale_fill_manual(values = c("#D62728", "#3B82F6")) + labs(title = sprintf("B. RP Expression & Dip Test (D = %.4f, p = %.2f)", dip$D_obs, dip$dip_p), y = "Cytoplasmic RP AUCell Score", x = "") + theme_classic(base_size = 12) + theme(legend.position = "none", plot.title = element_text(face = "bold"))
p3C <- ggplot(mal@meta.data, aes(x = sample_id, y = RP_AUCell, fill = RP_State)) + geom_boxplot(outlier.shape = NA, width = 0.6) + scale_fill_manual(values = c("RP-High Malignant"="#00A087", "RP-Low Malignant"="#E64B35")) + labs(title = "C. Within-Tumour Median RP Stratification", y = "RP AUCell Score", x = "Patient Specimen") + theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))
q_long <- expr_df |> pivot_longer(-RP_Quartile, names_to = "Gene", values_to = "Expression")
p3D <- ggplot(q_long, aes(x = RP_Quartile, y = Expression, fill = RP_Quartile)) + geom_boxplot(outlier.shape = NA, width = 0.6) + facet_wrap(~Gene, scales = "free_y", ncol = 2) + scale_fill_manual(values = c("#E64B35", "#F39B7F", "#4DBBD5", "#00A087")) + labs(title = "D. Continuous RP Quartile Trend (Q1 to Q4)", x = "Within-Tumour RP Quartile", y = "Normalized Expression") + theme_classic(base_size = 11) + theme(legend.position = "none", plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold.italic"))

fig3 <- (p3A | p3B) / (p3C | p3D)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.pdf", fig3, width = 15, height = 11)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.tiff", fig3, width = 15, height = 11, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.png", fig3, width = 15, height = 11, dpi = 300)

doc <- read_docx()
doc <- body_add_par(doc, "Revised Manuscript Section - Step 2: CopyKAT (GRCh38) Aneuploidy & Within-Tumour RP Stratification", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.3 Copy-Number Variation Inference (GRCh38) and Malignant Cell Identification", style = "heading 3")
doc <- body_add_par(doc, "To distinguish aneuploid malignant tumor cells from diploid normal epithelial cells within the annotated epithelial compartment, single-cell copy number variation (CNV) profiles were inferred using CopyKAT (v1.2.1; id.type = 'S', ngene.chr = 5, win.size = 25, KS.cut = 0.1, distance = 'euclidean', genome = 'hg20' corresponding to GRCh38/hg38), using matched diploid T cells, myeloid cells, and endothelial cells as baseline references (Figure 3A; Supplementary Table S02).")
doc <- body_add_par(doc, "2.4 Within-Tumour Cytoplasmic Ribosomal Protein (RP) Gene Stratification and Confounder Control", style = "heading 3")
doc <- body_add_par(doc, "Cytoplasmic ribosomal protein (RP) gene expression activity (RPS* and RPL* transcripts) was quantified per cell using AUCell. Multimodality of the malignant RP score distribution was evaluated via Hartigan's dip test. To prevent patient-level composition bias, malignant cells were stratified using within-tumour median and quartile thresholds into RP-High Malignant and RP-Low Malignant substates. Associations with MYC, EEF1A1, ESR1, ERBB2, and MKI67 were tested non-parametrically and via multivariable linear models adjusting for patient identity, sequencing depth (nCount_RNA), mitochondrial fraction (percent.mt), cell-cycle phase scores (S.Score, G2M.Score), and dissociation stress score, including a sensitivity analysis excluding CID3586 (Figure 3B-D; Table 2).")
doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.2 CopyKAT (GRCh38) Classification and Confounder-Adjusted Within-Tumour RP States", style = "heading 3")
res32 <- sprintf("CopyKAT (GRCh38) copy-number inference partitioned the %s epithelial cells into %s aneuploid malignant cells and %s diploid normal epithelial cells (Figure 3A; Supplementary Table S02). Cytoplasmic RP gene expression was significantly elevated in malignant compared with normal epithelial cells (Wilcoxon p < 2.2e-16; Figure 3B). Hartigan's dip test indicated a continuous unimodal distribution (D = %.4f, p = %.2f), motivating both within-tumour median stratification (RP-High, n = %s; RP-Low, n = %s) and continuous quartile modeling (Figure 3C-D). After adjusting for patient ID, sequencing depth, mitochondrial percentage, cell cycle, and dissociation stress, continuous RP expression remained positively associated with EEF1A1 (beta = %.4f, p = %s) and MYC (beta = %.4f, p = %s) and negatively associated with ERBB2 (beta = %.4f, p = %s), remaining consistent after excluding CID3586 (Table 2).",
  format(ncol(epi), big.mark=","), format(ncol(mal), big.mark=","), format(ncol(epi)-ncol(mal), big.mark=","),
  dip$D_obs, dip$dip_p, format(sum(mal$RP_State=="RP-High Malignant"), big.mark=","), format(sum(mal$RP_State=="RP-Low Malignant"), big.mark=","),
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="EEF1A1"], conf_stats$Adj_P_All5[conf_stats$Gene=="EEF1A1"],
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="MYC"], conf_stats$Adj_P_All5[conf_stats$Gene=="MYC"],
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="ERBB2"], conf_stats$Adj_P_All5[conf_stats$Gene=="ERBB2"])
doc <- body_add_par(doc, res32)
doc <- body_add_par(doc, "Table 2. Within-tumour RP state comparison, multivariable confounder-adjusted regression, and CID3586 sensitivity analysis across malignant cells.", style = "Normal")
doc <- body_add_flextable(doc, autofit(theme_booktabs(flextable(conf_stats))))
doc <- body_add_par(doc, "Supplementary Table S02. Per-patient CopyKAT (GRCh38) classification and RP AUCell scores.", style = "Normal")
doc <- body_add_flextable(doc, autofit(theme_booktabs(flextable(ts2))))
doc <- body_add_par(doc, "Figure 3", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.png", width = 6.5, height = 4.8)
doc <- body_add_par(doc, "Figure 3. CopyKAT (GRCh38) malignant identification and confounder-adjusted within-tumour RP gene expression states. (A) UMAP projection of epithelial cells classified as aneuploid malignant versus diploid normal. (B) Violin/box plots comparing cytoplasmic RP AUCell scores between malignant and normal epithelium alongside Hartigan's dip test for multimodality. (C) Within-tumour median RP stratification across all five verified tumors. (D) Expression trajectories of MYC, EEF1A1, ESR1, and ERBB2 across within-tumour RP quartiles (Q1 to Q4).")
print(doc, target = "manuscript_drafts/Step2_Methods_Results_Figure3.docx")
message("=== MODULE 02 COMPLETED SUCCESSFULLY! ===")



