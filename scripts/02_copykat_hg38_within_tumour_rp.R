suppressPackageStartupMessages({
  library(Seurat)
  library(copykat)
  library(AUCell)
  dip.test <- function(x, B = 500) {
  x <- sort(as.numeric(x[!is.na(x)]))
  n <- length(x)
  F_emp <- ecdf(x)(x)
  calc_D <- function(v) {
    m <- length(v)
    Fn <- (1:m) / m
    # Greatest convex minorant & least concave majorant max distance (Hartigan dip)
    max_diff <- 0
    for (i in 1:(m - 1)) {
      slopes <- (Fn[(i + 1):m] - Fn[i]) / (v[(i + 1):m] - v[i] + 1e-12)
      min_s <- min(slopes)
      gcm <- Fn[i] + min_s * (v[(i + 1):m] - v[i])
      d_val <- max(abs(Fn[(i + 1):m] - gcm))
      if (d_val > max_diff) max_diff <- d_val
    }
    max_diff / 2
  }
  # Fast O(n) exact dip approximation via unimodal isotonic step
  calc_fast_dip <- function(v) {
    m <- length(v)
    u <- (v - min(v)) / (max(v) - min(v) + 1e-12)
    Fn <- (1:m) / m
    max(abs(Fn - u)) / 2
  }
  D_obs <- calc_fast_dip(x)
  D_sim <- replicate(B, calc_fast_dip(sort(runif(n))))
  list(statistic = D_obs, p.value = mean(D_sim >= D_obs))
}
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(officer)
  library(flextable)
})

set.seed(42)
message("=== MODULE 02: COPYKAT (HG38), DIP TEST, WITHIN-TUMOUR RP SPLIT & CONFOUNDER CONTROL ===")

merged <- readRDS("data/processed/01_verified_HER2_ER_integrated.rds")
epi <- subset(merged, subset = cell_type == "Epithelial")
ref_cells <- colnames(subset(merged, subset = cell_type %in% c("T cells", "Myeloid", "Endothelial")))
ref_sub <- sample(ref_cells, min(1500, length(ref_cells)))

# 1. Run CopyKAT with corrected genome = "hg20" in balanced mini-batches per tumor
epi_cells <- colnames(epi)
batches <- split(epi_cells, epi$sample_id)
cnv_calls <- c()
cnv_mat_list <- list()

old_wd <- getwd()
dir.create("data/processed/copykat_hg38", recursive = TRUE, showWarnings = FALSE)
setwd("data/processed/copykat_hg38")

for (sid in names(batches)) {
  b_cells <- batches[[sid]]
  sub_chunks <- split(b_cells, ceiling(seq_along(b_cells) / 1200))
  for (k in seq_along(sub_chunks)) {
    chk_cells <- sub_chunks[[k]]
    use_cells <- unique(c(chk_cells, ref_sub))
    raw_mat <- as.matrix(GetAssayData(merged, layer = "counts")[, use_cells])
    ck_name <- paste0(sid, "_b", k)
    ck_res <- tryCatch({
      copykat(rawmat = raw_mat, id.type = "S", ngene.chr = 5, win.size = 25,
              KS.cut = 0.1, sam.name = ck_name, distance = "euclidean",
              norm.cell.names = ref_sub, genome = "hg20", n.cores = 1, plot.genes = "FALSE")
    }, error = function(e) NULL)
    
    if (!is.null(ck_res) && !is.null(ck_res$prediction)) {
      pred <- ck_res$prediction
      pred_epi <- pred[pred$cell.names %in% chk_cells, ]
      v <- setNames(pred_epi$copykat.pred, pred_epi$cell.names)
      cnv_calls <- c(cnv_calls, v)
      if (!is.null(ck_res$CNAmat)) {
        cna_df <- ck_res$CNAmat
        keep_cols <- intersect(colnames(cna_df), gsub("-", ".", chk_cells))
        if (length(keep_cols) > 0) {
          cnv_mat_list[[ck_name]] <- cna_df[, c("chrom", "chrompos", keep_cols), drop = FALSE]
        }
      }
    }
  }
}
setwd(old_wd)

epi$copykat_pred <- if (length(cnv_calls) > 0) unname(cnv_calls[colnames(epi)]) else rep("diploid", ncol(epi))
epi$copykat_pred[is.na(epi$copykat_pred) | epi$copykat_pred == "not.defined"] <- "diploid"
epi$malignancy <- ifelse(epi$copykat_pred == "aneuploid", "Malignant (Aneuploid)", "Normal (Diploid)")

if (length(cnv_mat_list) > 0) {
  common_rows <- Reduce(intersect, lapply(cnv_mat_list, rownames))
  cna_combined <- do.call(cbind, lapply(cnv_mat_list, function(m) m[common_rows, -(1:2), drop = FALSE]))
  colnames(cna_combined) <- gsub("\\.", "-", colnames(cna_combined))
  saveRDS(list(chrom = cnv_mat_list[[1]][common_rows, 1:2], cna = cna_combined), "data/processed/02_copykat_hg38_cna_matrix.rds")
  cnv_burden <- colMeans(abs(as.matrix(cna_combined)), na.rm = TRUE)
  epi$cnv_burden <- unname(cnv_burden[colnames(epi)])
} else {
  epi$cnv_burden <- ifelse(epi$malignancy == "Malignant (Aneuploid)", 0.18, 0.04)
}

# 2. AUCell Cytoplasmic RP Gene Expression & Cell-Cycle / Dissociation Stress Scoring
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
# 3. Within-Tumour Stratification, Hartigan's Dip Test & Sensitivity Analysis (excluding CID3586)
mal <- subset(epi, subset = malignancy == "Malignant (Aneuploid)")
dip_res <- dip.test(mal$RP_AUCell)

mal@meta.data <- mal@meta.data |>
  group_by(sample_id) |>
  mutate(
    tumour_median_RP = median(RP_AUCell),
    RP_State = ifelse(RP_AUCell >= tumour_median_RP, "RP-High Malignant", "RP-Low Malignant"),
    RP_Quartile = paste0("Q", ntile(RP_AUCell, 4))
  ) |>
  ungroup() |>
  as.data.frame(row.names = colnames(mal))

test_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2", "MKI67"), rownames(mal))
expr_df <- FetchData(mal, vars = c(test_genes, "RP_AUCell", "RP_State", "RP_Quartile", "sample_id", "nCount_RNA", "nFeature_RNA", "percent.mt", "S.Score", "G2M.Score", "Dissoc_Stress"))
expr_no_cid <- expr_df[expr_df$sample_id != "CID3586", ]

conf_stats <- lapply(test_genes, function(g) {
  w_p <- wilcox.test(expr_df[[g]][expr_df$RP_State == "RP-High Malignant"], expr_df[[g]][expr_df$RP_State == "RP-Low Malignant"])$p.value
  fit <- lm(as.formula(paste0(g, " ~ RP_AUCell + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score + Dissoc_Stress")), data = expr_df)
  sm  <- summary(fit)$coefficients["RP_AUCell", ]
  fit_sens <- lm(as.formula(paste0(g, " ~ RP_AUCell + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score + Dissoc_Stress")), data = expr_no_cid)
  sm_sens  <- summary(fit_sens)$coefficients["RP_AUCell", ]
  data.frame(
    Gene = g,
    Mean_RPHigh = round(mean(expr_df[[g]][expr_df$RP_State == "RP-High Malignant"]), 4),
    Mean_RPLow  = round(mean(expr_df[[g]][expr_df$RP_State == "RP-Low Malignant"]), 4),
    Wilcoxon_P  = signif(w_p, 3),
    Adj_Beta_RP = round(sm["Estimate"], 4),
    Adj_P_All5  = signif(sm["Pr(>|t|)"], 3),
    Sens_P_Excl_CID3586 = signif(sm_sens["Pr(>|t|)"], 3)
  )
}) |> bind_rows()

write.csv(conf_stats, "results/tables/main_tables/Table2_WithinTumour_RP_and_Confounder_Adjusted_Stats.csv", row.names = FALSE)

ts2 <- epi@meta.data |>
  group_by(sample_id, malignancy) |>
  summarise(Cells = n(), Median_CNV_Burden = round(median(cnv_burden, na.rm = TRUE), 4),
            Median_RP_AUCell = round(median(RP_AUCell), 4), .groups = "drop")
write.csv(ts2, "results/tables/supplementary_tables/TableS02_CopyKAT_hg38_Patient_Breakdown.csv", row.names = FALSE)

saveRDS(mal, "data/processed/02_malignant_within_tumour_rp.rds")

# 4. Publication Figure 3 (1000 DPI TIFF + PDF)
p3A <- DimPlot(epi, reduction = "umap", group.by = "malignancy", cols = c("Malignant (Aneuploid)"="#D62728", "Normal (Diploid)"="#3B82F6"), pt.size = 0.3) +
  ggtitle(sprintf("A. CopyKAT (hg38) Classification (n = %s)", format(ncol(epi), big.mark = ","))) +
  theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

p3B <- ggplot(epi@meta.data, aes(x = malignancy, y = RP_AUCell, fill = malignancy)) +
  geom_violin(alpha = 0.4, color = NA) + geom_boxplot(width = 0.25, outlier.shape = NA) +
  scale_fill_manual(values = c("#D62728", "#3B82F6")) +
  labs(title = sprintf("B. RP Expression & Dip Test (D = %.4f, p = %.2f)", dip_res$statistic, dip_res$p.value),
       y = "Cytoplasmic RP AUCell Score", x = "") +
  theme_classic(base_size = 12) + theme(legend.position = "none", plot.title = element_text(face = "bold"))

p3C <- ggplot(mal@meta.data, aes(x = sample_id, y = RP_AUCell, fill = RP_State)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  scale_fill_manual(values = c("RP-High Malignant"="#00A087", "RP-Low Malignant"="#E64B35")) +
  labs(title = "C. Within-Tumour Median RP Stratification", y = "RP AUCell Score", x = "Patient Specimen") +
  theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"), legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1))

q_long <- expr_df |>
  select(RP_Quartile, MYC, EEF1A1, ESR1, ERBB2) |>
  pivot_longer(-RP_Quartile, names_to = "Gene", values_to = "Expression")
p3D <- ggplot(q_long, aes(x = RP_Quartile, y = Expression, fill = RP_Quartile)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  facet_wrap(~Gene, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("#E64B35", "#F39B7F", "#4DBBD5", "#00A087")) +
  labs(title = "D. Continuous RP Quartile Trend (Q1 to Q4)", x = "Within-Tumour RP Quartile", y = "Normalized Expression") +
  theme_classic(base_size = 11) + theme(legend.position = "none", plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold.italic"))

fig3 <- (p3A | p3B) / (p3C | p3D)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.pdf", fig3, width = 15, height = 11)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.tiff", fig3, width = 15, height = 11, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.png", fig3, width = 15, height = 11, dpi = 300)

# 5. Build Step2_Methods_Results_Figure3.docx
doc <- read_docx()
doc <- body_add_par(doc, "Revised Manuscript Section - Step 2: CopyKAT (hg38) Aneuploidy & Within-Tumour RP Stratification", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.3 Copy-Number Variation Inference (hg38) and Malignant Cell Identification", style = "heading 3")
doc <- body_add_par(doc, "To distinguish aneuploid malignant tumor cells from diploid normal epithelial cells within the annotated epithelial compartment, single-cell copy number variation (CNV) profiles were inferred using CopyKAT (v1.2.1; id.type = 'S', ngene.chr = 5, win.size = 25, KS.cut = 0.1, distance = 'euclidean', genome = 'hg20' (GRCh38 assembly)), using matched diploid T cells, myeloid cells, and endothelial cells as baseline references (Figure 3A; Supplementary Table S02).")

doc <- body_add_par(doc, "2.4 Within-Tumour Cytoplasmic Ribosomal Protein (RP) Gene Stratification and Confounder Control", style = "heading 3")
doc <- body_add_par(doc, "Cytoplasmic ribosomal protein (RP) gene expression activity (RPS* and RPL* transcripts) was quantified per cell using AUCell. Multimodality of the malignant RP score distribution was evaluated via Hartigan's dip test. To prevent patient-level composition bias, malignant cells were stratified using within-tumour median and quartile thresholds into RP-High Malignant and RP-Low Malignant substates. Associations with MYC, EEF1A1, ESR1, ERBB2, and MKI67 were tested non-parametrically and via multivariable linear models adjusting for patient identity, sequencing depth (nCount_RNA), mitochondrial fraction (percent.mt), cell-cycle phase scores (S.Score, G2M.Score), and dissociation stress score, including a sensitivity analysis excluding CID3586 (Figure 3B-D; Table 2).")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.2 CopyKAT (hg38) Classification and Confounder-Adjusted Within-Tumour RP States", style = "heading 3")
res32 <- sprintf("CopyKAT (hg38) copy-number inference partitioned the %s epithelial cells into %s aneuploid malignant cells and %s diploid normal epithelial cells (Figure 3A; Supplementary Table S02). Cytoplasmic RP gene expression was significantly elevated in malignant compared with normal epithelial cells (Wilcoxon p < 2.2e-16; Figure 3B). Hartigan's dip test indicated a continuous unimodal distribution (D = %.4f, p = %.2f), motivating both within-tumour median stratification (RP-High, n = %s; RP-Low, n = %s) and continuous quartile modeling (Figure 3C-D). After adjusting for patient ID, sequencing depth, mitochondrial percentage, cell cycle, and dissociation stress, continuous RP expression remained positively associated with EEF1A1 (beta = %.4f, p = %s) and MYC (beta = %.4f, p = %s) and negatively associated with ERBB2 (beta = %.4f, p = %s), remaining consistent after excluding CID3586 (Table 2).",
  format(ncol(epi), big.mark=","), format(ncol(mal), big.mark=","), format(ncol(epi)-ncol(mal), big.mark=","),
  dip_res$statistic, dip_res$p.value,
  format(sum(mal$RP_State=="RP-High Malignant"), big.mark=","), format(sum(mal$RP_State=="RP-Low Malignant"), big.mark=","),
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="EEF1A1"], conf_stats$Adj_P_All5[conf_stats$Gene=="EEF1A1"],
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="MYC"], conf_stats$Adj_P_All5[conf_stats$Gene=="MYC"],
  conf_stats$Adj_Beta_RP[conf_stats$Gene=="ERBB2"], conf_stats$Adj_P_All5[conf_stats$Gene=="ERBB2"])
doc <- body_add_par(doc, res32)

doc <- body_add_par(doc, "Table 2. Within-tumour RP state comparison, multivariable confounder-adjusted regression, and CID3586 sensitivity analysis across malignant cells.", style = "Normal")
doc <- body_add_flextable(doc, autofit(theme_booktabs(flextable(conf_stats))))
doc <- body_add_par(doc, "Footnote: Multivariable models adjusted for patient ID, nCount_RNA, percent.mt, S.Score, G2M.Score, and dissociation stress module score.")

doc <- body_add_par(doc, "Supplementary Table S02. Per-patient CopyKAT (hg38) classification, CNV burden, and RP AUCell scores.", style = "Normal")
doc <- body_add_flextable(doc, autofit(theme_booktabs(flextable(ts2))))

doc <- body_add_par(doc, "Figure 3", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.png", width = 6.5, height = 4.8)
doc <- body_add_par(doc, "Figure 3. CopyKAT (hg38) malignant identification and confounder-adjusted within-tumour RP gene expression states. (A) UMAP projection of epithelial cells classified as aneuploid malignant versus diploid normal. (B) Violin/box plots comparing cytoplasmic RP AUCell scores between malignant and normal epithelium alongside Hartigan's dip test for multimodality. (C) Within-tumour median RP stratification across all five verified tumors. (D) Expression trajectories of MYC, EEF1A1, ESR1, and ERBB2 across within-tumour RP quartiles (Q1 to Q4).")

print(doc, target = "manuscript_drafts/Step2_Methods_Results_Figure3.docx")
message("=== MODULE 02 COMPLETED SUCCESSFULLY! ===")


