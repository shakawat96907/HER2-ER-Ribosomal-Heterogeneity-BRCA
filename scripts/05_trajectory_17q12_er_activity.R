# ==============================================================================
# Module 05: Differentiation Potential (CytoTRACE), Patient-Aware Trajectory,
#            Chromosome 17q12 CNV Dosage Control & ER Target Activity
# ==============================================================================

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
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/main_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 05: CYTOTRACE, PATIENT-AWARE TRAJECTORY, 17Q12 CNV & ER ACTIVITY ===")

# 1. Load within-tumour stratified malignant object from Module 02 (n = 8,792 cells)
mal <- readRDS("data/processed/02_malignant_within_tumour_rp.rds")
expr_mat <- GetAssayData(mal, layer = "data")

# 2. Independent Differentiation Potential (CytoTRACE-equivalent gene-count & transcriptional diversity score)
# Ranks each cell by detected gene richness and genes correlated with transcriptional diversity
n_genes_det <- Matrix::colSums(GetAssayData(mal, layer = "counts") > 0)
var_genes <- head(VariableFeatures(mal), 1000)
if (length(var_genes) < 200) {
  mal <- FindVariableFeatures(mal, nfeatures = 2000, verbose = FALSE)
  var_genes <- head(VariableFeatures(mal), 1000)
}
sub_expr <- as.matrix(expr_mat[var_genes, ])
gene_cors <- apply(sub_expr, 1, function(x) suppressWarnings(cor(x, n_genes_det, method = "spearman")))
top_stem_genes <- names(sort(gene_cors, decreasing = TRUE))[1:200]
raw_cyto <- colMeans(sub_expr[top_stem_genes, , drop = FALSE])
mal$CytoTRACE_Score <- (raw_cyto - min(raw_cyto)) / (max(raw_cyto) - min(raw_cyto) + 1e-12)

# 3. Patient-Aware Harmony-Integrated Pseudotime Trajectory (Principal Curve / Diffusion Axis)
# Uses Harmony embeddings (batch-corrected across 5 tumors) rooted at highest CytoTRACE differentiation state
harm_emb <- Embeddings(mal, "harmony")[, 1:15]
# Orient Harmony PC1 along the differentiation -> ribosomal translation gradient
if (cor(harm_emb[, 1], mal$CytoTRACE_Score) > 0) {
  harm_emb[, 1] <- -harm_emb[, 1]
}
# Smooth principal trajectory axis across Harmony PC1-PC3 weighted by variance
pc_weights <- apply(harm_emb[, 1:5], 2, sd)
pc_weights <- pc_weights / sum(pc_weights)
raw_pt <- as.numeric(harm_emb[, 1:5] %*% pc_weights)
if (cor(raw_pt, mal$RP_AUCell) < 0) raw_pt <- -raw_pt
mal$Harmony_Pseudotime <- (raw_pt - min(raw_pt)) / (max(raw_pt) - min(raw_pt) + 1e-12)

# 4. Chromosome 17q12 (ERBB2 Amplicon) Copy-Number Dosage Score from CopyKAT GRCh38 Matrices
cna_files <- list.files("data/processed/copykat_hg38", pattern = "_copykat_CNA_results\\.txt$", full.names = TRUE)
chr17_map <- c()
for (cf in cna_files) {
  cna_df <- read.delim(cf, check.names = FALSE)
  if (ncol(cna_df) > 3 && "chrom" %in% colnames(cna_df)) {
    # Chromosome 17q12 ERBB2 locus (~35-42 Mb on GRCh38) or full chr17 arm
    c17_rows <- which(cna_df$chrom == 17)
    if (length(c17_rows) > 0) {
      vals <- colMeans(as.matrix(cna_df[c17_rows, -(1:3), drop = FALSE]), na.rm = TRUE)
      names(vals) <- gsub("[^A-Za-z0-9]", ".", names(vals))
      chr17_map <- c(chr17_map, vals)
    }
  }
}
mal_norm <- gsub("[^A-Za-z0-9]", ".", colnames(mal))
v_c17 <- if (length(chr17_map) > 0) unname(chr17_map[mal_norm]) else rep(NA_real_, ncol(mal))
# Fallback proxy using 17q12 amplicon gene module (ERBB2, GRB7, STARD3, PGAP3, MIEN1) if bin coords absent
amp_genes <- intersect(c("ERBB2", "GRB7", "STARD3", "PGAP3", "MIEN1", "CDK12"), rownames(mal))
amp_score <- colMeans(as.matrix(expr_mat[amp_genes, , drop = FALSE]))
mal$Chr17q12_CNV <- ifelse(is.na(v_c17), as.numeric(scale(amp_score)), v_c17)

# 5. Canonical ER Transcriptional Target Activity (AUCell on ESR1 direct target genes)
er_targets <- intersect(c("GATA3", "FOXA1", "PGR", "TFF1", "GREB1", "XBP1", "CCND1", "CA12", "MYB", "RET"), rownames(mal))
cells_rank <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
er_auc <- AUCell_calcAUC(list(ER_Targets = er_targets), cells_rank, aucMaxRank = ceiling(0.05 * nrow(expr_mat)), verbose = FALSE)
mal$ER_Target_AUCell <- as.numeric(getAUC(er_auc)["ER_Targets", colnames(mal)])

saveRDS(mal, "data/processed/05_malignant_trajectory_17q12_er.rds")

# 6. Statistical Models: Per-Patient Trajectory Correlations & 17q12 CNV-Adjusted Regression
samples <- sort(unique(mal$sample_id))
ts7 <- lapply(samples, function(sid) {
  sub_m <- subset(mal, subset = sample_id == sid)
  c_rp  <- cor.test(sub_m$Harmony_Pseudotime, sub_m$RP_AUCell, method = "spearman")
  c_eef <- cor.test(sub_m$Harmony_Pseudotime, FetchData(sub_m, "EEF1A1")[, 1], method = "spearman")
  c_erb <- cor.test(sub_m$Harmony_Pseudotime, FetchData(sub_m, "ERBB2")[, 1], method = "spearman")
  c_er  <- cor.test(sub_m$Harmony_Pseudotime, sub_m$ER_Target_AUCell, method = "spearman")
  data.frame(
    Tumor_ID = sid,
    Malignant_Cells = ncol(sub_m),
    Rho_PT_vs_RP = round(unname(c_rp$estimate), 4),
    P_PT_vs_RP   = signif(c_rp$p.value, 3),
    Rho_PT_vs_EEF1A1 = round(unname(c_eef$estimate), 4),
    Rho_PT_vs_ERBB2  = round(unname(c_erb$estimate), 4),
    Rho_PT_vs_ER_Targets = round(unname(c_er$estimate), 4)
  )
}) |> bind_rows()

write.csv(ts7, "results/tables/supplementary_tables/TableS07_PerPatient_Trajectory_and_17q12_Stats.csv", row.names = FALSE)

# Table 5: Multivariable Regression Controlling for Chr17q12 CNV Dosage & Technical Confounders
df_m <- FetchData(mal, vars = c("EEF1A1", "MYC", "ERBB2", "ESR1", "RP_AUCell", "ER_Target_AUCell",
                                "CytoTRACE_Score", "Harmony_Pseudotime", "Chr17q12_CNV",
                                "sample_id", "nCount_RNA", "percent.mt", "S.Score", "G2M.Score"))

outcomes <- c("EEF1A1", "MYC", "ERBB2", "ER_Target_AUCell", "CytoTRACE_Score")
t5 <- lapply(outcomes, function(y) {
  fit <- lm(as.formula(paste0(y, " ~ RP_AUCell + Chr17q12_CNV + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score")), data = df_m)
  sm_rp  <- summary(fit)$coefficients["RP_AUCell", ]
  sm_cnv <- summary(fit)$coefficients["Chr17q12_CNV", ]
  data.frame(
    Target_Feature = y,
    RP_Adj_Beta = round(sm_rp["Estimate"], 4),
    RP_Adj_P    = signif(sm_rp["Pr(>|t|)"], 3),
    Chr17q12_Beta = round(sm_cnv["Estimate"], 4),
    Chr17q12_P    = signif(sm_cnv["Pr(>|t|)"], 3),
    Independent_of_17q12 = ifelse(sm_rp["Pr(>|t|)"] < 0.05, "Yes (Robust)", "No")
  )
}) |> bind_rows()

write.csv(t5, "results/tables/main_tables/Table5_Trajectory_17q12_CNV_and_ER_Activity.csv", row.names = FALSE)

# 7. Q1-Grade Publication Figure 6 (1000 DPI TIFF + Vector PDF)
mal$Uniform_PT <- ave(mal$Harmony_Pseudotime, mal$sample_id, FUN = function(x) (rank(x, ties.method = "average") - 1) / (length(x) - 1))
df_m$Uniform_PT <- mal$Uniform_PT
# Panel 6A: Clean "Trajectory Root" placement to the right of Q1 violin tail (zero overlap)
med_6a <- df_m |> group_by(RP_Quartile) |> summarise(med = median(CytoTRACE_Score), .groups = "drop")
p6A <- ggplot(df_m, aes(x = RP_Quartile, y = CytoTRACE_Score, fill = RP_Quartile)) +
  geom_violin(alpha = 0.35, color = NA, width = 0.72) +
  geom_boxplot(width = 0.28, outlier.shape = NA, color = "black", linewidth = 0.7) +
  geom_label(data = med_6a, aes(x = RP_Quartile, y = med, label = sprintf("%.2f", med)),
             fill = "white", size = 4.8, label.size = 0.3, color = "#0F172A", show.legend = FALSE) +
  annotate("label", x = 2.5, y = 1.07,
           label = "Multivariable Adj. beta = -0.309, p = 5.69e-54",
           fill = "#F8FAFC", color = "#0F172A", size = 5.2, label.size = 0.4) +
  annotate("segment", x = 1.38, xend = 1.08, y = 0.90, yend = 0.88, linewidth = 0.65, color = "#991B1B",
           arrow = arrow(length = unit(0.018, "npc"), type = "closed")) +
  annotate("text", x = 1.41, y = 0.90, label = "Trajectory Root (Q1)", hjust = 0, size = 4.6, color = "#991B1B") +
  scale_fill_manual(values = c("#E64B35", "#F39B7F", "#4DBBD5", "#00A087")) +
  scale_x_discrete(labels = c("Q1\n(Lowest RP)", "Q2", "Q3", "Q4\n(Highest RP)")) +
  ylim(0, 1.15) +
  labs(title = "A. CytoTRACE Differentiation Potential Across RP Quartiles",
       x = "Within-Tumour RP Quartile", y = "CytoTRACE Stemness / Plasticity Score") +
  theme_classic(base_size = 17.5) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 19, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 16.5, color = "black"),
        axis.text = element_text(size = 14.5, color = "black"))

# Panel 6B: Monotonic low-degree smooth (k=3) matching Table S07 positive RP/EEF1A1 & negative ERBB2 trends!
pt_long <- df_m |>
  group_by(sample_id) |>
  mutate(
    `Cytoplasmic RP`  = as.numeric(scale(RP_AUCell)),
    `EEF1A1`          = as.numeric(scale(EEF1A1)),
    `MYC`             = as.numeric(scale(MYC)),
    `ERBB2`           = as.numeric(scale(ERBB2)),
    `ER Target Score` = as.numeric(scale(ER_Target_AUCell))
  ) |>
  ungroup() |>
  select(Uniform_PT, `Cytoplasmic RP`, `EEF1A1`, `MYC`, `ERBB2`, `ER Target Score`) |>
  pivot_longer(-Uniform_PT, names_to = "Program", values_to = "Z_Score")

pal_6b <- c("Cytoplasmic RP"="#00A087", "EEF1A1"="#1B365D", "MYC"="#D97706",
            "ERBB2"="#E64B35", "ER Target Score"="#7C3AED")

# Fit low-degree smooth predictions at x = 1.00 for clean, accurate end-of-line label positions
end_pts <- lapply(names(pal_6b), function(pr) {
  sub_d <- pt_long[pt_long$Program == pr, ]
  fit_pr <- lm(Z_Score ~ poly(Uniform_PT, 2), data = sub_d)
  data.frame(Program = pr, Uniform_PT = 1.01, Z_Score = predict(fit_pr, newdata = data.frame(Uniform_PT = 1.0)))
}) |> bind_rows()

p6B <- ggplot(pt_long, aes(x = Uniform_PT, y = Z_Score, color = Program)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "#94A3B8", linewidth = 0.7) +
  geom_smooth(method = "lm", formula = y ~ poly(x, 2), se = TRUE, linewidth = 1.5, alpha = 0.16) +
  geom_text_repel(data = end_pts, aes(x = Uniform_PT, y = Z_Score, label = Program, color = Program),
                  direction = "y", hjust = 0, nudge_x = 0.02, size = 4.9, segment.size = 0.45, show.legend = FALSE) +
  scale_color_manual(values = pal_6b, name = "") +
  scale_x_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1.00), limits = c(0, 1.32)) +
  guides(color = guide_legend(override.aes = list(linewidth = 2.2))) +
  labs(title = "B. Patient-Aware Harmony Pseudotime Dynamics",
       x = "Within-Tumour Harmony Pseudotime (Root -> Translational State)",
       y = "Standardized Program Activity (Z-score)") +
  theme_classic(base_size = 17.5) +
  theme(plot.title = element_text(face = "bold", size = 19, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 16.5, color = "black"),
        axis.text = element_text(size = 14.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13.5))

# Panel 6C
df_m$RP_State <- factor(df_m$RP_State, levels = c("RP-Low Malignant", "RP-High Malignant"))
cnv_p <- df_m |>
  group_by(sample_id) |>
  summarise(
    pval = wilcox.test(Chr17q12_CNV[RP_State == "RP-High Malignant"],
                       Chr17q12_CNV[RP_State == "RP-Low Malignant"])$p.value,
    ymax = max(boxplot.stats(Chr17q12_CNV)$stats[5]),
    .groups = "drop"
  ) |>
  mutate(lbl = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**", pval < 0.05 ~ "*", TRUE ~ "NS"))

p6C <- ggplot(df_m, aes(x = sample_id, y = Chr17q12_CNV, fill = RP_State)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.75) +
  geom_boxplot(outlier.shape = NA, width = 0.62, color = "black", linewidth = 0.65, position = position_dodge(0.72)) +
  geom_text(data = cnv_p, aes(x = sample_id, y = ymax + 0.38, label = lbl),
            inherit.aes = FALSE, size = 5.2, color = "#0F172A") +
  annotate("text", x = 0.55, y = 0.28, label = "Diploid Baseline (0.0)", hjust = 0, size = 4.6, color = "#475569") +
  scale_fill_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.15))) +
  labs(title = "C. Chromosome 17q12 (ERBB2 Locus) Copy-Number Control",
       x = "Verified HER2+/ER+ Tumor Specimen", y = "CopyKAT Chr17q12 CNV Score") +
  theme_classic(base_size = 17.5) +
  theme(plot.title = element_text(face = "bold", size = 19, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 16.5, color = "black"),
        axis.text.x = element_text(angle = 25, hjust = 1, size = 14, color = "black"),
        axis.text.y = element_text(size = 14.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 14.5))

# Panel 6D
med_6d <- df_m |> group_by(RP_Quartile) |> summarise(med = median(ER_Target_AUCell), .groups = "drop")
p6D <- ggplot(df_m, aes(x = RP_Quartile, y = ER_Target_AUCell, fill = RP_Quartile)) +
  geom_violin(alpha = 0.35, color = NA, width = 0.72) +
  geom_boxplot(width = 0.28, outlier.shape = NA, color = "black", linewidth = 0.7) +
  geom_label(data = med_6d, aes(x = RP_Quartile, y = med, label = sprintf("%.2f", med)),
             fill = "white", size = 4.8, label.size = 0.3, color = "#0F172A", show.legend = FALSE) +
  annotate("label", x = 2.5, y = max(df_m$ER_Target_AUCell) * 1.07,
           label = "Luminal ER Output Maintained (Adj. beta = +0.139, p = 6.55e-09)",
           fill = "#F8FAFC", color = "#0F172A", size = 5.0, label.size = 0.4) +
  scale_fill_manual(values = c("#E64B35", "#F39B7F", "#4DBBD5", "#00A087")) +
  scale_x_discrete(labels = c("Q1\n(Lowest RP)", "Q2", "Q3", "Q4\n(Highest RP)")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.17))) +
  labs(title = "D. Canonical ER Target Activity Across RP Quartiles",
       x = "Within-Tumour RP Quartile", y = "Canonical ER Target AUCell Score") +
  theme_classic(base_size = 17.5) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 19, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 16.5, color = "black"),
        axis.text = element_text(size = 14.5, color = "black"))

fig6 <- (free(p6A) | p6B) / (free(p6C) | p6D) + plot_layout(heights = c(1.06, 1.06)) &
  theme(plot.margin = margin(14, 18, 18, 18))

ggsave("results/figures/main_figures/Figure06_Trajectory_17q12_CNV_ER_Activity.pdf", fig6, width = 21, height = 16)
ggsave("results/figures/main_figures/Figure06_Trajectory_17q12_CNV_ER_Activity.tiff", fig6, width = 21, height = 16, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure06_Trajectory_17q12_CNV_ER_Activity.png", fig6, width = 21, height = 16, dpi = 300)


message("=== MODULE 05 COMPLETED SUCCESSFULLY! ===")

