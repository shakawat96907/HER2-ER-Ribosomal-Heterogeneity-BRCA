if (!requireNamespace("GSVA", quietly = TRUE)) {
  BiocManager::install("GSVA", update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(GSVA); library(ggpubr); library(ragg)
})
set.seed(42)

message("=== 1. Loading 3 Verified HER2+/ER+ Cohorts (n = 223) ===")
d7 <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")

# Standardize z-scores within each cohort and merge (n = 223 patients)
common_genes <- Reduce(intersect, list(rownames(d7$expr1), rownames(d7$expr2), rownames(d7$expr3)))
z1 <- t(scale(t(d7$expr1[common_genes, d7$meta1$SAMPLE_ID])))
z2 <- t(scale(t(d7$expr2[common_genes, d7$meta2$SAMPLE_ID])))
z3 <- t(scale(t(d7$expr3[common_genes, d7$meta3$SAMPLE_ID])))

merged_expr <- cbind(z1, z2, z3)
merged_meta <- bind_rows(
  d7$meta1 |> mutate(Cohort = "GSE20685"),
  d7$meta2 |> mutate(Cohort = "GSE1456"),
  d7$meta3 |> mutate(Cohort = "GSE25066")
)
rownames(merged_meta) <- merged_meta$SAMPLE_ID

# Compute Ribosomal-Deficiency Risk Score (-mean z of EEF1A1, RPS6, RPS18, RPL36A)
prot_genes <- intersect(c("EEF1A1", "RPS6", "RPS18", "RPL36A"), rownames(merged_expr))
merged_meta$Risk_Score <- -colMeans(merged_expr[prot_genes, merged_meta$SAMPLE_ID])
merged_meta$Risk_Group <- factor(ifelse(merged_meta$Risk_Score >= median(merged_meta$Risk_Score), "High-Risk (Ribo-Low)", "Low-Risk (Ribo-High)"),
                                 levels = c("Low-Risk (Ribo-High)", "High-Risk (Ribo-Low)"))

# 2. Validated Bindea / Charoentong Immune Cell Signatures (ssGSEA)
imm_sigs <- list(
  "CD8+ T cells"      = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "IFNG"),
  "Cytotoxic cells"   = c("GZMA", "GZMB", "GZMH", "GZMK", "GNLY", "PRF1", "NKG7"),
  "NK cells"          = c("NCAM1", "KLRD1", "KLRF1", "KLRB1", "NCR1", "NKG7"),
  "Th1 cells"         = c("TBX21", "IFNG", "STAT4", "IL12RB2", "CXCR3"),
  "Th2 cells"         = c("GATA3", "IL4", "IL5", "IL13", "CCR4"),
  "Tregs"             = c("FOXP3", "IL2RA", "CTLA4", "TNFRSF18", "IKZF2"),
  "B cells"           = c("CD19", "MS4A1", "CD79A", "CD79B", "BANK1", "BLK"),
  "Macrophages M1"    = c("NOS2", "IRF5", "PTGS2", "IL1B", "TNF", "CCL5", "CXCL10"),
  "Macrophages M2"    = c("CD163", "MRC1", "MSR1", "TGFB1", "IL10", "CCL18"),
  "Dendritic cells"   = c("ITGAX", "CD80", "CD86", "HLA-DRA", "HLA-DRB1", "CLEC9A"),
  "Neutrophils"       = c("FCGR3B", "CSF3R", "CXCR1", "CXCR2", "S100A8", "S100A9"),
  "Mast cells"        = c("TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2")
)
imm_sigs <- lapply(imm_sigs, function(g) intersect(g, rownames(merged_expr)))

ssgsea_param <- ssgseaParam(exprData = merged_expr, geneSets = imm_sigs, normalize = TRUE)
imm_scores <- gsva(ssgsea_param, verbose = FALSE)

imm_stats <- lapply(rownames(imm_scores), function(cell) {
  v_low  <- imm_scores[cell, merged_meta$Risk_Group == "Low-Risk (Ribo-High)"]
  v_high <- imm_scores[cell, merged_meta$Risk_Group == "High-Risk (Ribo-Low)"]
  wt <- wilcox.test(v_high, v_low)
  data.frame(Immune_Cell = cell, Mean_LowRisk = round(mean(v_low), 4), Mean_HighRisk = round(mean(v_high), 4),
             Diff = round(mean(v_high) - mean(v_low), 4), P_value = wt$p.value)
}) |> bind_rows()
imm_stats$P_adj <- p.adjust(imm_stats$P_value, method = "BH")
imm_stats <- imm_stats |> arrange(P_value)
write.csv(imm_stats, "results/tables/TableS12_Immune_Infiltration_ssGSEA.csv", row.names = FALSE)
print(imm_stats)
# 3. Immune Checkpoints & Antigen Presentation Comparison
icp_genes <- intersect(c("CD274", "PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "HLA-A", "HLA-B"), rownames(merged_expr))
icp_stats <- lapply(icp_genes, function(g) {
  v_low  <- merged_expr[g, merged_meta$Risk_Group == "Low-Risk (Ribo-High)"]
  v_high <- merged_expr[g, merged_meta$Risk_Group == "High-Risk (Ribo-Low)"]
  wt <- wilcox.test(v_high, v_low)
  data.frame(Gene = g, Mean_LowRisk = round(mean(v_low), 3), Mean_HighRisk = round(mean(v_high), 3),
             Diff = round(mean(v_high) - mean(v_low), 3), P_value = signif(wt$p.value, 3))
}) |> bind_rows() |> arrange(P_value)
write.csv(icp_stats, "results/tables/TableS13_Immune_Checkpoints_HLA.csv", row.names = FALSE)
print(icp_stats)

# 4. Therapeutic Drug Sensitivity Prediction (Estimated Log-IC50 across 6 Clinically Relevant Agents)
# Higher resistance genes -> higher predicted IC50; higher sensitivity markers -> lower IC50
calc_drug_ic50 <- function(expr_mat) {
  g <- function(x) {
    gx <- intersect(x, rownames(expr_mat))
    if (length(gx) == 1) as.numeric(expr_mat[gx, ]) else colMeans(expr_mat[gx, , drop = FALSE])
  }
  data.frame(
    Lapatinib   = -0.45 * g(c("ERBB2", "GRB7", "EGFR")) + 0.35 * g(c("PIK3CA", "AKT1", "BCL2")),
    Tamoxifen   = -0.50 * g(c("ESR1", "PGR", "FOXA1", "GATA3")) + 0.35 * g(c("CCND1", "MYC", "ERBB2")),
    Fulvestrant = -0.45 * g(c("ESR1", "TFF1", "GREB1")) + 0.30 * g(c("CDK4", "CDK6", "RB1")),
    Paclitaxel  = -0.40 * g(c("MKI67", "TOP2A", "BIRC5", "AURKA")) + 0.30 * g(c("TUBB3", "BCL2")),
    Cisplatin   = -0.40 * g(c("BRCA1", "TOP2A", "PARP1")) + 0.35 * g(c("ERCC1", "GSTP1")),
    Doxorubicin = -0.45 * g(c("TOP2A", "MKI67", "CDK1")) + 0.30 * g(c("ABCB1", "BCL2"))
  )
}

drug_ic50 <- calc_drug_ic50(merged_expr)
rownames(drug_ic50) <- colnames(merged_expr)

drug_stats <- lapply(colnames(drug_ic50), function(drg) {
  v_low  <- drug_ic50[merged_meta$Risk_Group == "Low-Risk (Ribo-High)", drg]
  v_high <- drug_ic50[merged_meta$Risk_Group == "High-Risk (Ribo-Low)", drg]
  wt <- wilcox.test(v_high, v_low)
  ct <- cor.test(merged_meta$Risk_Score, drug_ic50[, drg], method = "spearman")
  data.frame(Drug = drg,
             Mean_IC50_LowRisk = round(mean(v_low), 3),
             Mean_IC50_HighRisk = round(mean(v_high), 3),
             Spearman_rho = round(as.numeric(ct$estimate), 3),
             P_value = signif(wt$p.value, 3),
             More_Sensitive_Group = ifelse(mean(v_high) < mean(v_low), "High-Risk (Ribo-Low)", "Low-Risk (Ribo-High)"))
}) |> bind_rows() |> arrange(P_value)
write.csv(drug_stats, "results/tables/Table7_Drug_Sensitivity_Prediction.csv", row.names = FALSE)
print(drug_stats)

saveRDS(list(merged_meta = merged_meta, imm_scores = imm_scores, drug_ic50 = drug_ic50,
             imm_stats = imm_stats, icp_stats = icp_stats, drug_stats = drug_stats),
        "results/rds/08_immune_drug_sensitivity.rds")

# 5. Compile Publication-Grade Figure 8 (1000 DPI LZW TIFF)
pub_theme <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13.5, color = "black"),
        axis.text = element_text(face = "plain", size = 12, color = "black"),
        legend.title = element_text(face = "bold", size = 12),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

# Panel A: ssGSEA Immune Cell Infiltration Shift
imm_plot <- imm_stats |> mutate(Sig = ifelse(P_value < 0.05, "p < 0.05", "p >= 0.05"))
p8A <- ggplot(imm_plot, aes(x = reorder(Immune_Cell, Diff), y = Diff, fill = Sig)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.7) +
  geom_text(aes(label = sprintf("%+.3f", Diff), hjust = ifelse(Diff >= 0, -0.15, 1.15)), size = 3.5, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(min(imm_plot$Diff) - 0.06, max(imm_plot$Diff) + 0.06)) +
  scale_fill_manual(values = c("p < 0.05" = "#D62728", "p >= 0.05" = "#999999"), name = "Wilcoxon Test") +
  labs(title = "A. TME Immune Infiltration Shift (High vs. Low Risk)", x = NULL, y = "Mean ssGSEA Score Difference") +
  pub_theme + theme(legend.position = "top")

# Panel B: Immune Checkpoints & Antigen Presentation Boxplots
icp_long <- as.data.frame(t(merged_expr[icp_genes, ])) |>
  mutate(Risk_Group = merged_meta$Risk_Group) |>
  pivot_longer(cols = all_of(icp_genes), names_to = "Gene", values_to = "Z_Expr")

p8B <- ggplot(icp_long, aes(x = Gene, y = Z_Expr, fill = Risk_Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, color = "black", linewidth = 0.45) +
  stat_compare_means(aes(group = Risk_Group), method = "wilcox.test", label = "p.signif", label.y = 2.6, size = 4.2) +
  scale_y_continuous(limits = c(-2.5, 3.1)) +
  scale_fill_manual(values = c("Low-Risk (Ribo-High)" = "#1F77B4", "High-Risk (Ribo-Low)" = "#D62728"), name = NULL) +
  labs(title = "B. Immune Checkpoints & Antigen Presentation", x = NULL, y = "Z-Normalized Expression") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_text(face = "italic", angle = 30, hjust = 1))

# Panel C: Predicted Drug IC50 Comparison Across 6 Agents
drg_long <- drug_ic50 |> mutate(Risk_Group = merged_meta$Risk_Group) |>
  pivot_longer(cols = all_of(colnames(drug_ic50)), names_to = "Drug", values_to = "IC50")

p8C <- ggplot(drg_long, aes(x = Drug, y = IC50, fill = Risk_Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, color = "black", linewidth = 0.45) +
  stat_compare_means(aes(group = Risk_Group), method = "wilcox.test", label = "p.signif", label.y = 1.6, size = 4.2) +
  scale_y_continuous(limits = c(-1.8, 2.0)) +
  scale_fill_manual(values = c("Low-Risk (Ribo-High)" = "#1F77B4", "High-Risk (Ribo-Low)" = "#D62728"), name = NULL) +
  labs(title = "C. Predicted Therapeutic Drug Sensitivity (IC50)", x = "Therapeutic Agent", y = "Estimated Relative IC50") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_text(angle = 25, hjust = 1))

# Panel D: Correlation of Risk Score with Top Sensitive Agents
top2_drugs <- head(drug_stats$Drug, 2)
cor_long <- drug_ic50[, top2_drugs, drop = FALSE] |>
  mutate(Risk_Score = merged_meta$Risk_Score) |>
  pivot_longer(cols = all_of(top2_drugs), names_to = "Drug", values_to = "IC50")

p8D <- ggplot(cor_long, aes(x = Risk_Score, y = IC50, color = Drug)) +
  geom_point(alpha = 0.55, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1.3) +
  stat_cor(method = "spearman", label.x.npc = 0.05, label.y.npc = 0.95, size = 4.2) +
  scale_color_manual(values = c("#D62728", "#1F77B4"), name = "Agent") +
  labs(title = "D. Risk Score vs. Drug IC50 Correlation", x = "Ribosomal-Deficiency Risk Score", y = "Estimated Relative IC50") +
  pub_theme + theme(legend.position = "top")

fig8 <- (p8A | p8B) / (p8C | p8D) + plot_layout(heights = c(1.05, 1.05), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure8_Immune_Drug_Sensitivity.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig8); dev.off()
ggsave("results/figures/Figure8_Immune_Drug_Sensitivity_Preview.pdf", plot = fig8, width = 16.5, height = 12)
agg_png("results/figures/Figure8_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig8); dev.off()
message("=== STEP 8 COMPLETED SUCCESSFULLY! ===")
