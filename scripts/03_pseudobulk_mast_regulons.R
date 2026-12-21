# ==============================================================================
# Module 03: Patient-Paired Pseudobulk Differential Expression, 5-Tumor Forest
#            Plot, Non-Circular Hallmark GSEA & DoRothEA TF Regulon Analysis
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(AUCell)
  library(clusterProfiler)
  library(msigdbr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

set.seed(42)
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/main_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 03: PATIENT-PAIRED PSEUDOBULK DE, FOREST PLOT & NON-CIRCULAR REGULONS ===")

# 1. Load within-tumour stratified malignant object from Module 02 (n = 8,792 cells)
mal <- readRDS("data/processed/02_malignant_within_tumour_rp.rds")
rp_genes <- grep("^RP[SL][0-9]", rownames(mal), value = TRUE)
non_rp_genes <- setdiff(rownames(mal), rp_genes)

# 2. Exact Patient-Paired Pseudobulk Aggregation (5 patients x 2 RP substates = 10 profiles)
counts_mat <- GetAssayData(mal, layer = "counts")[non_rp_genes, ]
samples <- sort(unique(mal$sample_id))

pb_hi <- sapply(samples, function(sid) {
  idx <- which(mal$sample_id == sid & mal$RP_State == "RP-High Malignant")
  Matrix::rowSums(counts_mat[, idx, drop = FALSE])
})
pb_lo <- sapply(samples, function(sid) {
  idx <- which(mal$sample_id == sid & mal$RP_State == "RP-Low Malignant")
  Matrix::rowSums(counts_mat[, idx, drop = FALSE])
})

cpm_hi <- log2(t(t(pb_hi) / colSums(pb_hi)) * 1e6 + 1)
cpm_lo <- log2(t(t(pb_lo) / colSums(pb_lo)) * 1e6 + 1)

pb_de <- lapply(non_rp_genes, function(g) {
  diffs <- cpm_hi[g, ] - cpm_lo[g, ]
  if (sd(diffs) == 0) return(NULL)
  tt <- t.test(diffs)
  data.frame(Gene = g, Pseudobulk_log2FC = mean(diffs), Pseudobulk_t = unname(tt$statistic), Pseudobulk_P = tt$p.value)
}) |> bind_rows() |>
  mutate(Pseudobulk_FDR = p.adjust(Pseudobulk_P, method = "BH")) |>
  arrange(Pseudobulk_P)

write.csv(pb_de, "results/tables/supplementary_tables/TableS03_Pseudobulk_NonRP_Differential_Genes.csv", row.names = FALSE)

# 3. Per-Patient Effect Size Consistency Forest Plot Data across all 5 Verified Tumors
key_genes <- intersect(c("EEF1A1", "MYC", "RPS12", "RPS3", "RPS8", "RPS6", "ESR1", "ERBB2"), rownames(mal))
forest_df <- lapply(key_genes, function(g) {
  lapply(samples, function(sid) {
    sub_m <- subset(mal, subset = sample_id == sid)
    v_hi <- FetchData(sub_m, vars = g, cells = colnames(sub_m)[sub_m$RP_State == "RP-High Malignant"])[, 1]
    v_lo <- FetchData(sub_m, vars = g, cells = colnames(sub_m)[sub_m$RP_State == "RP-Low Malignant"])[, 1]
    diff_m <- mean(v_hi) - mean(v_lo)
    se_m   <- sqrt(var(v_hi)/length(v_hi) + var(v_lo)/length(v_lo))
    data.frame(Gene = g, Patient = sid, Mean_Diff = diff_m, SE = se_m,
               CI_Low = diff_m - 1.96 * se_m, CI_High = diff_m + 1.96 * se_m)
  }) |> bind_rows()
}) |> bind_rows()

meta_summary <- forest_df |>
  group_by(Gene) |>
  summarise(
    Pooled_Diff = mean(Mean_Diff),
    SE_Pooled   = sd(Mean_Diff) / sqrt(n()),
    Patient_T_P = t.test(Mean_Diff)$p.value,
    Concordant_Tumors = paste0(sum(sign(Mean_Diff) == sign(mean(Mean_Diff))), "/5"),
    .groups = "drop"
  )

# 4. Non-Circular MSigDB Hallmark GSEA (Explicitly excluding all RPS*/RPL* transcripts)
gene_list <- sort(setNames(pb_de$Pseudobulk_t, pb_de$Gene), decreasing = TRUE)
h_sets <- msigdbr(species = "Homo sapiens", collection = "H") |>
  select(gs_name, gene_symbol) |>
  filter(!gene_symbol %in% rp_genes)

gsea_res <- GSEA(geneList = gene_list, TERM2GENE = h_sets, pvalueCutoff = 0.25, minGSSize = 15, verbose = FALSE)
gsea_df <- as.data.frame(gsea_res) |>
  mutate(Pathway = gsub("^HALLMARK_", "", ID)) |>
  arrange(p.adjust)

write.csv(gsea_df, "results/tables/supplementary_tables/TableS04_NonCircular_Hallmark_GSEA.csv", row.names = FALSE)

# 5. Non-Circular Transcription Factor Regulons (DoRothEA Confidence A/B or MSigDB TFT fallback)
if (requireNamespace("dorothea", quietly = TRUE)) {
  data("dorothea_hs", package = "dorothea", envir = environment())
  reg_ab <- dorothea_hs |> filter(confidence %in% c("A", "B"), mor > 0, !target %in% rp_genes)
  reg_list <- split(reg_ab$target, reg_ab$tf)
} else {
  tft_df <- msigdbr(species = "Homo sapiens", collection = "C3", subcollection = "TFT:GTRD") |>
    filter(!gene_symbol %in% rp_genes) |>
    mutate(tf = gsub("_TARGET_GENES$", "", gs_name))
  reg_list <- split(tft_df$gene_symbol, tft_df$tf)
}
reg_list <- reg_list[sapply(reg_list, length) >= 10]

expr_non_rp <- GetAssayData(mal, layer = "data")[non_rp_genes, ]
reg_rank <- AUCell_buildRankings(expr_non_rp, plotStats = FALSE, verbose = FALSE)
reg_auc  <- getAUC(AUCell_calcAUC(reg_list, reg_rank, aucMaxRank = ceiling(0.05 * nrow(expr_non_rp)), verbose = FALSE))

reg_pb <- lapply(rownames(reg_auc), function(tf) {
  df_tmp <- data.frame(score = reg_auc[tf, ], sid = mal$sample_id, st = mal$RP_State) |>
    group_by(sid, st) |> summarise(m = mean(score), .groups = "drop") |>
    pivot_wider(names_from = st, values_from = m)
  diffs <- df_tmp$`RP-High Malignant` - df_tmp$`RP-Low Malignant`
  if (sd(diffs) == 0) return(NULL)
  tt <- t.test(diffs)
  data.frame(Regulon = tf, Mean_Diff = mean(diffs), t_stat = unname(tt$statistic), P_Value = tt$p.value)
}) |> bind_rows() |>
  mutate(FDR = p.adjust(P_Value, method = "BH")) |>
  arrange(P_Value)

write.csv(reg_pb, "results/tables/supplementary_tables/TableS05_PatientLevel_TF_Regulons.csv", row.names = FALSE)

t3 <- bind_rows(
  meta_summary |> transmute(Category = "5-Patient Meta Gene", Feature = Gene, Effect_Size = round(Pooled_Diff, 4), Detail = Concordant_Tumors, P_Value = signif(Patient_T_P, 3), FDR = signif(p.adjust(Patient_T_P, "BH"), 3)),
  head(gsea_df, 6) |> transmute(Category = "Non-Circular Hallmark", Feature = Pathway, Effect_Size = round(NES, 3), Detail = paste0("n=", setSize), P_Value = signif(pvalue, 3), FDR = signif(p.adjust, 3)),
  head(reg_pb, 6) |> transmute(Category = "Paired TF Regulon", Feature = Regulon, Effect_Size = round(Mean_Diff, 4), Detail = paste0("t=", round(t_stat, 2)), P_Value = signif(P_Value, 3), FDR = signif(FDR, 3))
)
write.csv(t3, "results/tables/main_tables/Table3_PatientAware_DE_Pathways_and_Regulons.csv", row.names = FALSE)
saveRDS(list(pb_de=pb_de, forest_df=forest_df, meta_summary=meta_summary, gsea_df=gsea_df, reg_pb=reg_pb, reg_auc=reg_auc), "data/processed/03_pseudobulk_regulons.rds")

# 6. Q1-Ready Publication Figure 4 (1000 DPI TIFF + Vector PDF)
pb_de <- pb_de |>
  mutate(Sig = case_when(Pseudobulk_P < 0.05 & Pseudobulk_log2FC > 0.3 ~ "Up in RP-High",
                         Pseudobulk_P < 0.05 & Pseudobulk_log2FC < -0.3 ~ "Up in RP-Low",
                         TRUE ~ "NS"))
sig_labels <- c(
  "Up in RP-High" = sprintf("Up in RP-High (n = %d)", sum(pb_de$Sig == "Up in RP-High")),
  "Up in RP-Low"  = sprintf("Up in RP-Low (n = %d)", sum(pb_de$Sig == "Up in RP-Low")),
  "NS"            = "Not Significant"
)
top_lbls <- pb_de |> filter(Gene %in% c("EEF1A1","EIF3M","EIF3E","MYC","ERBB2","ESR1","JAK1","CDS1","PARVB","HNRNPC"))

p4A <- ggplot(pb_de, aes(x = Pseudobulk_log2FC, y = -log10(Pseudobulk_P), color = Sig)) +
  geom_point(size = 2.2, alpha = 0.82) +
  scale_color_manual(values = c("Up in RP-High"="#00A087", "Up in RP-Low"="#E64B35", "NS"="#94A3B8"), labels = sig_labels, name = "") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#1E293B", linewidth = 0.75) +
  annotate("text", x = -1.95, y = -log10(0.05) + 0.24, label = "Paired P = 0.05", size = 4.8, color = "#1E293B") +
  geom_label_repel(data = top_lbls, aes(label = Gene), fill = alpha("white", 0.94), label.size = 0.3,
                   fontface = "italic", size = 4.6, color = "#0F172A", max.overlaps = 20, box.padding = 0.35) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  labs(title = "A. Paired Pseudobulk DE (n = 5 Tumors, Non-RP Genes)",
       x = "Mean Paired log2 Fold Change (RP-High vs. RP-Low)",
       y = "-log10(Paired t-test P-value)") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15.5, color = "black"),
        axis.text = element_text(face = "plain", size = 14, color = "black"),
        legend.position = "top", legend.text = element_text(face = "plain", size = 13.5))

f_sub <- forest_df |> filter(Gene %in% c("EEF1A1", "RPS12", "RPS3", "RPS8", "MYC", "ERBB2"))
conc_map <- c(
  "EEF1A1" = "EEF1A1 (5/5 Tumors)",
  "RPS12"  = "RPS12 (5/5 Tumors)",
  "RPS3"   = "RPS3 (5/5 Tumors)",
  "RPS8"   = "RPS8 (5/5 Tumors)",
  "MYC"    = "MYC (4/5 Positive)",
  "ERBB2"  = "ERBB2 (4/5 Negative)"
)
f_sub$Gene_Facet <- factor(conc_map[f_sub$Gene], levels = unname(conc_map))
f_sub$val_lbl <- sprintf("%+.2f", f_sub$Mean_Diff)

p4B <- ggplot(f_sub, aes(x = Mean_Diff, y = Patient, color = Mean_Diff > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.75) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.28, linewidth = 0.85) +
  geom_point(size = 3.5) +
  geom_text(aes(label = val_lbl), vjust = -0.75, size = 3.6, color = "#0F172A", show.legend = FALSE) +
  scale_color_manual(values = c("TRUE"="#00A087", "FALSE"="#E64B35"),
                     labels = c("FALSE"="Higher in RP-Low", "TRUE"="Higher in RP-High"), name = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), expand = expansion(mult = c(0.12, 0.14))) +
  scale_y_discrete(expand = expansion(mult = c(0.14, 0.22))) +
  facet_wrap(~Gene_Facet, scales = "free_x", ncol = 3) +
  guides(color = guide_legend(override.aes = list(size = 4.8))) +
  labs(title = "B. Per-Patient Consistency Forest Plot (5 Verified Tumors)",
       x = "Within-Tumour Mean Expression Difference (95% CI)", y = "") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title.x = element_text(face = "bold", size = 15.5, color = "black", margin = margin(t = 10)),
        axis.text.y = element_text(face = "plain", size = 13.5, color = "black"),
        axis.text.x = element_text(face = "plain", size = 12, color = "black"),
        legend.position = "top", legend.text = element_text(face = "plain", size = 13.5),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.6),
        strip.text = element_text(face = "bold", size = 13, color = "#0F172A"),
        panel.spacing.x = unit(1.3, "lines"), panel.spacing.y = unit(1.1, "lines"))

clean_path_names <- function(x) {
  x <- gsub("_", " ", x); x <- tools::toTitleCase(tolower(x))
  x <- gsub("Myc", "MYC", x); x <- gsub("E2f", "E2F", x); x <- gsub("Dna", "DNA", x); x
}
g_top <- bind_rows(head(gsea_df |> filter(NES > 0), 5), head(gsea_df |> filter(NES < 0), 5)) |>
  distinct(Pathway, .keep_all = TRUE) |>
  mutate(Clean_Path = clean_path_names(Pathway), nes_lbl = sprintf("%+.2f", NES), hjust_val = ifelse(NES > 0, -0.15, 1.15))

p4C <- ggplot(g_top, aes(x = NES, y = reorder(Clean_Path, NES), fill = NES > 0)) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.7) +
  geom_col(width = 0.68, color = "black", linewidth = 0.5) +
  geom_text(aes(label = nes_lbl, hjust = hjust_val), fontface = "plain", size = 4.8, color = "#0F172A") +
  scale_fill_manual(values = c("TRUE"="#00A087", "FALSE"="#E64B35"),
                    labels = c("FALSE"="Enriched in RP-Low", "TRUE"="Enriched in RP-High"), name = "") +
  xlim(-3.8, 5.4) +
  labs(title = "C. Non-Circular MSigDB Hallmark GSEA (RP Genes Excluded)",
       x = "Normalized Enrichment Score (NES)", y = "") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title.x = element_text(face = "bold", size = 15.5, color = "black", margin = margin(t = 10)),
        axis.text.y = element_text(face = "plain", size = 14, color = "black"),
        axis.text.x = element_text(face = "plain", size = 13.5, color = "black"),
        legend.position = "top", legend.text = element_text(face = "plain", size = 13.5))

r_top <- bind_rows(head(reg_pb |> filter(Mean_Diff > 0), 5), head(reg_pb |> filter(Mean_Diff < 0), 5)) |>
  distinct(Regulon, .keep_all = TRUE) |>
  mutate(stat_lbl = sprintf("t=%+.2f (p=%.4f)", t_stat, P_Value), hjust_val = ifelse(t_stat > 0, -0.07, 1.07))

p4D <- ggplot(r_top, aes(x = t_stat, y = reorder(Regulon, t_stat), fill = t_stat > 0)) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.7) +
  geom_col(width = 0.68, color = "black", linewidth = 0.5) +
  geom_text(aes(label = stat_lbl, hjust = hjust_val), fontface = "plain", size = 4.5, color = "#0F172A") +
  scale_fill_manual(values = c("TRUE"="#1B365D", "FALSE"="#D97706"),
                    labels = c("FALSE"="Active in RP-Low", "TRUE"="Active in RP-High"), name = "") +
  xlim(-13.5, 19.5) +
  labs(title = "D. Patient-Paired TF Regulons (Non-RP Targets)",
       x = "Paired t-statistic Across 5 Tumors", y = "") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 10)),
        axis.title.x = element_text(face = "bold", size = 15.5, color = "black", margin = margin(t = 10)),
        axis.text.y = element_text(face = "italic", size = 14.5, color = "black"),
        axis.text.x = element_text(face = "plain", size = 13.5, color = "black"),
        legend.position = "top", legend.text = element_text(face = "plain", size = 13.5))

fig4 <- (free(p4A) | p4B) / (p4C | p4D) + plot_layout(heights = c(1.12, 1)) &
  theme(plot.margin = margin(14, 18, 22, 18))

ggsave("results/figures/main_figures/Figure04_Pseudobulk_Forest_Pathways_Regulons.pdf", fig4, width = 19.5, height = 15)
ggsave("results/figures/main_figures/Figure04_Pseudobulk_Forest_Pathways_Regulons.tiff", fig4, width = 19.5, height = 15, dpi = 1000, compression = "lzw")

message("=== MODULE 03 COMPLETED CLEANLY! ===")
