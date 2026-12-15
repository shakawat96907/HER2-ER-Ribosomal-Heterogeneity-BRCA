m <- paste0("https://cloud.", "r-project.org")
for (pkg in c("msigdbr", "ggrepel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, repos = m, type = "binary")
}
if (!requireNamespace("dorothea", quietly = TRUE)) {
  BiocManager::install("dorothea", update = FALSE, ask = FALSE)
}

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(clusterProfiler); library(org.Hs.eg.db); library(msigdbr); library(dorothea)
  library(AUCell); library(ggrepel); library(ragg)
})
set.seed(42)

message("=== 1. Loading Step 2 Malignant Seurat Object ===")
epi_obj <- readRDS("results/rds/02_epithelial_copykat_ribo.rds")
malig_obj <- subset(epi_obj, subset = Malignant_State == "Malignant")
rm(epi_obj); gc()
message("Total Malignant cells loaded: ", ncol(malig_obj))

# 2. Differential Expression: Ribo-High vs Ribo-Low Malignant
Idents(malig_obj) <- "Ribo_Subtype"
ribo_degs <- FindMarkers(malig_obj, ident.1 = "Ribo-High Malignant", ident.2 = "Ribo-Low Malignant",
                         min.pct = 0.1, logfc.threshold = 0.1, verbose = FALSE)
ribo_degs$Gene <- rownames(ribo_degs)
write.csv(ribo_degs, "results/tables/TableS5_RiboHigh_vs_RiboLow_DEGs.csv", row.names = FALSE)

# 3. GSEA on MSigDB Hallmark Pathways
gene_list <- ribo_degs$avg_log2FC
names(gene_list) <- ribo_degs$Gene
gene_list <- sort(gene_list, decreasing = TRUE)

h_sets <- msigdbr(species = "Homo sapiens", category = "H") |> dplyr::select(gs_name, gene_symbol)
gsea_h <- GSEA(geneList = gene_list, TERM2GENE = h_sets, pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE, seed = 42)
gsea_df <- as.data.frame(gsea_h)
gsea_df$Pathway <- gsub("^HALLMARK_", "", gsea_df$Description) |> gsub("_", " ", x = _)
write.csv(gsea_df, "results/tables/Table3_RiboHigh_vs_RiboLow_Hallmark_GSEA.csv", row.names = FALSE)
print(head(gsea_df[, c("Pathway", "NES", "p.adjust", "setSize")], 12))
# 4. Validated Human TF-Target Regulon Inference (DoRothEA Confidence A & B + AUCell)
data(dorothea_hs, package = "dorothea")
regulons <- dorothea_hs |>
  filter(confidence %in% c("A", "B") & mor > 0) |>
  group_by(tf) |>
  filter(n() >= 10) |>
  summarise(targets = list(unique(target)), .groups = "drop")

tf_list <- setNames(regulons$targets, regulons$tf)
message("Total validated human TF regulons evaluated: ", length(tf_list))

expr_mat <- GetAssayData(malig_obj, assay = "RNA", layer = "data")
ranks <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
tf_auc <- AUCell_calcAUC(tf_list, ranks, verbose = FALSE)
auc_mat <- getAUC(tf_auc)

# Wilcoxon test on TF Regulon Activity between Ribo-High and Ribo-Low
high_cells <- colnames(malig_obj)[malig_obj$Ribo_Subtype == "Ribo-High Malignant"]
low_cells  <- colnames(malig_obj)[malig_obj$Ribo_Subtype == "Ribo-Low Malignant"]

tf_stats <- lapply(rownames(auc_mat), function(tf) {
  v1 <- auc_mat[tf, high_cells]
  v2 <- auc_mat[tf, low_cells]
  wt <- wilcox.test(v1, v2)
  data.frame(TF = tf, Mean_RiboHigh = round(mean(v1), 4), Mean_RiboLow = round(mean(v2), 4),
             Diff = round(mean(v1) - mean(v2), 4), P_val = wt$p.value)
}) |> bind_rows()
tf_stats$P_adj <- p.adjust(tf_stats$P_val, method = "BH")
tf_stats <- tf_stats |> arrange(desc(abs(Diff)))
write.csv(tf_stats, "results/tables/TableS6_TF_Regulon_Activity.csv", row.names = FALSE)
print(head(tf_stats, 12))

saveRDS(list(malig_obj = malig_obj, auc_mat = auc_mat, tf_stats = tf_stats, gsea_df = gsea_df), "results/rds/03_malignant_pathways_regulons.rds")

# 5. Publication-Grade Figure 4 (1000 DPI LZW TIFF)
pub_theme <- theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 14.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13, color = "black"),
        axis.text = element_text(face = "plain", size = 12, color = "black"),
        legend.title = element_text(face = "bold", size = 12),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.8, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

# Panel A: Volcano Plot (Ribo-High vs Ribo-Low)
vol_df <- ribo_degs |>
  mutate(NegLogP = -log10(pmax(p_val_adj, 1e-300)),
         State = case_when(p_val_adj < 0.05 & avg_log2FC > 0.25 ~ "Up in Ribo-High",
                           p_val_adj < 0.05 & avg_log2FC < -0.25 ~ "Up in Ribo-Low",
                           TRUE ~ "Not Significant"))
top_labels <- c(head(vol_df |> filter(State == "Up in Ribo-High" & !grepl("^RP[SL]", Gene)) |> arrange(p_val_adj) |> pull(Gene), 8),
                head(vol_df |> filter(State == "Up in Ribo-Low") |> arrange(p_val_adj) |> pull(Gene), 8),
                intersect(c("MYC", "ESR1", "ERBB2", "RPS6", "RPL19"), vol_df$Gene)) |> unique()

p4A <- ggplot(vol_df, aes(x = avg_log2FC, y = NegLogP, color = State)) +
  geom_point(alpha = 0.7, size = 1.6) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
  geom_text_repel(data = subset(vol_df, Gene %in% top_labels), aes(label = Gene),
                  size = 3.5, fontface = "italic", color = "black", max.overlaps = 25) +
  scale_color_manual(values = c("Up in Ribo-High" = "#D62728", "Up in Ribo-Low" = "#1F77B4", "Not Significant" = "grey75"), name = NULL) +
  labs(title = "A. Transcriptional Reprogramming (Ribo-High vs. Ribo-Low)", x = "Average Log2 Fold Change", y = "-Log10 Adjusted P-value") +
  pub_theme + theme(legend.position = "top")

# Panel B: Hallmark GSEA Diverging NES Barplot
top_gsea <- bind_rows(gsea_df |> filter(NES > 0) |> arrange(desc(NES)) |> head(6),
                      gsea_df |> filter(NES < 0) |> arrange(NES) |> head(6)) |>
  mutate(Direction = ifelse(NES > 0, "Enriched in Ribo-High", "Enriched in Ribo-Low"))

p4B <- ggplot(top_gsea, aes(x = reorder(Pathway, NES), y = NES, fill = Direction)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.5) +
  coord_flip() +
  scale_fill_manual(values = c("Enriched in Ribo-High" = "#D62728", "Enriched in Ribo-Low" = "#1F77B4"), name = NULL) +
  labs(title = "B. MSigDB Hallmark Pathway Enrichment (GSEA)", x = NULL, y = "Normalized Enrichment Score (NES)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(size = 10.5))

# Panel C: Top Divergent TF Regulon Activity Comparison (Dot/Bar Comparison)
top_tfs <- tf_stats |> filter(P_adj < 0.05) |> head(12) |>
  mutate(Enriched = ifelse(Diff > 0, "Ribo-High Active", "Ribo-Low Active"))

p4C <- ggplot(top_tfs, aes(x = reorder(TF, Diff), y = Diff, fill = Enriched)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  coord_flip() +
  scale_fill_manual(values = c("Ribo-High Active" = "#D62728", "Ribo-Low Active" = "#1F77B4"), name = NULL) +
  labs(title = "C. Differential TF Regulon Activity (DoRothEA-AUCell)", x = "Transcription Factor Regulon", y = "Mean AUCell Activity Shift (Ribo-High - Ribo-Low)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 11.5))

# Panel D: Violin comparison of top 4 representative regulons
rep_tfs <- head(top_tfs$TF, 4)
tf_vln <- as.data.frame(t(auc_mat[rep_tfs, , drop = FALSE]))
tf_vln$Subtype <- malig_obj$Ribo_Subtype
tf_vln_long <- tf_vln |> pivot_longer(cols = all_of(rep_tfs), names_to = "Regulon", values_to = "Activity")
tf_vln_long$Regulon <- factor(tf_vln_long$Regulon, levels = rep_tfs)

p4D <- ggplot(tf_vln_long, aes(x = Subtype, y = Activity, fill = Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.5) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  facet_wrap(~Regulon, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Ribo-High Malignant" = "#D62728", "Ribo-Low Malignant" = "#1F77B4")) +
  scale_x_discrete(labels = c("Ribo-High", "Ribo-Low")) +
  labs(title = "D. Key Regulon Activity Distributions", x = "Malignant Subpopulation", y = "Regulon AUCell Score") +
  pub_theme + theme(strip.text = element_text(face = "italic", size = 12.5), axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")

fig4 <- (p4A | p4B) / (p4C | p4D) + plot_layout(heights = c(1.08, 1.05), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure4_Pathways_Regulons.tiff", width = 15.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig4); dev.off()
ggsave("results/figures/Figure4_Pathways_Regulons_Preview.pdf", plot = fig4, width = 15.5, height = 12)
agg_png("results/figures/Figure4_Word.png", width = 15.5, height = 12, units = "in", res = 300); print(fig4); dev.off()
message("=== STEP 3 COMPLETED SUCCESSFULLY! ===")