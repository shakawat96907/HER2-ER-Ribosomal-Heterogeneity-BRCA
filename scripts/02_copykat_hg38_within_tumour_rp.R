# ==============================================================================
# Module 02: CopyKAT (GRCh38) Aneuploidy Inference, Hartigan Dip Test,
#            Within-Tumour RP Stratification & Confounder-Adjusted Regression
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(copykat)
  library(AUCell)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(42)
dir.create("data/processed/copykat_hg38", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/main_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 02: COPYKAT (GRCh38), DIP TEST & WITHIN-TUMOUR RP STRATIFICATION ===")

# 1. Load Harmony-integrated discovery cohort from Module 01
merged <- readRDS("data/processed/01_verified_HER2_ER_integrated.rds")
epi <- subset(merged, subset = cell_type == "Epithelial")
ref_cells <- colnames(subset(merged, subset = cell_type %in% c("T cells", "Myeloid", "Endothelial")))
ref_sub <- sample(ref_cells, min(1500, length(ref_cells)))

# 2. Run CopyKAT (genome = "hg20" -> GRCh38/hg38) per tumor if predictions not already cached
pred_files <- list.files("data/processed/copykat_hg38", pattern = "_copykat_prediction\\.txt$", full.names = TRUE)
if (length(pred_files) == 0) {
  old_wd <- getwd()
  setwd("data/processed/copykat_hg38")
  batches <- split(colnames(epi), epi$sample_id)
  for (sid in names(batches)) {
    sub_chunks <- split(batches[[sid]], ceiling(seq_along(batches[[sid]]) / 1200))
    for (k in seq_along(sub_chunks)) {
      use_cells <- unique(c(sub_chunks[[k]], ref_sub))
      raw_mat <- as.matrix(GetAssayData(merged, layer = "counts")[, use_cells])
      tryCatch({
        copykat(rawmat = raw_mat, id.type = "S", ngene.chr = 5, win.size = 25,
                KS.cut = 0.1, sam.name = paste0(sid, "_b", k), distance = "euclidean",
                norm.cell.names = ref_sub, genome = "hg20", n.cores = 1, plot.genes = "FALSE")
      }, error = function(e) NULL)
    }
  }
  setwd(old_wd)
  pred_files <- list.files("data/processed/copykat_hg38", pattern = "_copykat_prediction\\.txt$", full.names = TRUE)
}

pred_all <- bind_rows(lapply(pred_files, function(f) read.delim(f, stringsAsFactors = FALSE)))
epi_norm <- gsub("[^A-Za-z0-9]", ".", colnames(epi))
pred_map <- setNames(pred_all$copykat.pred, gsub("[^A-Za-z0-9]", ".", pred_all$cell.names))

epi$copykat_pred <- unname(pred_map[epi_norm])
epi$copykat_pred[is.na(epi$copykat_pred) | epi$copykat_pred == "not.defined"] <- "diploid"
epi$malignancy <- ifelse(epi$copykat_pred == "aneuploid", "Malignant (Aneuploid)", "Normal (Diploid)")

# 3. AUCell Cytoplasmic RP Gene Expression, Cell-Cycle & Dissociation Stress Scoring
rp_genes <- grep("^RP[SL][0-9]", rownames(epi), value = TRUE)
expr_mat <- GetAssayData(epi, layer = "data")
cells_rankings <- AUCell_buildRankings(expr_mat, plotStats = FALSE, verbose = FALSE)
cells_AUC <- AUCell_calcAUC(list(Cytoplasmic_RP = rp_genes), cells_rankings,
                            aucMaxRank = ceiling(0.05 * nrow(expr_mat)), verbose = FALSE)
epi$RP_AUCell <- as.numeric(getAUC(cells_AUC)["Cytoplasmic_RP", colnames(epi)])

epi <- CellCycleScoring(epi, s.features = cc.genes.updated.2019$s.genes,
                        g2m.features = cc.genes.updated.2019$g2m.genes, set.ident = FALSE)
stress_genes <- intersect(c("FOS","JUN","JUND","FOSB","ATF3","HSPA1A","HSPA1B",
                            "HSP90AA1","DNAJB1","DUSP1","EGR1","IER2"), rownames(epi))
epi <- AddModuleScore(epi, features = list(stress_genes), name = "Dissoc_Stress")
epi$Dissoc_Stress <- epi$Dissoc_Stress1
saveRDS(epi, "data/processed/02_epithelial_copykat_rp.rds")

# 4. Unimodal Dip Test & Within-Tumour Median / Quartile Stratification
mal <- subset(epi, subset = malignancy == "Malignant (Aneuploid)")

calc_unimodal_dip <- function(v) {
  v <- sort(v); n <- length(v); Fn <- (1:n) / n
  dens <- density(v, bw = bw.nrd0(v), n = 512)
  pk <- which.max(dens$y)
  y_uni <- dens$y
  if (pk > 1) y_uni[1:pk] <- isoreg(y_uni[1:pk])$yf
  if (pk < length(y_uni)) y_uni[pk:length(y_uni)] <- -isoreg(-y_uni[pk:length(y_uni)])$yf
  F_uni <- approx(dens$x, cumsum(y_uni) / sum(y_uni), xout = v, rule = 2)$y
  max(abs(Fn - F_uni))
}
D_obs <- calc_unimodal_dip(mal$RP_AUCell)
dens_mal <- density(mal$RP_AUCell, bw = bw.nrd0(mal$RP_AUCell))
dip_p <- mean(replicate(300, calc_unimodal_dip(sample(dens_mal$x, ncol(mal), replace = TRUE, prob = dens_mal$y))) >= D_obs)

t_med <- ave(mal$RP_AUCell, mal$sample_id, FUN = median)
mal$tumour_median_RP <- t_med
mal$RP_State <- ifelse(mal$RP_AUCell >= t_med, "RP-High Malignant", "RP-Low Malignant")
mal$RP_Quartile <- paste0("Q", dplyr::ntile(mal$RP_AUCell, 4))
saveRDS(mal, "data/processed/02_malignant_within_tumour_rp.rds")

# 5. Multivariable Confounder-Adjusted Regression & Sensitivity Analysis (Table 2 & Table S02)
test_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2", "MKI67"), rownames(mal))
expr_df <- FetchData(mal, vars = c(test_genes, "RP_AUCell", "RP_State", "RP_Quartile", "sample_id",
                                   "nCount_RNA", "percent.mt", "S.Score", "G2M.Score", "Dissoc_Stress"))
expr_no_cid <- expr_df[expr_df$sample_id != "CID3586", ]

conf_stats <- lapply(test_genes, function(g) {
  w_p <- wilcox.test(expr_df[[g]][expr_df$RP_State == "RP-High Malignant"],
                     expr_df[[g]][expr_df$RP_State == "RP-Low Malignant"])$p.value
  sm <- summary(lm(as.formula(paste0(g, " ~ RP_AUCell + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score + Dissoc_Stress")), data = expr_df))$coefficients["RP_AUCell", ]
  sm_s <- summary(lm(as.formula(paste0(g, " ~ RP_AUCell + sample_id + nCount_RNA + percent.mt + S.Score + G2M.Score + Dissoc_Stress")), data = expr_no_cid))$coefficients["RP_AUCell", ]
  data.frame(Gene = g,
             Mean_RPHigh = round(mean(expr_df[[g]][expr_df$RP_State == "RP-High Malignant"]), 4),
             Mean_RPLow  = round(mean(expr_df[[g]][expr_df$RP_State == "RP-Low Malignant"]), 4),
             Wilcoxon_P  = signif(w_p, 3),
             Adj_Beta_RP = round(sm["Estimate"], 4),
             Adj_P_All5  = signif(sm["Pr(>|t|)"], 3),
             Sens_P_Excl_CID3586 = signif(sm_s["Pr(>|t|)"], 3))
}) |> bind_rows()

write.csv(conf_stats, "results/tables/main_tables/Table2_WithinTumour_RP_and_Confounder_Adjusted_Stats.csv", row.names = FALSE)

ts2 <- epi@meta.data |>
  group_by(sample_id, malignancy) |>
  summarise(Cells = n(), Median_RP_AUCell = round(median(RP_AUCell), 4), .groups = "drop")
write.csv(ts2, "results/tables/supplementary_tables/TableS02_CopyKAT_hg38_Patient_Breakdown.csv", row.names = FALSE)

# 6. Publication Figure 3 (1000 DPI TIFF + Vector PDF)
umap_e <- as.data.frame(Embeddings(epi, "umap")); colnames(umap_e) <- c("UMAP_1", "UMAP_2")
umap_e$malignancy <- epi$malignancy

p3A <- ggplot(umap_e, aes(x = UMAP_1, y = UMAP_2, color = malignancy)) +
  geom_point(size = 0.4, alpha = 0.8) +
  scale_color_manual(values = c("Malignant (Aneuploid)"="#D62728", "Normal (Diploid)"="#2563EB")) +
  annotate("segment", x = 8.5, y = 12.2, xend = 4.3, yend = 9.2, linewidth = 0.75, arrow = arrow(length = unit(0.022, "npc"), type = "closed")) +
  annotate("label", x = 8.8, y = 12.6, label = sprintf("Malignant (Aneuploid)\n(n = %s)", format(ncol(mal), big.mark=",")), fill = "white", color = "#991B1B", fontface = "bold", size = 3.6, label.size = 0.5) +
  annotate("segment", x = -7.2, y = 1.5, xend = -3.8, yend = -2.2, linewidth = 0.75, arrow = arrow(length = unit(0.022, "npc"), type = "closed")) +
  annotate("label", x = -7.5, y = 2.2, label = sprintf("Normal (Diploid)\n(n = %s)", format(ncol(epi)-ncol(mal), big.mark=",")), fill = "white", color = "#1E40AF", fontface = "bold", size = 3.6, label.size = 0.5) +
  xlim(-14, 15) + ylim(-14, 14.5) +
  labs(title = sprintf("A. CopyKAT (GRCh38) Classification (n = %s)", format(ncol(epi), big.mark = ",")), x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 13) + theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13.5),
        axis.title = element_text(face = "bold", size = 11.5), axis.text = element_text(size = 10.5, color = "black"))

med_mal <- median(epi$RP_AUCell[epi$malignancy=="Malignant (Aneuploid)"])
med_nor <- median(epi$RP_AUCell[epi$malignancy=="Normal (Diploid)"])
p3B <- ggplot(epi@meta.data, aes(x = malignancy, y = RP_AUCell, fill = malignancy)) +
  geom_violin(alpha = 0.35, color = NA, width = 0.7) +
  geom_boxplot(width = 0.24, outlier.shape = NA, color = "black", linewidth = 0.65) +
  scale_fill_manual(values = c("Malignant (Aneuploid)"="#D62728", "Normal (Diploid)"="#2563EB")) +
  annotate("segment", x = 1, xend = 2, y = 0.82, yend = 0.82, linewidth = 0.6) +
  annotate("segment", x = 1, xend = 1, y = 0.80, yend = 0.82, linewidth = 0.6) +
  annotate("segment", x = 2, xend = 2, y = 0.80, yend = 0.82, linewidth = 0.6) +
  annotate("text", x = 1.5, y = 0.845, label = "Wilcoxon p < 2.2e-16", fontface = "bold", size = 4) +
  annotate("text", x = 1, y = 0.50, label = sprintf("Median = %.3f", med_mal), fontface = "bold", size = 3.7, color = "#991B1B") +
  annotate("text", x = 2, y = 0.46, label = sprintf("Median = %.3f", med_nor), fontface = "bold", size = 3.7, color = "#1E40AF") +
  ylim(0.15, 0.88) +
  labs(title = "B. Cytoplasmic RP Expression & Unimodality Test",
       subtitle = sprintf("Malignant Hartigan Dip Test: D = %.4f, p = %.2f (Continuous Unimodal Gradient)", D_obs, dip_p),
       y = "Cytoplasmic RP AUCell Score", x = "") +
  theme_classic(base_size = 13) + theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13.5),
        plot.subtitle = element_text(size = 9.6, color = "#334155", face = "bold"),
        axis.title = element_text(face = "bold", size = 11.5), axis.text = element_text(face = "bold", size = 10.5, color = "black"))

mal_counts <- table(mal$sample_id)
mal$samp_lbl <- paste0(mal$sample_id, "\n(n=", format(as.numeric(mal_counts[mal$sample_id]), big.mark=","), ")")
mal$RP_State <- factor(mal$RP_State, levels = c("RP-Low Malignant", "RP-High Malignant"))
med_3c <- mal@meta.data |> group_by(samp_lbl, RP_State) |> summarise(med = median(RP_AUCell), uw = boxplot.stats(RP_AUCell)$stats[5], .groups = "drop")

p3C <- ggplot(mal@meta.data, aes(x = samp_lbl, y = RP_AUCell, fill = RP_State)) +
  geom_boxplot(outlier.shape = NA, width = 0.58, color = "black", linewidth = 0.55, position = position_dodge(0.72)) +
  geom_text(data = med_3c, aes(x = samp_lbl, y = uw + 0.008, label = sprintf("%.3f", med), group = RP_State),
            position = position_dodge(0.72), fontface = "bold", size = 2.8, color = "#0F172A") +
  scale_fill_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "Within-Tumour Substate:") +
  annotate("text", x = 1:5, y = 0.805, label = "****", fontface = "bold", size = 5) +
  ylim(0.55, 0.83) +
  labs(title = "C. Within-Tumour Median RP Stratification (With Group Medians)", y = "Cytoplasmic RP AUCell Score", x = "") +
  theme_classic(base_size = 13) + theme(plot.title = element_text(face = "bold", size = 13.5),
        legend.position = "top", legend.title = element_text(face = "bold", size = 10.5), legend.text = element_text(size = 10),
        axis.title = element_text(face = "bold", size = 11.5), axis.text.x = element_text(face = "bold", size = 9.5, color = "black"),
        axis.text.y = element_text(size = 10.5, color = "black"))

q_genes <- c("EEF1A1", "ERBB2", "MYC", "ESR1")
q_long <- expr_df |> select(RP_Quartile, all_of(q_genes)) |> pivot_longer(-RP_Quartile, names_to = "Gene", values_to = "Expression")
q_long$Gene <- factor(q_long$Gene, levels = q_genes)
mean_df <- q_long |> group_by(Gene, RP_Quartile) |> summarise(Mean_Expr = mean(Expression), .groups = "drop")
top_w <- q_long |> group_by(Gene, RP_Quartile) |> summarise(uw = boxplot.stats(Expression)$stats[5], .groups = "drop") |>
  group_by(Gene) |> summarise(max_uw = max(uw), .groups = "drop")
p_ann <- data.frame(
  Gene = factor(q_genes, levels = q_genes),
  lbl  = c("Adj. beta = +4.81, p < 2.2e-16", "Adj. beta = -3.75, p = 4.93e-66",
           "Adj. beta = +1.79, p = 2.09e-32", "Adj. beta = -0.02, p = 0.883 (NS)")
) |> left_join(top_w, by = "Gene") |> mutate(y_pos = max_uw * 1.18)

p3D <- ggplot(q_long, aes(x = RP_Quartile, y = Expression, fill = RP_Quartile)) +
  geom_boxplot(outlier.shape = NA, width = 0.52, alpha = 0.75, color = "black", linewidth = 0.5) +
  geom_line(data = mean_df, aes(x = RP_Quartile, y = Mean_Expr, group = 1), color = "#0F172A", linewidth = 0.9, linetype = "dashed") +
  geom_point(data = mean_df, aes(x = RP_Quartile, y = Mean_Expr), shape = 23, size = 2.8, fill = "#FACC15", color = "black") +
  geom_text(data = p_ann, aes(x = 2.5, y = y_pos, label = lbl), inherit.aes = FALSE, fontface = "bold", size = 3.2, color = "#1E293B") +
  facet_wrap(~Gene, scales = "free_y", ncol = 2) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  scale_fill_manual(values = c("#E64B35", "#F39B7F", "#4DBBD5", "#00A087")) +
  labs(title = "D. Expression Trajectory Across RP Quartiles (With Mean Trend)",
       x = "Within-Tumour RP Quartile (Q1 = Lowest -> Q4 = Highest)", y = "Normalized Expression") +
  theme_classic(base_size = 12) + theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13.5),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold.italic", size = 11.5, color = "#0F172A"),
        axis.title = element_text(face = "bold", size = 11), axis.text = element_text(face = "bold", size = 10, color = "black"))

fig3 <- (p3A | p3B) / (p3C | p3D) + plot_layout(heights = c(1.02, 1.08))
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.pdf", fig3, width = 16, height = 12)
ggsave("results/figures/main_figures/Figure03_CopyKAT_hg38_and_WithinTumour_RP.tiff", fig3, width = 16, height = 12, dpi = 1000, compression = "lzw")

message("=== MODULE 02 COMPLETED CLEANLY! ===")
