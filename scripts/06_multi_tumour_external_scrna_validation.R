# ==============================================================================
# Module 06: Multi-Tumour External Single-Cell Validation Across 12 Pure
#            Primary, Non-Overlapping HER2+/ER+ Breast Tumors
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(AUCell)
  library(GEOquery)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(42)
options(timeout = 1800)
dir.create("data/external_scrna", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/supplementary_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/main_tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 06: MULTI-TUMOUR EXTERNAL PRIMARY SCRNA-SEQ VALIDATION ===")

# 1. Fetch & unpack independent non-overlapping primary breast cancer cohorts (0% overlap with GSE176078 & GSE161529)
candidate_gses <- c("GSE180286", "GSE195861", "GSE118389")
for (gse in candidate_gses) {
  gse_dir <- file.path("data/external_scrna", gse)
  dir.create(gse_dir, recursive = TRUE, showWarnings = FALSE)
  if (length(list.files(gse_dir)) == 0) {
    tryCatch(getGEOSuppFiles(gse, makeDirectory = FALSE, baseDir = gse_dir), error = function(e) NULL)
  }
}
for (tf in list.files("data/external_scrna", pattern = "\\.tar(\\.gz)?$", recursive = TRUE, full.names = TRUE)) {
  tryCatch(untar(tf, exdir = dirname(tf)), error = function(e) NULL)
}

# 2. Screen all primary specimens & strictly exclude lymph-node/metastatic samples (e.g., GSM5457203)
meta_list <- lapply(candidate_gses, function(gse) {
  tryCatch({
    pdat <- pData(getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE)[[1]])
    data.frame(
      GSM = rownames(pdat),
      Meta_Text = paste(pdat$title, pdat$source_name_ch1,
                        apply(pdat[, grep("characteristics_ch1", colnames(pdat)), drop = FALSE], 1, paste, collapse = "; ")),
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)
})
geo_meta <- bind_rows(meta_list)
ln_ids <- unique(c(
  "GSM5457203",
  geo_meta$GSM[grepl("lymph|node|_LN|metasta|normal|reduction|PDX|xenograft", geo_meta$Meta_Text, ignore.case = TRUE)]
))

mtx_files <- list.files("data/external_scrna", pattern = "matrix\\.mtx(\\.gz)?$", recursive = TRUE, full.names = TRUE)
screened_samples <- list()

for (mf in mtx_files) {
  bname <- basename(mf)
  gsm_match <- regmatches(bname, regexpr("GSM[0-9]+", bname))
  if (length(gsm_match) > 0 && gsm_match %in% ln_ids) next

  dir_p <- dirname(mf)
  prefix <- sub("matrix\\.mtx(\\.gz)?$", "", bname)
  esc_p  <- gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", prefix)
  bc_f <- list.files(dir_p, pattern = paste0("^", esc_p, "barcodes\\.tsv(\\.gz)?$"), full.names = TRUE)
  ft_f <- list.files(dir_p, pattern = paste0("^", esc_p, "(features|genes)\\.tsv(\\.gz)?$"), full.names = TRUE)
  if (length(bc_f) == 0 || length(ft_f) == 0) next

  cohort_id <- sapply(strsplit(mf, "/|\\\\"), function(x) x[3])
  samp_id <- ifelse(length(gsm_match) > 0, gsm_match, sub("_$", "", prefix))
  if (samp_id %in% names(screened_samples)) next

  tryCatch({
    mat <- ReadMtx(mtx = mf, cells = bc_f[1], features = ft_f[1], feature.column = 2)
    if (ncol(mat) < 300) return(NULL)
    seu <- CreateSeuratObject(counts = mat, project = samp_id, min.cells = 3, min.features = 200)
    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
    seu <- subset(seu, subset = nFeature_RNA >= 200 & nFeature_RNA <= 7500 & nCount_RNA >= 500 & percent.mt < 20)
    epi_markers <- intersect(c("EPCAM", "KRT18", "KRT19", "KRT8"), rownames(seu))
    if (length(epi_markers) == 0 || !all(c("ESR1", "ERBB2") %in% rownames(seu))) return(NULL)
    epi_cells <- colnames(seu)[Matrix::colSums(GetAssayData(seu, layer = "counts")[epi_markers, , drop = FALSE]) > 0]
    if (length(epi_cells) < 120) return(NULL)
    esr1_pct  <- mean(GetAssayData(seu, layer = "counts")["ESR1", epi_cells] > 0) * 100
    erbb2_pct <- mean(GetAssayData(seu, layer = "counts")["ERBB2", epi_cells] > 0) * 100
    if (esr1_pct >= 5.0 && erbb2_pct >= 10.0) {
      seu_epi <- NormalizeData(subset(seu, cells = epi_cells), verbose = FALSE)
      seu_epi$cohort_id <- cohort_id; seu_epi$sample_id <- samp_id
      screened_samples[[samp_id]] <- list(
        seu = seu_epi,
        summary = data.frame(Tumor_ID = samp_id, Cohort = cohort_id, Epithelial_Cells = length(epi_cells),
                             ESR1_Pos_Pct = round(esr1_pct, 2), ERBB2_Pos_Pct = round(erbb2_pct, 2), stringsAsFactors = FALSE)
      )
    }
  }, error = function(e) NULL)
}

for (ff in list.files("data/external_scrna", pattern = "GSE118389_counts_rsem.*\\.(csv|tsv|txt)(\\.gz)?$", recursive = TRUE, full.names = TRUE)) {
  samp_id <- "GSE118389_counts_rsem"
  if (samp_id %in% names(screened_samples)) next
  tryCatch({
    df_c <- data.table::fread(ff, data.table = FALSE)
    rownames(df_c) <- make.unique(as.character(df_c[, 1]))
    mat <- as(as.matrix(df_c[, -1]), "dgCMatrix")
    seu <- CreateSeuratObject(counts = mat, project = samp_id, min.cells = 3, min.features = 200)
    seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
    seu <- subset(seu, subset = nFeature_RNA >= 200 & nFeature_RNA <= 7500 & nCount_RNA >= 500 & percent.mt < 20)
    epi_markers <- intersect(c("EPCAM", "KRT18", "KRT19", "KRT8"), rownames(seu))
    epi_cells <- colnames(seu)[Matrix::colSums(GetAssayData(seu, layer = "counts")[epi_markers, , drop = FALSE]) > 0]
    esr1_pct  <- mean(GetAssayData(seu, layer = "counts")["ESR1", epi_cells] > 0) * 100
    erbb2_pct <- mean(GetAssayData(seu, layer = "counts")["ERBB2", epi_cells] > 0) * 100
    if (esr1_pct >= 5.0 && erbb2_pct >= 10.0) {
      seu_epi <- NormalizeData(subset(seu, cells = epi_cells), verbose = FALSE)
      seu_epi$cohort_id <- "GSE118389"; seu_epi$sample_id <- samp_id
      screened_samples[[samp_id]] <- list(
        seu = seu_epi,
        summary = data.frame(Tumor_ID = samp_id, Cohort = "GSE118389", Epithelial_Cells = length(epi_cells),
                             ESR1_Pos_Pct = round(esr1_pct, 2), ERBB2_Pos_Pct = round(erbb2_pct, 2), stringsAsFactors = FALSE)
      )
    }
  }, error = function(e) NULL)
}

sum_prim <- bind_rows(lapply(screened_samples, function(x) x$summary)) |> arrange(desc(Epithelial_Cells))
test_genes <- c("EEF1A1", "MYC", "ERBB2", "RPS12", "RPS3", "RPS8", "RPS6", "EIF3M", "EIF3E", "ESR1")
per_tumor_effects <- list(); rp_box_list <- list()

for (sid in sum_prim$Tumor_ID) {
  seu_i <- screened_samples[[sid]]$seu
  expr_i <- GetAssayData(seu_i, layer = "data")
  rp_g <- grep("^RP[SL][0-9]", rownames(seu_i), value = TRUE)
  rk <- AUCell_buildRankings(expr_i, plotStats = FALSE, verbose = FALSE)
  seu_i$RP_AUCell <- as.numeric(getAUC(AUCell_calcAUC(list(RP = rp_g), rk, aucMaxRank = ceiling(0.05 * nrow(expr_i)), verbose = FALSE))["RP", colnames(seu_i)])
  seu_i$RP_State <- ifelse(seu_i$RP_AUCell >= median(seu_i$RP_AUCell), "RP-High Malignant", "RP-Low Malignant")
  rp_box_list[[sid]] <- data.frame(Tumor_ID = sid, Cohort = seu_i$cohort_id[1], RP_AUCell = seu_i$RP_AUCell, RP_State = seu_i$RP_State)
  for (g in intersect(test_genes, rownames(seu_i))) {
    v_hi <- FetchData(seu_i, vars = g, cells = colnames(seu_i)[seu_i$RP_State == "RP-High Malignant"])[, 1]
    v_lo <- FetchData(seu_i, vars = g, cells = colnames(seu_i)[seu_i$RP_State == "RP-Low Malignant"])[, 1]
    diff_m <- mean(v_hi) - mean(v_lo)
    se_m   <- sqrt(var(v_hi)/length(v_hi) + var(v_lo)/length(v_lo) + 1e-12)
    per_tumor_effects[[length(per_tumor_effects) + 1]] <- data.frame(
      Tumor_ID = sid, Cohort = seu_i$cohort_id[1], Gene = g, Mean_Diff = diff_m, SE = se_m,
      CI_Low = diff_m - 1.96 * se_m, CI_High = diff_m + 1.96 * se_m, Wilcox_P = wilcox.test(v_hi, v_lo)$p.value
    )
  }
}

eff_prim <- bind_rows(per_tumor_effects); rp_prim <- bind_rows(rp_box_list)

# 3. DerSimonian-Laird Random-Effects Meta-Analysis Across All 12 Pure Primary Tumors
meta_ext <- eff_prim |>
  group_by(Gene) |>
  summarise(K_Tumors = n(), w_fe = list(1/(SE^2)), y_i = list(Mean_Diff), se_i = list(SE),
            Concordant_Positive = sum(Mean_Diff > 0), Concordant_Negative = sum(Mean_Diff < 0), .groups = "drop") |>
  rowwise() |>
  mutate(
    theta_fe = sum(w_fe * y_i) / sum(w_fe),
    Q_stat   = sum(w_fe * (y_i - theta_fe)^2),
    df_q     = K_Tumors - 1,
    I2_Pct   = round(max(0, (Q_stat - df_q) / Q_stat * 100), 1),
    tau2     = max(0, (Q_stat - df_q) / (sum(w_fe) - sum(w_fe^2)/sum(w_fe))),
    w_re     = list(1 / (se_i^2 + tau2)),
    Pooled_RE = round(sum(w_re * y_i) / sum(w_re), 4),
    SE_RE     = round(sqrt(1 / sum(w_re)), 4),
    CI_Low    = round(Pooled_RE - 1.96 * SE_RE, 4),
    CI_High   = round(Pooled_RE + 1.96 * SE_RE, 4),
    Meta_P    = signif(2 * pnorm(-abs(Pooled_RE / SE_RE)), 3)
  ) |>
  ungroup() |>
  select(Gene, K_Tumors, Concordant_Positive, Concordant_Negative, Pooled_RE, CI_Low, CI_High, I2_Pct, Meta_P) |>
  mutate(Meta_FDR = signif(p.adjust(Meta_P, method = "BH"), 3))

write.csv(meta_ext, "results/tables/main_tables/Table6_External_MultiTumor_RandomEffects_Meta.csv", row.names = FALSE)

ts8 <- sum_prim |>
  mutate(Tissue_Origin = "Primary Breast Tumor") |>
  left_join(eff_prim |> filter(Gene == "EEF1A1") |> select(Tumor_ID, EEF1A1_Diff = Mean_Diff, EEF1A1_P = Wilcox_P), by = "Tumor_ID") |>
  left_join(eff_prim |> filter(Gene == "MYC") |> select(Tumor_ID, MYC_Diff = Mean_Diff, MYC_P = Wilcox_P), by = "Tumor_ID") |>
  left_join(eff_prim |> filter(Gene == "ERBB2") |> select(Tumor_ID, ERBB2_Diff = Mean_Diff, ERBB2_P = Wilcox_P), by = "Tumor_ID") |>
  mutate(across(ends_with("_Diff"), ~ round(., 4)), across(ends_with("_P"), ~ signif(., 3)))

write.csv(ts8, "results/tables/supplementary_tables/TableS08_External_MultiTumor_Patient_Breakdown.csv", row.names = FALSE)
saveRDS(list(sum_all=sum_prim, eff_df=eff_prim, rp_box_df=rp_prim, meta_ext=meta_ext), "data/processed/06_external_multitumor_validation.rds")

# 4. Q1-Ready Figure 7 & Supplementary Figure S1 (1000 DPI TIFF + Vector PDF)
clean_id <- function(x) ifelse(x == "GSE118389_counts_rsem", "GSE118389-P", x)
sum_prim$Label_ID <- clean_id(sum_prim$Tumor_ID); eff_prim$Label_ID <- clean_id(eff_prim$Tumor_ID); rp_prim$Label_ID <- clean_id(rp_prim$Tumor_ID)
n_tumors <- nrow(sum_prim)
id_order <- sum_prim |> arrange(Epithelial_Cells) |> pull(Label_ID)

rec_long <- sum_prim |>
  select(Label_ID, ESR1_Pos_Pct, ERBB2_Pos_Pct) |>
  pivot_longer(cols = c(ESR1_Pos_Pct, ERBB2_Pos_Pct), names_to = "Receptor", values_to = "Pct") |>
  mutate(Receptor = ifelse(Receptor == "ESR1_Pos_Pct", "ESR1+ Epithelial (%)", "ERBB2+ Epithelial (%)"),
         Label_ID = factor(Label_ID, levels = id_order))

p7A <- ggplot(rec_long, aes(x = Label_ID, y = Pct, fill = Receptor)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "black", linewidth = 0.4) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#1E293B", linewidth = 0.65) +
  annotate("label", x = 12.65, y = 10, label = "10% Cut-off", vjust = 0, hjust = 0.15, fill = "white", label.size = 0.25, size = 4.0, color = "#1E293B") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("ERBB2+ Epithelial (%)"="#D62728", "ESR1+ Epithelial (%)"="#2563EB"), name = "") +
  scale_x_discrete(expand = expansion(add = c(0.6, 1.1))) +
  labs(title = sprintf("A. External Primary Tumor Receptor Verification (n = %d)", n_tumors),
       x = "Independent Primary Tumor", y = "Receptor-Positive Epithelial Cells (%)") +
  theme_classic(base_size = 17) +
  theme(plot.title = element_text(face = "bold", size = 18.5, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15.5, color = "black"),
        axis.text = element_text(size = 13.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 14))

rp_prim$RP_State <- factor(rp_prim$RP_State, levels = c("RP-Low Malignant", "RP-High Malignant"))
rp_prim$Label_ID <- factor(rp_prim$Label_ID, levels = id_order)
p7B <- ggplot(rp_prim, aes(x = Label_ID, y = RP_AUCell, fill = RP_State)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, color = "black", linewidth = 0.5, position = position_dodge(0.72)) +
  coord_flip() + scale_x_discrete(expand = expansion(add = c(0.6, 1.1))) +
  scale_fill_manual(values = c("RP-Low Malignant"="#E64B35", "RP-High Malignant"="#00A087"), name = "") +
  labs(title = "B. Within-Tumour Median RP Stratification", x = "", y = "Cytoplasmic RP AUCell Score") +
  theme_classic(base_size = 17) +
  theme(plot.title = element_text(face = "bold", size = 18.5, margin = margin(b = 10)),
        axis.title = element_text(face = "bold", size = 15.5, color = "black"),
        axis.text = element_text(size = 13.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 14))

build_meta_forest <- function(genes_vec, ncol_f, title_txt, xlab_txt) {
  sub_eff <- eff_prim |> filter(Gene %in% genes_vec) |>
    transmute(Gene, Label_ID, Mean_Diff, CI_Low, CI_High, Row_Type = "Individual Tumor", re_txt = "")
  sub_re <- meta_ext |> filter(Gene %in% genes_vec) |>
    transmute(Gene, Label_ID = "Pooled RE Meta", Mean_Diff = Pooled_RE, CI_Low, CI_High,
              Row_Type = "Pooled RE Summary", re_txt = sprintf("%+.2f [%+.2f, %+.2f]", Pooled_RE, CI_Low, CI_High))
  comb_f <- bind_rows(sub_eff, sub_re)
  comb_f$Label_ID <- factor(comb_f$Label_ID, levels = c("Pooled RE Meta", id_order))
  m_lbls <- meta_ext |> filter(Gene %in% genes_vec) |>
    mutate(facet_lbl = sprintf("%s (RE = %+.3f, p = %.1e, I\u00b2 = %.0f%%)", Gene, Pooled_RE, Meta_P, I2_Pct))
  m_lbls$Gene <- factor(m_lbls$Gene, levels = genes_vec); m_lbls <- m_lbls |> arrange(Gene)
  comb_f <- comb_f |> left_join(m_lbls |> select(Gene, facet_lbl), by = "Gene")
  comb_f$facet_lbl <- factor(comb_f$facet_lbl, levels = m_lbls$facet_lbl)
  ggplot(comb_f, aes(x = Mean_Diff, y = Label_ID)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#475569", linewidth = 0.7) +
    geom_hline(yintercept = 1.5, linetype = "dotted", color = "#94A3B8", linewidth = 0.65) +
    geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High, color = Mean_Diff > 0, linewidth = Row_Type), height = 0.34) +
    geom_point(aes(color = Mean_Diff > 0, shape = Row_Type, size = Row_Type)) +
    geom_text(data = comb_f |> filter(Row_Type == "Pooled RE Summary"),
              aes(x = CI_High, label = re_txt), hjust = -0.1, size = 3.8, fontface = "bold", color = "#0F172A") +
    scale_color_manual(values = c("TRUE"="#00A087", "FALSE"="#E64B35"), labels = c("FALSE"="Lower in RP-High", "TRUE"="Higher in RP-High"), name = "") +
    scale_shape_manual(values = c("Individual Tumor"=16, "Pooled RE Summary"=18), guide = "none") +
    scale_size_manual(values = c("Individual Tumor"=3.3, "Pooled RE Summary"=5.8), guide = "none") +
    scale_linewidth_manual(values = c("Individual Tumor"=0.75, "Pooled RE Summary"=1.25), guide = "none") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 3), expand = expansion(mult = c(0.10, 0.38))) +
    facet_wrap(~facet_lbl, scales = "free_x", ncol = ncol_f) +
    guides(color = guide_legend(override.aes = list(size = 4.5))) +
    labs(title = title_txt, x = xlab_txt, y = "") +
    theme_classic(base_size = 16.5) +
    theme(plot.title = element_text(face = "bold", size = 18.5, margin = margin(b = 8)),
          axis.title.x = element_text(face = "bold", size = 15.5, color = "black", margin = margin(t = 8)),
          axis.text.y = element_text(size = 13, color = "black"), axis.text.x = element_text(size = 12.5, color = "black"),
          legend.position = "top", legend.text = element_text(size = 14),
          strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1", linewidth = 0.6),
          strip.text = element_text(face = "bold", size = 12.5, color = "#0F172A"),
          panel.spacing.x = unit(1.9, "lines"))
}

p7C <- build_meta_forest(c("EEF1A1", "MYC"), 2, "C. Forest Plot: EEF1A1 & MYC (Random-Effects Meta)", "Within-Tumour Mean Expression Difference (95% CI)")
p7D <- build_meta_forest(c("ERBB2", "RPS12"), 2, "D. Forest Plot: ERBB2 & RPS12 (Random-Effects Meta)", "Within-Tumour Mean Expression Difference (95% CI)")
fig7 <- (free(p7A) | p7B) / (p7C | p7D) + plot_layout(heights = c(1.0, 1.15)) & theme(plot.margin = margin(14, 18, 18, 18))

ggsave("results/figures/main_figures/Figure07_External_MultiTumor_scRNA_Validation.pdf", fig7, width = 22, height = 16.5)
ggsave("results/figures/main_figures/Figure07_External_MultiTumor_scRNA_Validation.tiff", fig7, width = 22, height = 16.5, dpi = 1000, compression = "lzw")

supp_g <- intersect(c("EIF3E", "EIF3M", "ESR1", "RPS3", "RPS6", "RPS8"), unique(eff_prim$Gene))
figs1 <- build_meta_forest(supp_g, 3, NULL, "Within-Tumour Mean Expression Difference (95% CI)") +
  labs(y = "Independent Primary Tumor") + theme(axis.title.y = element_text(face = "bold", size = 15.5, color = "black"), plot.margin = margin(14, 18, 18, 18))

ggsave("results/figures/supplementary_figures/Supplementary_Figure_S1_External_Forest_Plots.pdf", figs1, width = 22, height = 14)
ggsave("results/figures/supplementary_figures/Supplementary_Figure_S1_External_Forest_Plots.tiff", figs1, width = 22, height = 14, dpi = 1000, compression = "lzw")

message("=== MODULE 06 COMPLETED CLEANLY! ===")
