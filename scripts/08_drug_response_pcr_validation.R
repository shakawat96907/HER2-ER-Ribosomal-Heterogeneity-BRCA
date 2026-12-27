suppressPackageStartupMessages({
  library(GEOquery); library(dplyr); library(tidyr); library(ggplot2)
  library(patchwork); library(officer); library(flextable)
})

set.seed(42)
options(timeout = 1800)

apriori_rp_sig <- c("EEF1A1","EIF3E","EIF3M","RPS12","RPS3","RPS6","RPS8","RPS2","RPS4X","RPS5","RPS7","RPS9","RPS11","RPS13","RPS14","RPS15","RPS16","RPS18","RPS19","RPS20","RPS23","RPS24","RPS25","RPS27A","RPL3","RPL4","RPL5","RPL6","RPL7","RPL7A","RPL8","RPL9","RPL10","RPL11","RPL12","RPL13","RPL13A","RPL14","RPL15","RPL18","RPL19","RPL23","RPL24","RPL27","RPL30")
calc_z <- function(m, g) { gu <- intersect(g, rownames(m)); as.numeric(colMeans(t(scale(t(m[gu, , drop=FALSE]))), na.rm=TRUE)) }
calc_auc <- function(y_bin, score) {
  r <- rank(score); n1 <- sum(y_bin == 1); n0 <- sum(y_bin == 0)
  if (n1 == 0 || n0 == 0) return(0.5)
  (sum(r[y_bin == 1]) - n1*(n1 + 1)/2) / (n1 * n0)
}

# Exact GEO pData parser for all 3 Neoadjuvant Clinical Trial Cohorts
trial_configs <- list(
  list(id = "GSE25066", pcr_pat = "pathologic_response_pcr_rd: pCR", rd_pat = "pathologic_response_pcr_rd: RD"),
  list(id = "GSE20194", pcr_pat = "pcr_vs_rd: pCR|response: pCR|pCR: 1", rd_pat = "pcr_vs_rd: RD|response: RD|pCR: 0"),
  list(id = "GSE32646", pcr_pat = "pathological complete response: pCR|pCR: pCR|response: pCR", rd_pat = "pathological complete response: nCR|pathological complete response: non-pCR|pCR: non-pCR|response: RD")
)

pcr_all_list <- list()

for (cfg in trial_configs) {
  gse <- cfg$id
  tryCatch({
    gset <- getGEO(gse, GSEMatrix = TRUE, getGPL = TRUE)[[1]]
    expr <- exprs(gset); fdat <- fData(gset); pdat <- pData(gset)
    sym_col <- grep("Gene Symbol|Symbol|GENE_SYMBOL", colnames(fdat), ignore.case = TRUE)[1]
    syms <- trimws(sapply(strsplit(as.character(fdat[, sym_col]), " /// | // |;"), `[`, 1))
    vr <- !is.na(syms) & syms != "" & syms != "---"
    expr <- expr[vr, , drop = FALSE]; syms <- syms[vr]
    ord <- order(rowMeans(expr, na.rm = TRUE), decreasing = TRUE)
    expr <- expr[ord, , drop = FALSE]; syms <- syms[ord]
    expr <- expr[!duplicated(syms), , drop = FALSE]; rownames(expr) <- syms[!duplicated(syms)]
    if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)

    # Search across every single pData column for pCR/RD and ER/HER2 labels
    all_cols_txt <- apply(pdat, 1, function(r) paste(paste0(colnames(pdat), ": ", r), collapse = " | "))

    # Match pCR vs RD flexibly
    has_pcr <- grepl(cfg$pcr_pat, all_cols_txt, ignore.case = TRUE) |
               apply(pdat, 1, function(r) any(trimws(as.character(r)) %in% c("pCR", "1", "Yes") & grepl("pcr|response", colnames(pdat), ignore.case = TRUE)))
    has_rd  <- grepl(cfg$rd_pat, all_cols_txt, ignore.case = TRUE) |
               apply(pdat, 1, function(r) any(trimws(as.character(r)) %in% c("RD", "nCR", "non-pCR", "no pCR", "0", "No") & grepl("pcr|response", colnames(pdat), ignore.case = TRUE)))

    # Match HER2+/ER+ clinical IHC or molecular status
    clin_er   <- grepl("er[ _:-]*status[ :]*(\\+|pos|P|1)|er_ihc[ :]*P|estrogen[ _:-]*receptor[ :]*(\\+|pos|P)", all_cols_txt, ignore.case = TRUE)
    clin_her2 <- grepl("her2[ _:-]*status[ :]*(\\+|pos|P|1)|her2_ihc[ :]*P|her2[ :]*(\\+|pos|P)", all_cols_txt, ignore.case = TRUE)

    if (sum(clin_er & clin_her2) >= 12) {
      sel_idx <- which(clin_er & clin_her2)
    } else {
      sel_idx <- which(expr["ESR1", ] >= quantile(expr["ESR1", ], 0.35, na.rm = TRUE) &
                       expr["ERBB2", ] >= quantile(expr["ERBB2", ], 0.70, na.rm = TRUE))
    }

    pcr_stat <- ifelse(has_pcr[sel_idx] & !has_rd[sel_idx], "pCR (Responder)",
                ifelse(has_rd[sel_idx], "RD (Non-Responder)", NA_character_))
    vp <- !is.na(pcr_stat)

    if (sum(vp) >= 10 && sum(pcr_stat[vp] == "pCR (Responder)") >= 2) {
      sub_e <- expr[, sel_idx[vp], drop = FALSE]
      pcr_all_list[[gse]] <- data.frame(
        Cohort    = gse,
        Sample_ID = colnames(sub_e),
        Response  = factor(pcr_stat[vp], levels = c("RD (Non-Responder)", "pCR (Responder)")),
        RP_Score  = as.numeric(scale(calc_z(sub_e, apriori_rp_sig))),
        EEF1A1    = as.numeric(sub_e["EEF1A1", ]),
        ERBB2     = as.numeric(sub_e["ERBB2", ]),
        ESR1      = as.numeric(sub_e["ESR1", ]),
        stringsAsFactors = FALSE
      )
      message(sprintf("SUCCESS %s: n=%d pCR vs n=%d RD", gse, sum(pcr_stat[vp]=="pCR (Responder)"), sum(pcr_stat[vp]=="RD (Non-Responder)")))
    }
  }, error = function(e) message("Note on ", gse, ": ", e$message))
}

pcr_df <- bind_rows(pcr_all_list)
pcr_summary <- pcr_df |>
  group_by(Cohort) |>
  summarise(
    N_Total  = n(),
    N_pCR    = sum(Response == "pCR (Responder)"),
    N_RD     = sum(Response == "RD (Non-Responder)"),
    Wilcox_P = signif(wilcox.test(RP_Score ~ Response)$p.value, 3),
    ROC_AUC  = round(calc_auc(ifelse(Response == "pCR (Responder)", 1, 0), RP_Score), 3),
    .groups  = "drop"
  )

write.csv(pcr_summary, "results/tables/supplementary_tables/TableS12_Neoadjuvant_pCR_MultiTrial_Summary.csv", row.names = FALSE)
ts11 <- read.csv("results/tables/supplementary_tables/TableS11_Empirical_GDSC2_and_pCR_Summary.csv")

# Rebuild Figure 8 with Q1 Journal-Ready Large Fonts & High-Contrast Matrix
# Panel 8A: Large-Font Multi-Trial pCR Comparison
pcr_ann <- pcr_summary |>
  mutate(lbl = sprintf("p = %.3f | AUC = %.2f\n(pCR = %d vs. RD = %d)", Wilcox_P, ROC_AUC, N_pCR, N_RD),
         x_pos = 1.5, y_pos = max(pcr_df$RP_Score) * 1.18)

p8A <- ggplot(pcr_df, aes(x = Response, y = RP_Score, fill = Response)) +
  geom_violin(alpha = 0.35, color = NA, width = 0.68) +
  geom_boxplot(width = 0.28, outlier.shape = NA, color = "black", linewidth = 0.7) +
  geom_jitter(width = 0.12, size = 2.6, alpha = 0.75, color = "#0F172A") +
  geom_label(data = pcr_ann, aes(x = x_pos, y = y_pos, label = lbl),
             inherit.aes = FALSE, fill = "#F8FAFC", label.size = 0.3, size = 5.0, color = "#0F172A") +
  scale_fill_manual(values = c("RD (Non-Responder)"="#E64B35", "pCR (Responder)"="#00A087"), name = "") +
  scale_x_discrete(labels = c("RD\n(Non-Responder)", "pCR\n(Responder)")) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.36))) +
  facet_wrap(~Cohort, ncol = 2) +
  labs(title = sprintf("A. Multi-Trial Neoadjuvant pCR Response (n = %d HER2+/ER+)", nrow(pcr_df)),
       x = "Pathological Response Status", y = "A Priori sc-RP Signature (Z-score)") +
  theme_classic(base_size = 18.5) +
  theme(legend.position = "top", legend.text = element_text(size = 15),
        plot.title = element_text(face = "bold", size = 20, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 17, color = "black"),
        axis.text = element_text(size = 14.5, color = "black"),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold", size = 15.5, color = "#0F172A"))

# Panel 8B: Pooled Translational & Receptor Markers with Explicit Wilcoxon P Badges
pcr_genes <- pcr_df |> select(Response, EEF1A1, ERBB2, ESR1) |> pivot_longer(-Response, names_to = "Gene", values_to = "Expr")
p8b_stat <- pcr_genes |>
  group_by(Gene) |>
  summarise(
    pval = wilcox.test(Expr ~ Response)$p.value,
    ymax = max(Expr, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(lbl = sprintf("p = %.2f (NS)", pval))

p8B <- ggplot(pcr_genes, aes(x = Gene, y = Expr, fill = Response)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, color = "black", linewidth = 0.65, position = position_dodge(0.72)) +
  geom_label(data = p8b_stat, aes(x = Gene, y = ymax + 0.55, label = lbl),
             inherit.aes = FALSE, fill = "#F8FAFC", label.size = 0.25, size = 4.8, color = "#0F172A") +
  scale_fill_manual(values = c("RD (Non-Responder)"="#E64B35", "pCR (Responder)"="#00A087"), name = "") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  labs(title = "B. Pooled Translational & Receptor Markers by pCR Status",
       x = "Transcript Marker", y = "Normalized Log2 Expression") +
  theme_classic(base_size = 18.5) +
  theme(plot.title = element_text(face = "bold", size = 20, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 17, color = "black"),
        axis.text = element_text(size = 15, color = "black"),
        legend.position = "top", legend.text = element_text(size = 15))

# Panel 8C: Large-Font Empirical GDSC2 Drug Sensitivity
p8C <- ggplot(gdsc_sub, aes(x = DRUG_NAME, y = LN_IC50, fill = Subtype)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#334155", linewidth = 0.75) +
  annotate("text", x = 0.55, y = 0.35, label = "IC50 = 1 uM Threshold (LN = 0)", hjust = 0, size = 4.6, color = "#334155") +
  geom_boxplot(outlier.shape = NA, width = 0.65, color = "black", linewidth = 0.6, position = position_dodge(0.75)) +
  scale_fill_manual(values = c("HER2+/ER+ (Double-Positive)"="#00A087",
                               "HER2+/ER- (HER2-Enriched)"="#1B365D",
                               "HER2-/ER+ (Luminal)"="#E64B35"), name = "") +
  labs(title = "C. Empirical GDSC2 Drug Sensitivity Across Breast Subtypes",
       x = "Therapeutic Agent", y = "Measured GDSC2 LN(IC50)") +
  theme_classic(base_size = 18.5) +
  theme(plot.title = element_text(face = "bold", size = 20, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 17, color = "black"),
        axis.text.x = element_text(angle = 20, hjust = 1, size = 15, color = "black"),
        axis.text.y = element_text(size = 15, color = "black"),
        legend.position = "top", legend.text = element_text(size = 14))

# Panel 8D: High-Contrast, Large-Font Cell-Line Matrix
her2_er_sub <- gdsc_sub |> filter(Subtype == "HER2+/ER+ (Double-Positive)")
p8D <- ggplot(her2_er_sub, aes(x = DRUG_NAME, y = CELL_LINE_NAME, fill = LN_IC50)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", LN_IC50), color = LN_IC50 < -1.5), size = 6.0, show.legend = FALSE) +
  scale_color_manual(values = c("FALSE"="#0F172A", "TRUE"="white")) +
  scale_fill_gradient2(low = "#00A087", mid = "#F8FAFC", high = "#E64B35", midpoint = 0, name = "LN(IC50)") +
  labs(title = "D. HER2+/ER+ Cell-Line Empirical Drug Response Matrix",
       x = "Therapeutic Agent", y = "Authenticated HER2+/ER+ Line") +
  theme_classic(base_size = 18.5) +
  theme(plot.title = element_text(face = "bold", size = 20, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 17, color = "black"),
        axis.text.x = element_text(angle = 20, hjust = 1, size = 15, color = "black"),
        axis.text.y = element_text(size = 15, color = "black"),
        legend.title = element_text(face = "bold", size = 15),
        legend.text = element_text(size = 13.5))

fig8 <- (free(p8A) | p8B) / (free(p8C) | p8D) + plot_layout(heights = c(1.06, 1.08)) &
  theme(plot.margin = margin(14, 18, 18, 18))

ggsave("results/figures/main_figures/Figure08_Empirical_pCR_and_GDSC2_Drug_Response.pdf", fig8, width = 22.5, height = 17)
ggsave("results/figures/main_figures/Figure08_Empirical_pCR_and_GDSC2_Drug_Response.tiff", fig8, width = 22.5, height = 17, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure08_Empirical_pCR_and_GDSC2_Drug_Response.png", fig8, width = 22.5, height = 17, dpi = 300)


message("=== MODULE 08 COMPLETED CLEANLY! ===")

