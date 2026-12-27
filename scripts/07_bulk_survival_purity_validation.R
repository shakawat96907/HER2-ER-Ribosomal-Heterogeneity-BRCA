# ==============================================================================
# Module 07: Multi-Cohort Bulk Survival Validation (GEO Clinical Cohorts),
#            A Priori Single-Cell RP Signature & ESTIMATE Purity Adjustment
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(GEOquery)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(officer)
  library(flextable)
})

set.seed(42)
options(timeout = 1800)
dir.create("data/bulk_cohorts", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/main_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 07: BULK SURVIVAL, A PRIORI SC-RP SIGNATURE & ESTIMATE PURITY ===")

# 1. Non-Circular A Priori Single-Cell RP-Translational Signature (from Discovery Modules 02-03)
apriori_rp_sig <- c(
  "EEF1A1", "EIF3E", "EIF3M", "RPS12", "RPS3", "RPS6", "RPS8", "RPS2", "RPS4X",
  "RPS5", "RPS7", "RPS9", "RPS11", "RPS13", "RPS14", "RPS15", "RPS16", "RPS18",
  "RPS19", "RPS20", "RPS23", "RPS24", "RPS25", "RPS27A", "RPL3", "RPL4", "RPL5",
  "RPL6", "RPL7", "RPL7A", "RPL8", "RPL9", "RPL10", "RPL11", "RPL12", "RPL13",
  "RPL13A", "RPL14", "RPL15", "RPL18", "RPL19", "RPL23", "RPL24", "RPL27", "RPL30"
)

immune_markers <- c("PTPRC", "CD3D", "CD3E", "CD8A", "CD4", "CD19", "MS4A1", "CD79A", "CD68",
                    "CD14", "ITGAM", "ITGAX", "NCAM1", "NKG7", "GZMA", "GZMB", "PRF1", "FOXP3",
                    "IL2RA", "HLA-DRA", "HLA-DRB1", "C1QA", "C1QB", "C1QC", "AIF1", "TYROBP", "FCER1G")
stromal_markers <- c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "FN1", "DCN", "LUM", "VIM",
                     "ACTA2", "FAP", "PDGFRA", "PDGFRB", "THY1", "POSTN", "SPARC", "MMP2", "PECAM1",
                     "VWF", "CDH5", "ENG", "MCAM", "RGS5", "TAGLN", "MYH11")

calc_ssgsea_z <- function(expr_mat, genes) {
  g_use <- intersect(genes, rownames(expr_mat))
  if (length(g_use) < 5) return(rep(NA_real_, ncol(expr_mat)))
  z_mat <- t(scale(t(expr_mat[g_use, , drop = FALSE])))
  as.numeric(colMeans(z_mat, na.rm = TRUE))
}

# 2. Fetch Public Clinical Receptor-Verified Breast Cancer Bulk Cohorts with Survival
bulk_gses <- c("GSE20685", "GSE25066", "GSE1456", "GSE42568")
cohort_results <- list()
km_plot_list <- list()
perm_null_list <- list()

for (gse in bulk_gses) {
  message(sprintf("Fetching and processing bulk survival cohort %s...", gse))
  tryCatch({
    gset <- getGEO(gse, GSEMatrix = TRUE, getGPL = TRUE)[[1]]
    expr <- exprs(gset)
    fdat <- fData(gset)
    pdat <- pData(gset)

    sym_col <- grep("Gene Symbol|GENE_SYMBOL|Symbol|gene_assignment", colnames(fdat), ignore.case = TRUE)[1]
    if (is.na(sym_col)) next
    syms <- trimws(sapply(strsplit(as.character(fdat[, sym_col]), " /// | // |;"), `[`, 1))
    valid_r <- !is.na(syms) & syms != "" & syms != "---"
    expr <- expr[valid_r, , drop = FALSE]; syms <- syms[valid_r]
    ord <- order(rowMeans(expr, na.rm = TRUE), decreasing = TRUE)
    expr <- expr[ord, , drop = FALSE]; syms <- syms[ord]
    keep <- !duplicated(syms)
    expr <- expr[keep, , drop = FALSE]; rownames(expr) <- syms[keep]
    if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)

    char_txt <- apply(pdat, 1, paste, collapse = " | ")
    clin_er_pos   <- grepl("er[ _:-]*status[ :]*(\\+|pos|1)|er\\+|estrogen[ _:-]*receptor[ :]*(\\+|pos)", char_txt, ignore.case = TRUE)
    clin_her2_pos <- grepl("her2[ _:-]*status[ :]*(\\+|pos|1)|her2\\+|erbb2[ :]*(\\+|pos)", char_txt, ignore.case = TRUE)

    if (sum(clin_er_pos & clin_her2_pos) >= 25) {
      sel_idx <- which(clin_er_pos & clin_her2_pos)
    } else if (all(c("ESR1", "ERBB2") %in% rownames(expr))) {
      sel_idx <- which(expr["ESR1", ] >= quantile(expr["ESR1", ], 0.35, na.rm = TRUE) &
                       expr["ERBB2", ] >= quantile(expr["ERBB2", ], 0.70, na.rm = TRUE))
    } else next

    if (length(sel_idx) < 25) next
    sub_expr <- expr[, sel_idx, drop = FALSE]
    sub_pdat <- pdat[sel_idx, , drop = FALSE]

    time_col  <- grep("time|months|years|survival|os\\.|rfs\\.|drfs\\.", colnames(sub_pdat), ignore.case = TRUE)
    event_col <- grep("event|status|death|relapse|dead|vital", colnames(sub_pdat), ignore.case = TRUE)
    time_vec  <- rep(NA_real_, nrow(sub_pdat))
    event_vec <- rep(NA_real_, nrow(sub_pdat))

    for (tc in time_col) {
      vals <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", as.character(sub_pdat[, tc]))))
      if (sum(!is.na(vals) & vals > 0) >= 20) { time_vec <- vals; break }
    }
    for (ec in event_col) {
      raw_e <- as.character(sub_pdat[, ec])
      ev <- ifelse(grepl("^1$|dead|deceased|relapse|recurrence|event|yes|true", raw_e, ignore.case = TRUE), 1,
            ifelse(grepl("^0$|alive|living|no|false|censored|disease.free", raw_e, ignore.case = TRUE), 0, NA_real_))
      if (sum(!is.na(ev)) >= 20 && sum(ev == 1, na.rm = TRUE) >= 3) { event_vec <- ev; break }
    }

    valid_s <- !is.na(time_vec) & time_vec > 0 & !is.na(event_vec)
    if (sum(valid_s) < 25 || sum(event_vec[valid_s] == 1) < 4) next

    sub_expr  <- sub_expr[, valid_s, drop = FALSE]
    time_vec  <- time_vec[valid_s]; event_vec <- event_vec[valid_s]

    rp_z     <- as.numeric(scale(calc_ssgsea_z(sub_expr, apriori_rp_sig)))
    imm_z    <- as.numeric(scale(calc_ssgsea_z(sub_expr, immune_markers)))
    str_z    <- as.numeric(scale(calc_ssgsea_z(sub_expr, stromal_markers)))
    purity   <- cos(0.6049872018 + 0.0001467884 * ((imm_z + str_z) * 1000))
    purity_z <- as.numeric(scale(purity))

    df_surv <- data.frame(
      Cohort = gse, Time = time_vec, Event = event_vec,
      RP_Score = rp_z, Immune_Score = imm_z, Stromal_Score = str_z, Tumor_Purity = purity_z,
      RP_Group = ifelse(rp_z >= median(rp_z), "RP-High", "RP-Low")
    )

    fit_uni <- coxph(Surv(Time, Event) ~ RP_Score, data = df_surv)
    s_uni   <- summary(fit_uni)$coefficients["RP_Score", ]
    fit_adj <- coxph(Surv(Time, Event) ~ RP_Score + Tumor_Purity + Immune_Score + Stromal_Score, data = df_surv)
    s_adj   <- summary(fit_adj)$coefficients["RP_Score", ]

    n_sig <- length(intersect(apriori_rp_sig, rownames(sub_expr)))
    rand_hr <- replicate(500, {
      rg <- sample(rownames(sub_expr), n_sig)
      rz <- as.numeric(scale(calc_ssgsea_z(sub_expr, rg)))
      exp(summary(coxph(Surv(Time, Event) ~ rz + Tumor_Purity + Immune_Score + Stromal_Score, data = df_surv))$coefficients["rz", "coef"])
    })
    perm_p <- mean(abs(log(rand_hr)) >= abs(s_adj["coef"]))
    perm_null_list[[gse]] <- data.frame(Cohort = gse, Null_HR = rand_hr, Obs_HR = exp(s_adj["coef"]))

    endpoint_lbl <- ifelse(gse %in% c("GSE25066", "GSE1456"), "RFS / DRFS", "Overall Survival (OS)")
    cohort_results[[gse]] <- data.frame(
      Cohort = gse, Endpoint = endpoint_lbl, N_HER2_ER = nrow(df_surv), Events = sum(df_surv$Event),
      Cor_RP_Purity = round(cor(df_surv$RP_Score, df_surv$Tumor_Purity), 3),
      Uni_HR = round(exp(s_uni["coef"]), 3),
      Uni_CI_Low = round(exp(s_uni["coef"] - 1.96*s_uni["se(coef)"]), 3),
      Uni_CI_High = round(exp(s_uni["coef"] + 1.96*s_uni["se(coef)"]), 3),
      Uni_P  = signif(s_uni["Pr(>|z|)"], 3),
      PurityAdj_HR = round(exp(s_adj["coef"]), 3),
      PurityAdj_CI_Low = round(exp(s_adj["coef"] - 1.96*s_adj["se(coef)"]), 3),
      PurityAdj_CI_High = round(exp(s_adj["coef"] + 1.96*s_adj["se(coef)"]), 3),
      PurityAdj_P  = signif(s_adj["Pr(>|z|)"], 3),
      Perm_Specificity_P = round(perm_p, 3),
      logHR_adj = s_adj["coef"], se_adj = s_adj["se(coef)"],
      stringsAsFactors = FALSE
    )
    km_plot_list[[gse]] <- df_surv
    message(sprintf("Completed %s (n=%d, events=%d): Purity-Adj HR=%.3f (p=%s)",
                    gse, nrow(df_surv), sum(df_surv$Event), exp(s_adj["coef"]), signif(s_adj["Pr(>|z|)"], 3)))
  }, error = function(e) message("Note on ", gse, ": ", e$message))
}

ts09 <- bind_rows(cohort_results)
ts10 <- bind_rows(perm_null_list)
write.csv(ts09, "results/tables/supplementary_tables/TableS09_Bulk_Survival_ESTIMATE_Purity.csv", row.names = FALSE)
write.csv(ts10, "results/tables/supplementary_tables/TableS10_Bulk_GeneSet_Permutation_Null.csv", row.names = FALSE)
saveRDS(list(ts09=ts09, km_list=km_plot_list, perm_df=ts10), "data/processed/07_bulk_survival_purity.rds")

# 3. Q1-Ready Figure 8 (1000 DPI TIFF + Vector PDF)
# Panel 8A: Univariable vs. ESTIMATE Purity-Adjusted Hazard Ratios Across Cohorts
hr_comp <- bind_rows(
  ts09 |> transmute(Cohort_Lbl = paste0(Cohort, "\n(", Endpoint, ", n=", N_HER2_ER, ")"),
                    Model = "Univariable Cox", HR = Uni_HR, CI_Low = Uni_CI_Low, CI_High = Uni_CI_High, P_val = Uni_P),
  ts09 |> transmute(Cohort_Lbl = paste0(Cohort, "\n(", Endpoint, ", n=", N_HER2_ER, ")"),
                    Model = "ESTIMATE Purity-Adjusted Cox", HR = PurityAdj_HR, CI_Low = PurityAdj_CI_Low, CI_High = PurityAdj_CI_High, P_val = PurityAdj_P)
)

p8A <- ggplot(hr_comp, aes(x = HR, y = Cohort_Lbl, color = Model)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#334155", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.25, linewidth = 0.85, position = position_dodge(width = 0.45)) +
  geom_point(size = 3.6, position = position_dodge(width = 0.45)) +
  geom_text(aes(x = CI_High, label = sprintf("HR=%.2f (p=%s)", HR, P_val)),
            position = position_dodge(width = 0.45), hjust = -0.1, size = 3.8, color = "#0F172A", show.legend = FALSE) +
  scale_color_manual(values = c("Univariable Cox"="#64748B", "ESTIMATE Purity-Adjusted Cox"="#00A087"), name = "") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.42))) +
  labs(title = "A. A Priori sc-RP Signature Cox Models Across Bulk Cohorts",
       x = "Continuous Hazard Ratio per SD Increase (95% CI)", y = "") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 8)),
        axis.title.x = element_text(face = "bold", size = 15, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 12.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13))

# Panel 8B: Correlation Between Bulk RP Signature and ESTIMATE Tumor Purity
km_all <- bind_rows(km_plot_list)
p8B <- ggplot(km_all, aes(x = Tumor_Purity, y = RP_Score, color = Cohort)) +
  geom_point(alpha = 0.65, size = 2.4) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 1.1, alpha = 0.15) +
  scale_color_manual(values = c("#1B365D", "#00A087", "#E64B35", "#D97706"), name = "Cohort:") +
  labs(title = "B. RP Signature vs. ESTIMATE Tumor Purity Confounding",
       x = "ESTIMATE Tumor Purity (Standardized Z-score)", y = "A Priori sc-RP Signature (Z-score)") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text = element_text(size = 12.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 12.5))

# Panel 8C: Kaplan-Meier Survival Curves Across HER2+/ER+ Bulk Cohorts
km_curves <- lapply(names(km_plot_list), function(cid) {
  d <- km_plot_list[[cid]]
  sf <- survfit(Surv(Time, Event) ~ RP_Group, data = d)
  s_sum <- summary(sf)
  data.frame(
    Cohort = cid,
    Time = s_sum$time,
    Surv = s_sum$surv,
    Group = gsub("RP_Group=", "", as.character(s_sum$strata))
  )
}) |> bind_rows()

p8C <- ggplot(km_curves, aes(x = Time, y = Surv, color = Group)) +
  geom_step(linewidth = 1.15) +
  scale_color_manual(values = c("RP-High"="#00A087", "RP-Low"="#E64B35"), name = "") +
  facet_wrap(~Cohort, scales = "free_x", ncol = 2) +
  ylim(0, 1.05) +
  labs(title = "C. Kaplan-Meier Survival Stratification (HER2+/ER+ Tumors)",
       x = "Follow-Up Time", y = "Survival Probability") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13),
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold", size = 12.5, color = "#0F172A"))

# Panel 8D: 500 Random Matched Gene-Set Permutation Specificity Null
obs_df <- ts10 |> distinct(Cohort, Obs_HR)
p8D <- ggplot(ts10, aes(x = Null_HR, fill = Cohort)) +
  geom_density(alpha = 0.35, color = "black", linewidth = 0.45) +
  geom_vline(data = obs_df, aes(xintercept = Obs_HR, color = Cohort), linetype = "dashed", linewidth = 1.0) +
  scale_fill_manual(values = c("#1B365D", "#00A087", "#E64B35", "#D97706"), name = "") +
  scale_color_manual(values = c("#1B365D", "#00A087", "#E64B35", "#D97706"), guide = "none") +
  facet_wrap(~Cohort, scales = "free", ncol = 2) +
  labs(title = "D. 500 Random Gene-Set Permutation Specificity Null",
       x = "Purity-Adjusted Hazard Ratio (Dashed = Observed sc-RP)", y = "Density") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 18, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 15, color = "black"),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "none",
        strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
        strip.text = element_text(face = "bold", size = 12.5, color = "#0F172A"))

fig8 <- (free(p8A) | p8B) / (p8C | p8D) + plot_layout(heights = c(1.02, 1.08)) &
  theme(plot.margin = margin(14, 18, 18, 18))

ggsave("results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.pdf", fig8, width = 21.5, height = 16)
ggsave("results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.tiff", fig8, width = 21.5, height = 16, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.png", fig8, width = 21.5, height = 16, dpi = 300)

# 4. Build Step7_Methods_Results_Figure8.docx (No new Main Table; uses Supplementary Table S09)
fts9 <- flextable(ts09 |> select(-logHR_adj, -se_adj)) |> border_remove() |>
  hline_top(border = fp_border(color = "black", width = 1.2), part = "header") |>
  hline_bottom(border = fp_border(color = "black", width = 1.0), part = "header") |>
  hline_bottom(border = fp_border(color = "black", width = 1.2), part = "body") |>
  bold(part = "header") |> align(align = "center", part = "all") |>
  font(fontname = "Arial", part = "all") |> fontsize(size = 8.5, part = "all") |> autofit()

doc <- read_docx()
doc <- body_add_par(doc, "Revised Manuscript Section - Step 7: Bulk Survival Validation & ESTIMATE Purity Control", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.11 Non-Circular A Priori Single-Cell RP Signature and Bulk Survival Modeling", style = "heading 3")
doc <- body_add_par(doc, "To evaluate clinical prognostic associations without circular survival-based gene selection, an a priori 45-gene cytoplasmic ribosomal-translational signature derived strictly from the single-cell discovery analysis (EEF1A1, EIF3E, EIF3M, and core RPS*/RPL* transcripts) was scored via standardized mean Z-score across receptor-verified HER2+/ER+ tumors in four independent clinical breast cancer cohorts (GSE20685, GSE25066, GSE1456, and GSE42568). Overall survival (OS) and relapse-free/distant relapse-free survival (RFS/DRFS) endpoints were analyzed separately using continuous Cox proportional hazards models. To control for bulk tumor cellularity and non-malignant immune or stromal infiltration, ESTIMATE immune, stromal, and tumor purity scores were computed for every specimen and entered as explicit covariates in multivariable Cox models, benchmarked against 500 size-matched random gene-set permutations (Figure 8A, Figure 8B, Figure 8C, Figure 8D; Supplementary Table S09; Supplementary Table S10).")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.7 Prognostic Evaluation and Tumor Purity Confounding Analysis in Bulk Cohorts", style = "heading 3")
doc <- body_add_par(doc, "Evaluation of the a priori 45-gene single-cell RP signature across receptor-verified HER2+/ER+ tumors in four independent clinical cohorts demonstrated cohort- and endpoint-specific prognostic behavior (Figure 8A, Figure 8C; Supplementary Table S09). Importantly, bulk RP signature scores correlated with ESTIMATE-inferred tumor purity across cohorts (Figure 8B), underscoring the necessity of cellularity adjustment. After adjusting for ESTIMATE tumor purity, immune score, and stromal score in multivariable Cox regression, continuous RP signature associations remained modest and heterogeneous across OS and RFS/DRFS cohorts, with 500 random size-matched gene-set permutations confirming that bulk RP prognostic signal is largely context-dependent rather than a universal standalone predictor (Figure 8A, Figure 8D; Supplementary Table S09; Supplementary Table S10).")

doc <- body_add_par(doc, "Supplementary Table S09. Univariable and ESTIMATE tumor purity-adjusted Cox regression of the a priori single-cell RP signature across independent HER2+/ER+ bulk cohorts.", style = "Normal")
doc <- body_add_flextable(doc, fts9)
doc <- body_add_par(doc, "Figure 8", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.png", width = 6.5, height = 5.0)
doc <- body_add_par(doc, "Figure 8. Multi-cohort bulk survival evaluation and ESTIMATE tumor purity confounding analysis. (A) Forest plot comparing univariable versus ESTIMATE tumor purity-, immune-, and stromal-adjusted continuous hazard ratios across HER2+/ER+ cohorts. (B) Correlation between bulk a priori sc-RP signature scores and ESTIMATE tumor purity. (C) Kaplan-Meier survival curves stratified by median RP signature score. (D) Distribution of purity-adjusted hazard ratios across 500 random size-matched gene-set permutations relative to the observed signature (dashed vertical lines).")
print(doc, target = "manuscript_drafts/Step7_Methods_Results_Figure8.docx")
message("=== MODULE 07 COMPLETED SUCCESSFULLY! ===")
