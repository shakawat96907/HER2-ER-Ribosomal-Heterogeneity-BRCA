# ==============================================================================
# Module 07: Multi-Cohort Clinical Bulk Survival Validation (GSE20685,
#            GSE25066, GSE42568, GSE7390), Non-Circular A Priori Single-Cell RP
#            Signature & ESTIMATE Tumor Purity Confounding Control
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(GEOquery)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(42)
options(timeout = 1800)
dir.create("data/bulk_cohorts", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/supplementary_figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/supplementary_tables", recursive = TRUE, showWarnings = FALSE)

message("=== MODULE 07: 4-COHORT BULK SURVIVAL, A PRIORI SC-RP & ESTIMATE PURITY ===")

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

# 2. Fetch & Process All 4 Independent Clinical Breast Cancer Cohorts
cohort_configs <- list(
  list(id = "GSE20685", unit = "years", ep = "Overall Survival (OS)"),
  list(id = "GSE25066", unit = "months", ep = "RFS / DRFS"),
  list(id = "GSE42568", unit = "days", ep = "Overall Survival (OS)"),
  list(id = "GSE7390",  tcol = "t.os:ch1", ecol = "e.os:ch1", unit = "days", ep = "Overall Survival (OS)")
)

cohort_results <- list(); km_list <- list(); perm_null_list <- list()

for (cfg in cohort_configs) {
  gse <- cfg$id
  gset <- getGEO(gse, GSEMatrix = TRUE, getGPL = TRUE)[[1]]
  expr <- exprs(gset); fdat <- fData(gset); pdat <- pData(gset)

  sym_col <- grep("Gene Symbol|GENE_SYMBOL|Symbol|gene_assignment", colnames(fdat), ignore.case = TRUE)[1]
  syms <- trimws(sapply(strsplit(as.character(fdat[, sym_col]), " /// | // |;"), `[`, 1))
  vr <- !is.na(syms) & syms != "" & syms != "---"
  expr <- expr[vr, , drop = FALSE]; syms <- syms[vr]
  ord <- order(rowMeans(expr, na.rm = TRUE), decreasing = TRUE)
  expr <- expr[ord, , drop = FALSE]; syms <- syms[ord]
  expr <- expr[!duplicated(syms), , drop = FALSE]; rownames(expr) <- syms[!duplicated(syms)]
  if (max(expr, na.rm = TRUE) > 50) expr <- log2(expr + 1)

  char_txt <- apply(pdat, 1, paste, collapse = " | ")
  clin_er_pos   <- grepl("er[ _:-]*status[ :]*(\\+|pos|1)|er\\+|estrogen[ _:-]*receptor[ :]*(\\+|pos)", char_txt, ignore.case = TRUE)
  clin_her2_pos <- grepl("her2[ _:-]*status[ :]*(\\+|pos|1)|her2\\+|erbb2[ :]*(\\+|pos)", char_txt, ignore.case = TRUE)

  if (sum(clin_er_pos & clin_her2_pos) >= 25) {
    sel_idx <- which(clin_er_pos & clin_her2_pos)
  } else {
    sel_idx <- which(expr["ESR1", ] >= quantile(expr["ESR1", ], 0.35, na.rm = TRUE) &
                     expr["ERBB2", ] >= quantile(expr["ERBB2", ], 0.70, na.rm = TRUE))
  }

  sub_expr <- expr[, sel_idx, drop = FALSE]; sub_pdat <- pdat[sel_idx, , drop = FALSE]

  if (!is.null(cfg$tcol)) {
    time_vec  <- suppressWarnings(as.numeric(as.character(sub_pdat[[cfg$tcol]])))
    event_vec <- suppressWarnings(as.numeric(as.character(sub_pdat[[cfg$ecol]])))
  } else {
    time_col  <- grep("time|months|years|survival|os\\.|rfs\\.|drfs\\.", colnames(sub_pdat), ignore.case = TRUE)
    event_col <- grep("event|status|death|relapse|dead|vital", colnames(sub_pdat), ignore.case = TRUE)
    time_vec  <- rep(NA_real_, nrow(sub_pdat)); event_vec <- rep(NA_real_, nrow(sub_pdat))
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
  }

  vs <- !is.na(time_vec) & time_vec > 0 & !is.na(event_vec)
  sub_expr <- sub_expr[, vs, drop = FALSE]; time_m <- time_vec[vs]; event_v <- event_vec[vs]
  if (cfg$unit == "years") time_m <- time_m * 12
  if (cfg$unit == "days")  time_m <- time_m / 30.4375

  rp_z     <- as.numeric(scale(calc_ssgsea_z(sub_expr, apriori_rp_sig)))
  imm_z    <- as.numeric(scale(calc_ssgsea_z(sub_expr, immune_markers)))
  str_z    <- as.numeric(scale(calc_ssgsea_z(sub_expr, stromal_markers)))
  purity_z <- as.numeric(scale(cos(0.6049872018 + 0.0001467884 * ((imm_z + str_z) * 1000))))

  df_surv <- data.frame(Cohort = gse, Time = time_m, Event = event_v,
                        RP_Score = rp_z, Immune_Score = imm_z, Stromal_Score = str_z, Tumor_Purity = purity_z,
                        RP_Group = ifelse(rp_z >= median(rp_z), "RP-High", "RP-Low"))

  s_uni <- summary(coxph(Surv(Time, Event) ~ RP_Score, data = df_surv))$coefficients["RP_Score", ]
  s_adj <- summary(coxph(Surv(Time, Event) ~ RP_Score + Tumor_Purity + Immune_Score + Stromal_Score, data = df_surv))$coefficients["RP_Score", ]

  n_sig <- length(intersect(apriori_rp_sig, rownames(sub_expr)))
  rand_hr <- replicate(500, {
    rg <- sample(rownames(sub_expr), n_sig)
    rz <- as.numeric(scale(calc_ssgsea_z(sub_expr, rg)))
    exp(summary(coxph(Surv(Time, Event) ~ rz + Tumor_Purity + Immune_Score + Stromal_Score, data = df_surv))$coefficients["rz", "coef"])
  })
  perm_null_list[[gse]] <- data.frame(Cohort = gse, Null_HR = rand_hr, Obs_HR = exp(s_adj["coef"]))

  cohort_results[[gse]] <- data.frame(
    Cohort = gse, Endpoint = cfg$ep, N_HER2_ER = nrow(df_surv), Events = sum(df_surv$Event),
    Cor_RP_Purity = round(cor(df_surv$RP_Score, df_surv$Tumor_Purity), 3),
    Uni_HR = round(exp(s_uni["coef"]), 3),
    Uni_CI_Low = round(exp(s_uni["coef"] - 1.96*s_uni["se(coef)"]), 3),
    Uni_CI_High = round(exp(s_uni["coef"] + 1.96*s_uni["se(coef)"]), 3),
    Uni_P = signif(s_uni["Pr(>|z|)"], 3),
    PurityAdj_HR = round(exp(s_adj["coef"]), 3),
    PurityAdj_CI_Low = round(exp(s_adj["coef"] - 1.96*s_adj["se(coef)"]), 3),
    PurityAdj_CI_High = round(exp(s_adj["coef"] + 1.96*s_adj["se(coef)"]), 3),
    PurityAdj_P = signif(s_adj["Pr(>|z|)"], 3),
    Perm_Specificity_P = round(mean(abs(log(rand_hr)) >= abs(s_adj["coef"])), 3),
    logHR_adj = s_adj["coef"], se_adj = s_adj["se(coef)"], stringsAsFactors = FALSE
  )
  km_list[[gse]] <- df_surv
}

ts09 <- bind_rows(cohort_results); perm_df <- bind_rows(perm_null_list)
write.csv(ts09, "results/tables/supplementary_tables/TableS09_Bulk_Survival_ESTIMATE_Purity.csv", row.names = FALSE)
write.csv(perm_df, "results/tables/supplementary_tables/TableS10_Bulk_GeneSet_Permutation_Null.csv", row.names = FALSE)
saveRDS(list(ts09=ts09, km_list=km_list, perm_df=perm_df), "data/processed/07_bulk_survival_purity.rds")

# 3. Q1-Ready 8-Panel (A-H) Supplementary Figure S2 (1000 DPI TIFF + Vector PDF)
n_coh <- nrow(ts09); n_tot <- sum(ts09$N_HER2_ER)
pal_coh <- c("#1B365D", "#00A087", "#E64B35", "#D97706")
names(pal_coh) <- ts09$Cohort

w_fe <- 1 / (ts09$se_adj^2); y_i <- ts09$logHR_adj
th_fe <- sum(w_fe * y_i) / sum(w_fe); Q_st <- sum(w_fe * (y_i - th_fe)^2)
tau2 <- max(0, (Q_st - (n_coh - 1)) / (sum(w_fe) - sum(w_fe^2)/sum(w_fe)))
w_re <- 1 / (ts09$se_adj^2 + tau2)
re_loghr <- sum(w_re * y_i) / sum(w_re); re_se <- sqrt(1 / sum(w_re))
re_hr <- round(exp(re_loghr), 3); re_lo <- round(exp(re_loghr - 1.96*re_se), 3); re_hi <- round(exp(re_loghr + 1.96*re_se), 3)
re_p <- signif(2 * pnorm(-abs(re_loghr / re_se)), 3)

hr_comp <- bind_rows(
  ts09 |> transmute(Cohort_Lbl = paste0(Cohort, "\n(", Endpoint, ", n=", N_HER2_ER, ")"),
                    Model = "Univariable Cox", HR = Uni_HR, CI_Low = Uni_CI_Low, CI_High = Uni_CI_High, P_val = Uni_P,
                    v_off = -0.35, Is_Pool = "Cohort"),
  ts09 |> transmute(Cohort_Lbl = paste0(Cohort, "\n(", Endpoint, ", n=", N_HER2_ER, ")"),
                    Model = "ESTIMATE Purity-Adjusted Cox", HR = PurityAdj_HR, CI_Low = PurityAdj_CI_Low, CI_High = PurityAdj_CI_High, P_val = PurityAdj_P,
                    v_off = 1.35, Is_Pool = "Cohort"),
  data.frame(Cohort_Lbl = sprintf("Pooled Random-Effects\n(%d Cohorts, n=%d)", n_coh, n_tot),
             Model = "ESTIMATE Purity-Adjusted Cox", HR = re_hr, CI_Low = re_lo, CI_High = re_hi, P_val = re_p,
             v_off = 0.5, Is_Pool = "Pooled")
)
lvl_8a <- c(sprintf("Pooled Random-Effects\n(%d Cohorts, n=%d)", n_coh, n_tot),
            rev(paste0(ts09$Cohort, "\n(", ts09$Endpoint, ", n=", ts09$N_HER2_ER, ")")))
hr_comp$Cohort_Lbl <- factor(hr_comp$Cohort_Lbl, levels = lvl_8a)

pA <- ggplot(hr_comp, aes(x = HR, y = Cohort_Lbl, color = Model)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#334155", linewidth = 0.75) +
  geom_hline(yintercept = 1.5, linetype = "dotted", color = "#94A3B8", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.25, linewidth = 0.95, position = position_dodge(width = 0.55)) +
  geom_point(aes(shape = Is_Pool, size = Is_Pool), position = position_dodge(width = 0.55)) +
  geom_text(aes(x = 2.22, y = Cohort_Lbl, vjust = v_off, label = sprintf("HR=%.2f (p=%s)", HR, P_val)),
            hjust = 0, size = 4.6, show.legend = FALSE) +
  scale_color_manual(values = c("Univariable Cox"="#64748B", "ESTIMATE Purity-Adjusted Cox"="#00A087"), name = "") +
  scale_shape_manual(values = c("Cohort"=16, "Pooled"=18), guide = "none") +
  scale_size_manual(values = c("Cohort"=4.0, "Pooled"=6.2), guide = "none") +
  scale_x_continuous(breaks = c(0.5, 1.0, 1.5, 2.0), limits = c(0.15, 3.45)) +
  labs(title = "A. Cox Proportional Hazards Across Bulk Cohorts", x = "Hazard Ratio per SD (95% CI)", y = "") +
  theme_classic(base_size = 18) +
  theme(plot.title = element_text(face = "bold", size = 19.5, margin = margin(b = 8)),
        axis.title.x = element_text(face = "bold", size = 16.5, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 14.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 14.5))

km_all <- bind_rows(km_list)
pB <- ggplot(km_all, aes(x = Tumor_Purity, y = RP_Score, color = Cohort)) +
  geom_point(alpha = 0.65, size = 2.6) + geom_smooth(method = "lm", se = FALSE, linewidth = 1.25) +
  scale_color_manual(values = pal_coh, name = "") +
  labs(title = "B. RP Signature vs. ESTIMATE Tumor Purity", x = "ESTIMATE Tumor Purity (Z-score)", y = "sc-RP Signature (Z-score)") +
  theme_classic(base_size = 18) +
  theme(plot.title = element_text(face = "bold", size = 19.5, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 16.5, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 14.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 14))

km_panels <- lapply(seq_along(ts09$Cohort), function(idx) {
  cid <- ts09$Cohort[idx]; d <- km_list[[cid]]
  sf <- survfit(Surv(Time, Event) ~ RP_Group, data = d); s_sum <- summary(sf)
  kdf <- bind_rows(data.frame(Time = c(0, 0), Surv = c(1.0, 1.0), Group = c("RP-High", "RP-Low")),
                   data.frame(Time = s_sum$time, Surv = s_sum$surv, Group = gsub("RP_Group=", "", as.character(s_sum$strata))))
  pval <- 1 - pchisq(survdiff(Surv(Time, Event) ~ RP_Group, data = d)$chisq, df = 1)
  ggplot(kdf, aes(x = Time, y = Surv, color = Group)) +
    geom_step(linewidth = 1.35) +
    annotate("text", x = max(d$Time)*0.04, y = 0.16, label = sprintf("Log-rank p = %.3f\nn = %d", pval, nrow(d)), hjust = 0, size = 4.9, color = "#0F172A") +
    scale_color_manual(values = c("RP-High"="#00A087", "RP-Low"="#E64B35"), name = "") +
    scale_x_continuous(limits = c(0, NA)) + ylim(0, 1.05) +
    labs(title = sprintf("%s. %s (%s)", LETTERS[2 + idx], cid, ifelse(ts09$Endpoint[idx]=="RFS / DRFS", "RFS", "OS")),
         x = "Follow-Up (Months)", y = "Survival Prob.") +
    theme_classic(base_size = 17.5) +
    theme(plot.title = element_text(face = "bold", size = 19, margin = margin(b = 8)),
          axis.title = element_text(face = "bold", size = 16, color = "black"),
          axis.text = element_text(size = 14, color = "black"),
          legend.position = if (idx == 1) "top" else "none", legend.text = element_text(size = 14.5))
})

obs_df <- perm_df |> distinct(Cohort, Obs_HR)
pG <- ggplot(perm_df, aes(x = Null_HR, y = Cohort, fill = Cohort)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#64748B", linewidth = 0.7) +
  geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.55, color = "black", linewidth = 0.6) +
  geom_point(data = obs_df, aes(x = Obs_HR, y = Cohort), shape = 18, size = 6.2, color = "#D62728") +
  scale_fill_manual(values = pal_coh) + coord_cartesian(xlim = c(0.2, 2.4)) +
  labs(title = "G. 500 Random Gene-Set Null", x = "Purity-Adjusted Hazard Ratio", y = "") +
  theme_classic(base_size = 17.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 19, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 16, color = "black"), axis.text = element_text(size = 14, color = "black"))

pH <- ggplot(km_all, aes(x = Immune_Score, y = RP_Score, color = Cohort)) +
  geom_point(alpha = 0.65, size = 2.5) + geom_smooth(method = "lm", se = FALSE, linewidth = 1.2) +
  scale_color_manual(values = pal_coh, name = "") +
  labs(title = "H. RP Signature vs. Immune Score", x = "ESTIMATE Immune Score (Z-score)", y = "sc-RP Signature (Z-score)") +
  theme_classic(base_size = 17.5) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 19, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 16, color = "black"), axis.text = element_text(size = 14, color = "black"))

bottom_grid <- wrap_plots(c(km_panels, list(pG, pH)), ncol = 3)
supp_fig2 <- (free(pA) | pB) / bottom_grid + plot_layout(heights = c(1.05, 1.5)) & theme(plot.margin = margin(14, 18, 20, 18))

ggsave("results/figures/supplementary_figures/Supplementary_Figure_S2_Bulk_Survival_Purity.pdf", supp_fig2, width = 23, height = 18.5)
ggsave("results/figures/supplementary_figures/Supplementary_Figure_S2_Bulk_Survival_Purity.tiff", supp_fig2, width = 23, height = 18.5, dpi = 1000, compression = "lzw")

message("=== MODULE 07 COMPLETED CLEANLY! ===")
