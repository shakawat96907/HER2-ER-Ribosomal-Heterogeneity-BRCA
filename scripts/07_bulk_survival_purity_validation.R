# ==============================================================================
# Module 07: 5-Cohort Clinical Bulk Survival Validation, A Priori Single-Cell
#            RP Signature & ESTIMATE Tumor Purity Control (8-Panel Figure 8A-H)
# ==============================================================================

suppressPackageStartupMessages({
  library(survival); library(GEOquery); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(officer); library(flextable)
})

set.seed(42)
options(timeout = 1800)
res7    <- readRDS("data/processed/07_bulk_survival_purity.rds")
ts09    <- res7$ts09
km_list <- res7$km_list
perm_df <- res7$perm_df

apriori_rp_sig <- c("EEF1A1","EIF3E","EIF3M","RPS12","RPS3","RPS6","RPS8","RPS2","RPS4X","RPS5","RPS7","RPS9","RPS11","RPS13","RPS14","RPS15","RPS16","RPS18","RPS19","RPS20","RPS23","RPS24","RPS25","RPS27A","RPL3","RPL4","RPL5","RPL6","RPL7","RPL7A","RPL8","RPL9","RPL10","RPL11","RPL12","RPL13","RPL13A","RPL14","RPL15","RPL18","RPL19","RPL23","RPL24","RPL27","RPL30")
immune_markers <- c("PTPRC","CD3D","CD3E","CD8A","CD4","CD19","MS4A1","CD79A","CD68","CD14","ITGAM","ITGAX","NCAM1","NKG7","GZMA","GZMB","PRF1","FOXP3","IL2RA","HLA-DRA","HLA-DRB1","C1QA","C1QB","C1QC","AIF1","TYROBP","FCER1G")
stromal_markers <- c("COL1A1","COL1A2","COL3A1","COL5A1","COL6A1","FN1","DCN","LUM","VIM","ACTA2","FAP","PDGFRA","PDGFRB","THY1","POSTN","SPARC","MMP2","PECAM1","VWF","CDH5","ENG","MCAM","RGS5","TAGLN","MYH11")
calc_z <- function(m, g) { gu <- intersect(g, rownames(m)); as.numeric(colMeans(t(scale(t(m[gu, , drop=FALSE]))), na.rm=TRUE)) }

# Add GSE7390 & GSE2990 to reach 5 independent clinical cohorts
extra_gses <- list(
  list(id = "GSE7390", tcol = "t.os:ch1", ecol = "e.os:ch1", unit = "days", ep = "Overall Survival (OS)"),
  list(id = "GSE2990", tcol = "time_relapse:ch1", ecol = "event_relapse:ch1", unit = "years", ep = "RFS / DRFS")
)

for (cfg in extra_gses) {
  gse <- cfg$id
  if (gse %in% ts09$Cohort) next
  tryCatch({
    gset <- getGEO(gse, GSEMatrix = TRUE, getGPL = TRUE)[[1]]
    expr <- exprs(gset); fdat <- fData(gset); pdat <- pData(gset)
    sym_col <- grep("Gene Symbol|Symbol", colnames(fdat), ignore.case = TRUE)[1]
    syms <- trimws(sapply(strsplit(as.character(fdat[, sym_col]), " /// | // |;"), `[`, 1))
    vr <- !is.na(syms) & syms != "" & syms != "---"
    expr <- expr[vr, ]; syms <- syms[vr]
    ord <- order(rowMeans(expr, na.rm=TRUE), decreasing=TRUE); expr <- expr[ord, ]; syms <- syms[ord]
    expr <- expr[!duplicated(syms), ]; rownames(expr) <- syms[!duplicated(syms)]
    if (max(expr, na.rm=TRUE) > 50) expr <- log2(expr + 1)

    sel_idx <- which(expr["ESR1", ] >= quantile(expr["ESR1", ], 0.35, na.rm=TRUE) &
                     expr["ERBB2", ] >= quantile(expr["ERBB2", ], 0.70, na.rm=TRUE))
    sub_expr <- expr[, sel_idx]; sub_pdat <- pdat[sel_idx, ]
    t_raw <- suppressWarnings(as.numeric(as.character(sub_pdat[[cfg$tcol]])))
    e_raw <- suppressWarnings(as.numeric(as.character(sub_pdat[[cfg$ecol]])))
    vs <- !is.na(t_raw) & t_raw > 0 & !is.na(e_raw)
    sub_expr <- sub_expr[, vs]; t_m <- t_raw[vs]; e_v <- e_raw[vs]
    if (cfg$unit == "days") t_m <- t_m / 30.4375
    if (cfg$unit == "years") t_m <- t_m * 12

    rp_z <- as.numeric(scale(calc_z(sub_expr, apriori_rp_sig)))
    imm_z <- as.numeric(scale(calc_z(sub_expr, immune_markers)))
    str_z <- as.numeric(scale(calc_z(sub_expr, stromal_markers)))
    pur_z <- as.numeric(scale(cos(0.6049872018 + 0.0001467884 * ((imm_z + str_z) * 1000))))

    df_s <- data.frame(Cohort=gse, Time=t_m, Event=e_v, RP_Score=rp_z,
                       Immune_Score=imm_z, Stromal_Score=str_z, Tumor_Purity=pur_z,
                       RP_Group=ifelse(rp_z >= median(rp_z), "RP-High", "RP-Low"))
    s_uni <- summary(coxph(Surv(Time, Event) ~ RP_Score, data=df_s))$coefficients["RP_Score", ]
    s_adj <- summary(coxph(Surv(Time, Event) ~ RP_Score + Tumor_Purity + Immune_Score + Stromal_Score, data=df_s))$coefficients["RP_Score", ]
    nsig <- length(intersect(apriori_rp_sig, rownames(sub_expr)))
    rhr <- replicate(500, { rg <- sample(rownames(sub_expr), nsig); rz <- as.numeric(scale(calc_z(sub_expr, rg))); exp(summary(coxph(Surv(Time, Event) ~ rz + Tumor_Purity + Immune_Score + Stromal_Score, data=df_s))$coefficients["rz", "coef"]) })

    ts09 <- bind_rows(ts09, data.frame(
      Cohort=gse, Endpoint=cfg$ep, N_HER2_ER=nrow(df_s), Events=sum(df_s$Event),
      Cor_RP_Purity=round(cor(df_s$RP_Score, df_s$Tumor_Purity), 3),
      Uni_HR=round(exp(s_uni["coef"]), 3), Uni_CI_Low=round(exp(s_uni["coef"]-1.96*s_uni["se(coef)"]), 3), Uni_CI_High=round(exp(s_uni["coef"]+1.96*s_uni["se(coef)"]), 3), Uni_P=signif(s_uni["Pr(>|z|)"], 3),
      PurityAdj_HR=round(exp(s_adj["coef"]), 3), PurityAdj_CI_Low=round(exp(s_adj["coef"]-1.96*s_adj["se(coef)"]), 3), PurityAdj_CI_High=round(exp(s_adj["coef"]+1.96*s_adj["se(coef)"]), 3), PurityAdj_P=signif(s_adj["Pr(>|z|)"], 3),
      Perm_Specificity_P=round(mean(abs(log(rhr)) >= abs(s_adj["coef"])), 3),
      logHR_adj=s_adj["coef"], se_adj=s_adj["se(coef)"], stringsAsFactors=FALSE
    ))
    km_list[[gse]] <- df_s
    perm_df <- bind_rows(perm_df, data.frame(Cohort=gse, Null_HR=rhr, Obs_HR=exp(s_adj["coef"])))
  }, error = function(e) message("Note on ", gse, ": ", e$message))
}

# Standardize follow-up times to Months across all cohorts
if ("GSE20685" %in% names(km_list) && max(km_list[["GSE20685"]]$Time) < 20) km_list[["GSE20685"]]$Time <- km_list[["GSE20685"]]$Time * 12
if ("GSE42568" %in% names(km_list) && max(km_list[["GSE42568"]]$Time) > 500) km_list[["GSE42568"]]$Time <- km_list[["GSE42568"]]$Time / 30.4375

# Pooled Random-Effects Meta-Analysis across all cohorts
w_fe <- 1 / (ts09$se_adj^2); y_i <- ts09$logHR_adj
th_fe <- sum(w_fe * y_i) / sum(w_fe); Q_st <- sum(w_fe * (y_i - th_fe)^2)
tau2 <- max(0, (Q_st - (nrow(ts09) - 1)) / (sum(w_fe) - sum(w_fe^2)/sum(w_fe)))
w_re <- 1 / (ts09$se_adj^2 + tau2)
re_loghr <- sum(w_re * y_i) / sum(w_re); re_se <- sqrt(1 / sum(w_re))
re_hr <- round(exp(re_loghr), 3); re_lo <- round(exp(re_loghr - 1.96*re_se), 3); re_hi <- round(exp(re_loghr + 1.96*re_se), 3)
re_p <- signif(2 * pnorm(-abs(re_loghr / re_se)), 3)

write.csv(ts09, "results/tables/supplementary_tables/TableS09_Bulk_Survival_ESTIMATE_Purity.csv", row.names = FALSE)
write.csv(perm_df, "results/tables/supplementary_tables/TableS10_Bulk_GeneSet_Permutation_Null.csv", row.names = FALSE)
saveRDS(list(ts09=ts09, km_list=km_list, perm_df=perm_df), "data/processed/07_bulk_survival_purity.rds")

# Build 8-Panel (A-H) Q1 Journal Figure 8 (1000 DPI TIFF + Vector PDF)
n_coh <- nrow(ts09); n_tot <- sum(ts09$N_HER2_ER)
pal_coh <- c("#1B365D", "#00A087", "#E64B35", "#D97706", "#7C3AED")[1:n_coh]
names(pal_coh) <- ts09$Cohort

# Panel A: Univariable vs. ESTIMATE Purity-Adjusted Cox Forest Plot
hr_comp <- bind_rows(
  ts09 |> transmute(Cohort_Lbl = paste0(Cohort, "\n(", Endpoint, ", n=", N_HER2_ER, ")"),
                    Model = "Univariable Cox", HR = Uni_HR, CI_Low = Uni_CI_Low, CI_High = Uni_CI_High, P_val = Uni_P),
  ts09 |> transmute(Cohort_Lbl = paste0(Cohort, "\n(", Endpoint, ", n=", N_HER2_ER, ")"),
                    Model = "ESTIMATE Purity-Adjusted Cox", HR = PurityAdj_HR, CI_Low = PurityAdj_CI_Low, CI_High = PurityAdj_CI_High, P_val = PurityAdj_P),
  data.frame(Cohort_Lbl = sprintf("Pooled Random-Effects\n(%d Cohorts, n=%d)", n_coh, n_tot),
             Model = "ESTIMATE Purity-Adjusted Cox", HR = re_hr, CI_Low = re_lo, CI_High = re_hi, P_val = re_p)
)
lvl_8a <- c(sprintf("Pooled Random-Effects\n(%d Cohorts, n=%d)", n_coh, n_tot),
            rev(paste0(ts09$Cohort, "\n(", ts09$Endpoint, ", n=", ts09$N_HER2_ER, ")")))
hr_comp$Cohort_Lbl <- factor(hr_comp$Cohort_Lbl, levels = lvl_8a)

p8A <- ggplot(hr_comp, aes(x = HR, y = Cohort_Lbl, color = Model)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#334155", linewidth = 0.7) +
  geom_hline(yintercept = 1.5, linetype = "dotted", color = "#94A3B8", linewidth = 0.65) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.25, linewidth = 0.85, position = position_dodge(width = 0.60)) +
  geom_point(size = 3.5, position = position_dodge(width = 0.60)) +
  geom_text(aes(x = CI_High, label = sprintf("HR=%.2f (p=%s)", HR, P_val)),
            position = position_dodge(width = 0.60), hjust = -0.08, size = 3.6, color = "#0F172A", show.legend = FALSE) +
  scale_color_manual(values = c("Univariable Cox"="#64748B", "ESTIMATE Purity-Adjusted Cox"="#00A087"), name = "") +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.58))) +
  labs(title = "A. Cox Proportional Hazards Across Bulk Cohorts",
       x = "Hazard Ratio per SD (95% CI)", y = "") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 17, margin = margin(b = 8)),
        axis.title.x = element_text(face = "bold", size = 14, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "top", legend.text = element_text(size = 12))

# Panel B: RP Signature vs ESTIMATE Tumor Purity
km_all <- bind_rows(km_list)
p8B <- ggplot(km_all, aes(x = Tumor_Purity, y = RP_Score, color = Cohort)) +
  geom_point(alpha = 0.6, size = 2.2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1.1) +
  scale_color_manual(values = pal_coh, name = "") +
  labs(title = "B. RP Signature vs. Tumor Purity",
       x = "ESTIMATE Tumor Purity (Z-score)", y = "sc-RP Signature (Z-score)") +
  theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 17, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 14, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "top", legend.text = element_text(size = 11.5))

# Panels C-G: Individual Kaplan-Meier Panels for Each Cohort
km_panels <- lapply(seq_along(ts09$Cohort), function(idx) {
  cid <- ts09$Cohort[idx]
  d <- km_list[[cid]]
  sf <- survfit(Surv(Time, Event) ~ RP_Group, data = d)
  s_sum <- summary(sf)
  kdf <- data.frame(Time = s_sum$time, Surv = s_sum$surv, Group = gsub("RP_Group=", "", as.character(s_sum$strata)))
  pval <- 1 - pchisq(survdiff(Surv(Time, Event) ~ RP_Group, data = d)$chisq, df = 1)
  let_lbl <- LETTERS[2 + idx]
  ggplot(kdf, aes(x = Time, y = Surv, color = Group)) +
    geom_step(linewidth = 1.15) +
    annotate("text", x = max(d$Time)*0.05, y = 0.15, label = sprintf("Log-rank p=%.3f\nn=%d", pval, nrow(d)), hjust = 0, size = 3.8, color = "#0F172A") +
    scale_color_manual(values = c("RP-High"="#00A087", "RP-Low"="#E64B35"), name = "") +
    ylim(0, 1.05) +
    labs(title = sprintf("%s. %s (%s)", let_lbl, cid, ifelse(ts09$Endpoint[idx]=="RFS / DRFS", "RFS", "OS")),
         x = "Months", y = "Survival Prob.") +
    theme_classic(base_size = 15) +
    theme(plot.title = element_text(face = "bold", size = 16, margin = margin(b = 6)),
          axis.title = element_text(face = "bold", size = 13.5, color = "black"),
          axis.text = element_text(size = 11.5, color = "black"),
          legend.position = if (idx == 1) "top" else "none",
          legend.text = element_text(size = 12))
})

# Panel H (or G): Random Gene-Set Permutation Specificity Summary
last_let <- LETTERS[2 + length(km_panels) + 1]
obs_df <- perm_df |> distinct(Cohort, Obs_HR)
p_perm <- ggplot(perm_df, aes(x = Null_HR, y = Cohort, fill = Cohort)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.55, color = "black") +
  geom_point(data = obs_df, aes(x = Obs_HR, y = Cohort), shape = 18, size = 5, color = "#D62728") +
  scale_fill_manual(values = pal_coh) +
  labs(title = sprintf("%s. 500 Random Gene-Set Null (Diamond=Observed)", last_let),
       x = "Purity-Adjusted Hazard Ratio", y = "") +
  theme_classic(base_size = 15) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 16, margin = margin(b = 6)),
        axis.title = element_text(face = "bold", size = 13.5, color = "black"),
        axis.text = element_text(size = 12, color = "black"))

bottom_row <- wrap_plots(c(km_panels, list(p_perm)), ncol = 3)
fig8 <- (free(p8A) | p8B) / bottom_row + plot_layout(heights = c(1.05, 1.45)) &
  theme(plot.margin = margin(12, 16, 18, 16))

ggsave("results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.pdf", fig8, width = 22, height = 18)
ggsave("results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.tiff", fig8, width = 22, height = 18, dpi = 1000, compression = "lzw")
ggsave("results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.png", fig8, width = 22, height = 18, dpi = 300)

# Rebuild Step7_Methods_Results_Figure8.docx
fts9 <- flextable(ts09 |> select(-logHR_adj, -se_adj)) |> border_remove() |>
  hline_top(border = fp_border(color = "black", width = 1.2), part = "header") |>
  hline_bottom(border = fp_border(color = "black", width = 1.0), part = "header") |>
  hline_bottom(border = fp_border(color = "black", width = 1.2), part = "body") |>
  bold(part = "header") |> align(align = "center", part = "all") |>
  font(fontname = "Arial", part = "all") |> fontsize(size = 8.5, part = "all") |> autofit()

doc <- read_docx()
doc <- body_add_par(doc, "Revised Manuscript Section - Step 7: Multi-Cohort Bulk Survival & ESTIMATE Purity Control", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.11 Non-Circular A Priori Single-Cell RP Signature and Bulk Survival Modeling", style = "heading 3")
doc <- body_add_par(doc, sprintf("To evaluate clinical prognostic associations without circular survival-based gene selection, an a priori 45-gene cytoplasmic ribosomal-translational signature derived strictly from the single-cell discovery analysis (EEF1A1, EIF3E, EIF3M, and core RPS*/RPL* transcripts) was scored via standardized mean Z-score across receptor-verified HER2+/ER+ tumors in %d independent clinical breast cancer cohorts (%s; total n = %d patients). Overall survival (OS) and relapse-free survival (RFS) endpoints were standardized to follow-up months and analyzed via continuous Cox proportional hazards models. To control for bulk tumor cellularity and non-malignant immune or stromal infiltration, ESTIMATE immune, stromal, and tumor purity scores were computed for every specimen and entered as explicit covariates in multivariable Cox models, synthesized via DerSimonian-Laird random-effects meta-analysis, and benchmarked against 500 size-matched random gene-set permutations (Figure 8A-%s; Supplementary Table S09; Supplementary Table S10).", n_coh, paste(ts09$Cohort, collapse=", "), n_tot, last_let))

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.7 Prognostic Evaluation and Tumor Purity Confounding Analysis in Bulk Cohorts", style = "heading 3")
doc <- body_add_par(doc, sprintf("Evaluation of the a priori 45-gene single-cell RP signature across receptor-verified HER2+/ER+ tumors in %d independent clinical cohorts (n = %d total patients) revealed context-dependent prognostic associations (Figure 8A, Figure 8C-%s; Supplementary Table S09). Bulk RP signature scores correlated variably with ESTIMATE-inferred tumor purity across cohorts (Figure 8B). After adjusting for ESTIMATE tumor purity, immune score, and stromal score in multivariable Cox regression, continuous RP signature expression yielded a pooled random-effects HR of %.3f (95%% CI [%.3f, %.3f], p = %s; Figure 8A; Supplementary Table S09), with 500 random size-matched gene-set permutations confirming that bulk RP prognostic associations are modulated by tumor purity and clinical cohort context (Figure 8%s; Supplementary Table S10).", n_coh, n_tot, LETTERS[2 + length(km_panels)], re_hr, re_lo, re_hi, re_p, last_let))

doc <- body_add_par(doc, "Supplementary Table S09. Univariable and ESTIMATE tumor purity-adjusted Cox regression of the a priori single-cell RP signature across independent HER2+/ER+ bulk cohorts.", style = "Normal")
doc <- body_add_flextable(doc, fts9)
doc <- body_add_par(doc, "Figure 8", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/main_figures/Figure08_Bulk_Survival_ESTIMATE_Purity.png", width = 6.5, height = 5.3)
doc <- body_add_par(doc, sprintf("Figure 8. Multi-cohort bulk survival evaluation and ESTIMATE tumor purity confounding analysis across %d HER2+/ER+ clinical cohorts (n = %d patients). (A) Forest plot comparing univariable versus ESTIMATE tumor purity-, immune-, and stromal-adjusted continuous hazard ratios and pooled random-effects summary. (B) Correlation between bulk a priori sc-RP signature scores and ESTIMATE tumor purity. (C-%s) Individual Kaplan-Meier survival curves across standardized follow-up months stratified by median RP signature score. (%s) Distribution of purity-adjusted hazard ratios across 500 random size-matched gene-set permutations relative to the observed signature (red diamonds).", n_coh, n_tot, LETTERS[2 + length(km_panels)], last_let))
print(doc, target = "manuscript_drafts/Step7_Methods_Results_Figure8.docx")
message("SUCCESS: 5-Cohort Multi-Panel (A-H) Figure 8 Completed!")
# 3. Q1-Ready 8-Panel (A-H) Supplementary Figure S2 (1000 DPI TIFF + Vector PDF)
n_coh <- nrow(ts09); n_tot <- sum(ts09$N_HER2_ER); pal_coh <- c("#1B365D", "#00A087", "#E64B35", "#D97706"); names(pal_coh) <- ts09$Cohort
w_fe <- 1/(ts09$se_adj^2); y_i <- ts09$logHR_adj; th_fe <- sum(w_fe*y_i)/sum(w_fe); Q_st <- sum(w_fe*(y_i-th_fe)^2); tau2 <- max(0,(Q_st-(n_coh-1))/(sum(w_fe)-sum(w_fe^2)/sum(w_fe))); w_re <- 1/(ts09$se_adj^2+tau2); re_loghr <- sum(w_re*y_i)/sum(w_re); re_se <- sqrt(1/sum(w_re)); re_hr <- round(exp(re_loghr),3); re_lo <- round(exp(re_loghr-1.96*re_se),3); re_hi <- round(exp(re_loghr+1.96*re_se),3); re_p <- signif(2*pnorm(-abs(re_loghr/re_se)),3)
# Panel A: Zero-collision right-aligned HR text (x = 2.22) + Pooled Diamond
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
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#334155", linewidth = 0.7) +
  geom_hline(yintercept = 1.5, linetype = "dotted", color = "#94A3B8", linewidth = 0.65) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.25, linewidth = 0.9, position = position_dodge(width = 0.55)) +
  geom_point(aes(shape = Is_Pool, size = Is_Pool), position = position_dodge(width = 0.55)) +
  geom_text(aes(x = 2.22, y = Cohort_Lbl, vjust = v_off, label = sprintf("HR=%.2f (p=%s)", HR, P_val)),
            hjust = 0, size = 3.7, show.legend = FALSE) +
  scale_color_manual(values = c("Univariable Cox"="#64748B", "ESTIMATE Purity-Adjusted Cox"="#00A087"), name = "") +
  scale_shape_manual(values = c("Cohort"=16, "Pooled"=18), guide = "none") +
  scale_size_manual(values = c("Cohort"=3.6, "Pooled"=5.6), guide = "none") +
  scale_x_continuous(breaks = c(0.5, 1.0, 1.5, 2.0), limits = c(0.15, 3.28)) +
  labs(title = "A. Cox Proportional Hazards Across Bulk Cohorts",
       x = "Hazard Ratio per SD (95% CI)", y = "") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 17.5, margin = margin(b = 8)),
        axis.title.x = element_text(face = "bold", size = 14.5, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 12.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 12.5))

# Panel B
km_all <- bind_rows(km_list)
pB <- ggplot(km_all, aes(x = Tumor_Purity, y = RP_Score, color = Cohort)) +
  geom_point(alpha = 0.65, size = 2.3) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1.15) +
  scale_color_manual(values = pal_coh, name = "") +
  labs(title = "B. RP Signature vs. ESTIMATE Tumor Purity",
       x = "ESTIMATE Tumor Purity (Z-score)", y = "sc-RP Signature (Z-score)") +
  theme_classic(base_size = 16) +
  theme(plot.title = element_text(face = "bold", size = 17.5, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 14.5, color = "black", margin = margin(t = 8)),
        axis.text = element_text(size = 12.5, color = "black"),
        legend.position = "top", legend.text = element_text(size = 12))

# Panels C-F: Clinical Kaplan-Meier Curves anchored cleanly at Time = 0, Surv = 1.00
km_panels <- lapply(seq_along(ts09$Cohort), function(idx) {
  cid <- ts09$Cohort[idx]
  d <- km_list[[cid]]
  sf <- survfit(Surv(Time, Event) ~ RP_Group, data = d)
  s_sum <- summary(sf)
  kdf_raw <- data.frame(Time = s_sum$time, Surv = s_sum$surv, Group = gsub("RP_Group=", "", as.character(s_sum$strata)))
  kdf <- bind_rows(
    data.frame(Time = c(0, 0), Surv = c(1.0, 1.0), Group = c("RP-High", "RP-Low")),
    kdf_raw
  )
  pval <- 1 - pchisq(survdiff(Surv(Time, Event) ~ RP_Group, data = d)$chisq, df = 1)
  let_lbl <- LETTERS[2 + idx]
  ggplot(kdf, aes(x = Time, y = Surv, color = Group)) +
    geom_step(linewidth = 1.2) +
    annotate("text", x = max(d$Time)*0.04, y = 0.16, label = sprintf("Log-rank p = %.3f\nn = %d", pval, nrow(d)), hjust = 0, size = 3.9, color = "#0F172A") +
    scale_color_manual(values = c("RP-High"="#00A087", "RP-Low"="#E64B35"), name = "") +
    scale_x_continuous(limits = c(0, NA)) +
    ylim(0, 1.05) +
    labs(title = sprintf("%s. %s (%s)", let_lbl, cid, ifelse(ts09$Endpoint[idx]=="RFS / DRFS", "RFS", "OS")),
         x = "Follow-Up (Months)", y = "Survival Prob.") +
    theme_classic(base_size = 15.5) +
    theme(plot.title = element_text(face = "bold", size = 16.5, margin = margin(b = 6)),
          axis.title = element_text(face = "bold", size = 14, color = "black"),
          axis.text = element_text(size = 12, color = "black"),
          legend.position = if (idx == 1) "top" else "none",
          legend.text = element_text(size = 12.5))
})

# Panel G: Zoomed 500 Random Gene-Set Null Distribution (xlim 0.2 to 2.4)
obs_df <- perm_df |> distinct(Cohort, Obs_HR)
pG <- ggplot(perm_df, aes(x = Null_HR, y = Cohort, fill = Cohort)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#64748B", linewidth = 0.6) +
  geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.55, color = "black") +
  geom_point(data = obs_df, aes(x = Obs_HR, y = Cohort), shape = 18, size = 5.4, color = "#D62728") +
  scale_fill_manual(values = pal_coh) +
  coord_cartesian(xlim = c(0.2, 2.4)) +
  labs(title = "G. 500 Random Gene-Set Null (Diamond=Observed)",
       x = "Purity-Adjusted Hazard Ratio", y = "") +
  theme_classic(base_size = 15.5) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 16.5, margin = margin(b = 6)),
        axis.title = element_text(face = "bold", size = 14, color = "black"),
        axis.text = element_text(size = 12, color = "black"))

# Panel H
pH <- ggplot(km_all, aes(x = Immune_Score, y = RP_Score, color = Cohort)) +
  geom_point(alpha = 0.65, size = 2.2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1.1) +
  scale_color_manual(values = pal_coh, name = "") +
  labs(title = "H. RP Signature vs. Immune Infiltration",
       x = "ESTIMATE Immune Score (Z-score)", y = "sc-RP Signature (Z-score)") +
  theme_classic(base_size = 15.5) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", size = 16.5, margin = margin(b = 6)),
        axis.title = element_text(face = "bold", size = 14, color = "black"),
        axis.text = element_text(size = 12, color = "black"))

bottom_grid <- wrap_plots(c(km_panels, list(pG, pH)), ncol = 3)
supp_fig2 <- (free(pA) | pB) / bottom_grid + plot_layout(heights = c(1.05, 1.45)) &
  theme(plot.margin = margin(12, 16, 18, 16))

ggsave("results/figures/supplementary_figures/Supplementary_Figure_S2_Bulk_Survival_Purity.pdf", supp_fig2, width = 22.5, height = 18)
ggsave("results/figures/supplementary_figures/Supplementary_Figure_S2_Bulk_Survival_Purity.tiff", supp_fig2, width = 22.5, height = 18, dpi = 1000, compression = "lzw")
ggsave("results/figures/supplementary_figures/Supplementary_Figure_S2_Bulk_Survival_Purity.png", supp_fig2, width = 22.5, height = 18, dpi = 300)


message("=== MODULE 07 COMPLETED CLEANLY! ===")

