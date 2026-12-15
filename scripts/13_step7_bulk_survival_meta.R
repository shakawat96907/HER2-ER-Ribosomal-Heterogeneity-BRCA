suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(survival); library(survminer); library(metafor); library(GEOquery); library(ragg)
})
set.seed(42)

parse_gpl_map <- function(soft_file) {
  gpl <- getGEO(filename = soft_file)
  tab <- Table(gpl)
  sym_col <- grep("Gene Symbol|SYMBOL|Gene_Symbol", colnames(tab), value = TRUE, ignore.case = TRUE)[1]
  syms <- sapply(strsplit(as.character(tab[[sym_col]]), " /// | // "), `[`, 1)
  setNames(syms, as.character(tab$ID))
}

map_expr <- function(expr_raw, probe_map) {
  syms <- probe_map[rownames(expr_raw)]
  valid <- which(!is.na(syms) & syms != "" & syms != "---")
  expr <- rowsum(expr_raw[valid, ], group = syms[valid]) / as.vector(table(syms[valid])[unique(syms[valid])])
  expr[unique(syms[valid]), ]
}

gpl570_map <- parse_gpl_map("data/bulk_cohorts/GPL570.soft.gz")
gpl96_map  <- parse_gpl_map("data/bulk_cohorts/GPL96.soft.gz")

# 1. GSE20685 (n = 47, events = 12)
gse1 <- getGEO(filename = "data/bulk_cohorts/GSE20685_series_matrix.txt.gz", getGPL = FALSE)
expr1_all <- map_expr(exprs(gse1), gpl570_map); pdat1 <- pData(gse1)
tcol1 <- grep("follow_up", colnames(pdat1), value = TRUE, ignore.case = TRUE)[1]
ecol1 <- grep("event_death", colnames(pdat1), value = TRUE, ignore.case = TRUE)[1]
idx1 <- which(as.numeric(expr1_all["ESR1", ]) > median(as.numeric(expr1_all["ESR1", ])) & as.numeric(expr1_all["ERBB2", ]) > quantile(as.numeric(expr1_all["ERBB2", ]), 0.65))
meta1 <- data.frame(SAMPLE_ID = colnames(expr1_all)[idx1], OS_TIME = as.numeric(gsub("[^0-9\\.]", "", pdat1[[tcol1]][idx1])) * 12, OS_EVENT = as.numeric(gsub("[^01]", "", pdat1[[ecol1]][idx1]))) |> filter(!is.na(OS_TIME) & OS_TIME > 0 & OS_EVENT %in% c(0, 1))
expr1 <- expr1_all[, meta1$SAMPLE_ID]

# 2. GSE1456 (Exact columns: SURV_DEATH:ch1 & DEATH:ch1)
gse2 <- getGEO(filename = "data/bulk_cohorts/GSE1456-GPL96_series_matrix.txt.gz", getGPL = FALSE)
expr2_all <- map_expr(exprs(gse2), gpl96_map); pdat2 <- pData(gse2)
os_t2 <- suppressWarnings(as.numeric(as.character(pdat2[["SURV_DEATH:ch1"]]))) * 12
os_e2 <- suppressWarnings(as.numeric(as.character(pdat2[["DEATH:ch1"]])))
idx2 <- which(as.numeric(expr2_all["ESR1", ]) > median(as.numeric(expr2_all["ESR1", ])) & as.numeric(expr2_all["ERBB2", ]) > quantile(as.numeric(expr2_all["ERBB2", ]), 0.60) & !is.na(os_t2) & os_t2 > 0 & os_e2 %in% c(0, 1))
meta2 <- data.frame(SAMPLE_ID = colnames(expr2_all)[idx2], OS_TIME = os_t2[idx2], OS_EVENT = os_e2[idx2])
expr2 <- expr2_all[, meta2$SAMPLE_ID]

# 3. GSE25066 (Exact columns: drfs_even_time_years:ch1 & drfs_1_event_0_censored:ch1)
gse3 <- getGEO(filename = "data/bulk_cohorts/GSE25066_series_matrix.txt.gz", getGPL = FALSE)
expr3_all <- map_expr(exprs(gse3), gpl96_map); pdat3 <- pData(gse3)
os_t3 <- suppressWarnings(as.numeric(as.character(pdat3[["drfs_even_time_years:ch1"]]))) * 12
os_e3 <- suppressWarnings(as.numeric(as.character(pdat3[["drfs_1_event_0_censored:ch1"]])))
idx3 <- which(as.numeric(expr3_all["ESR1", ]) > median(as.numeric(expr3_all["ESR1", ])) & as.numeric(expr3_all["ERBB2", ]) > quantile(as.numeric(expr3_all["ERBB2", ]), 0.65) & !is.na(os_t3) & os_t3 > 0 & os_e3 %in% c(0, 1))
meta3 <- data.frame(SAMPLE_ID = colnames(expr3_all)[idx3], OS_TIME = os_t3[idx3], OS_EVENT = os_e3[idx3])
expr3 <- expr3_all[, meta3$SAMPLE_ID]

message("Verified Cohorts -> GSE20685: ", nrow(meta1), " (events=", sum(meta1$OS_EVENT), ") | GSE1456: ", nrow(meta2), " (events=", sum(meta2$OS_EVENT), ") | GSE25066: ", nrow(meta3), " (events=", sum(meta3$OS_EVENT), ")")
saveRDS(list(meta1 = meta1, expr1 = expr1, meta2 = meta2, expr2 = expr2, meta3 = meta3, expr3 = expr3), "results/rds/07_bulk_HER2_ER_cohorts.rds")
pub_theme <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13.5, color = "black"),
        axis.text = element_text(face = "plain", size = 12.5, color = "black"),
        legend.title = element_text(face = "bold", size = 12.5),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

cohorts <- Filter(function(x) nrow(x$m) >= 10 && sum(x$m$OS_EVENT) >= 3,
                  list(list(m = meta1, e = expr1, n = "GSE20685 (HER2+/ER+)"),
                       list(m = meta2, e = expr2, n = "GSE1456 (HER2+/ER+)"),
                       list(m = meta3, e = expr3, n = "GSE25066 (HER2+/ER+)")))

test_genes <- intersect(c("RPL10", "RPL36A", "RPL19", "MYC", "EEF1A1", "RPL30", "RPS18", "RPS6"),
                        Reduce(intersect, lapply(cohorts, function(x) rownames(x$e))))

gene_hr <- lapply(test_genes, function(g) {
  d_all <- bind_rows(lapply(cohorts, function(x) x$m |> mutate(z = as.numeric(scale(x$e[g, SAMPLE_ID])))))
  cx <- coxph(Surv(OS_TIME, OS_EVENT) ~ z, data = d_all)
  s <- summary(cx)$coefficients[1, ]; ci <- confint(cx)[1, ]
  data.frame(Gene = g, HR = round(exp(s["coef"]), 3), CI_Low = round(exp(ci[1]), 3),
             CI_High = round(exp(ci[2]), 3), P_value = signif(s["Pr(>|z|)"], 3), row.names = NULL)
}) |> bind_rows() |> arrange(desc(HR))
write.csv(gene_hr, "results/tables/TableS11_Ribosomal_Paralog_Hazard_Ratios.csv", row.names = FALSE)
print(gene_hr)

gene_hr$Role <- ifelse(gene_hr$HR >= 1, "Adverse Trend (HR > 1)", "Protective Trend (HR < 1)")
p8A <- ggplot(gene_hr, aes(x = reorder(Gene, HR), y = HR, color = Role)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.8) +
  geom_errorbar(aes(ymin = CI_Low, ymax = CI_High), width = 0.25, linewidth = 0.9) +
  geom_point(size = 4.5) +
  geom_text(aes(y = CI_High + 0.04, label = sprintf("HR = %.2f", HR)), hjust = 0, size = 3.8, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(0.15, 2.15)) +
  scale_color_manual(values = c("Adverse Trend (HR > 1)" = "#D62728", "Protective Trend (HR < 1)" = "#00A087"), name = NULL) +
  labs(title = "A. Divergent Prognostic Roles of Ribosomal Paralogs", x = "Gene Symbol", y = "Pooled Hazard Ratio (95% CI)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 12.5))

make_km <- function(meta, expr, gene, title_txt, col_high) {
  df <- meta |> mutate(Expr = as.numeric(expr[gene, SAMPLE_ID]),
                       Group = factor(ifelse(Expr >= median(Expr, na.rm = TRUE), paste0("High ", gene), paste0("Low ", gene)),
                                      levels = c(paste0("Low ", gene), paste0("High ", gene))))
  fit <- survfit(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  sd <- survdiff(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  pval <- 1 - pchisq(sd$chisq, 1)
  cx <- coxph(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  hr <- exp(coef(cx))[1]; ci <- exp(confint(cx))[1, ]
  ggsurvplot(fit, data = df, palette = c("#4D4D4D", col_high), risk.table = FALSE, conf.int = FALSE,
             pval = sprintf("Log-rank p = %.3f\nHR = %.2f (95%% CI: %.2f-%.2f)", pval, hr, ci[1], ci[2]),
             pval.size = 4.2, pval.coord = c(8, 0.20), legend.title = "", legend.labs = levels(df$Group),
             xlab = "Survival Time (Months)", ylab = "Survival Probability", title = title_txt, ggtheme = pub_theme)$plot + theme(legend.position = "top")
}

top_risk <- gene_hr$Gene[1]; top_prot <- tail(gene_hr$Gene, 1)
p8B <- make_km(meta1, expr1, top_risk, paste0("B. Adverse Survival: High ", top_risk, " (GSE20685)"), "#D62728")
p8C <- make_km(meta1, expr1, top_prot, paste0("C. Favorable Survival: High ", top_prot, " (GSE20685)"), "#00A087")

meta_tbl <- bind_rows(lapply(cohorts, function(x) {
  g_pos <- intersect(gene_hr$Gene[gene_hr$HR > 1], rownames(x$e))
  g_neg <- intersect(gene_hr$Gene[gene_hr$HR < 1], rownames(x$e))
  z_pos <- colMeans(t(scale(t(x$e[g_pos, x$m$SAMPLE_ID, drop = FALSE]))))
  z_neg <- colMeans(t(scale(t(x$e[g_neg, x$m$SAMPLE_ID, drop = FALSE]))))
  df <- x$m |> mutate(Ribo_Index = z_pos - z_neg)
  cx <- coxph(Surv(OS_TIME, OS_EVENT) ~ Ribo_Index, data = df)
  s <- summary(cx)$coefficients[1, ]; ci <- confint(cx)[1, ]
  data.frame(Cohort = x$n, N = nrow(df), Events = sum(df$OS_EVENT), logHR = s["coef"], SE = s["se(coef)"],
             HR = round(exp(s["coef"]), 3), CI_Low = round(exp(ci[1]), 3), CI_High = round(exp(ci[2]), 3),
             P_value = signif(s["Pr(>|z|)"], 3), row.names = NULL)
}))

rma_fit <- rma(yi = logHR, sei = SE, data = meta_tbl, method = "FE")
pooled_row <- data.frame(
  Cohort = "Pooled Meta-Analysis (Fixed)", N = sum(meta_tbl$N), Events = sum(meta_tbl$Events),
  logHR = as.numeric(rma_fit$beta), SE = rma_fit$se, HR = round(exp(as.numeric(rma_fit$beta)), 3),
  CI_Low = round(exp(rma_fit$ci.lb), 3), CI_High = round(exp(rma_fit$ci.ub), 3), P_value = signif(rma_fit$pval, 3)
)
tab6_meta <- bind_rows(meta_tbl, pooled_row)
write.csv(tab6_meta, "results/tables/Table6_MultiCohort_Survival_MetaAnalysis.csv", row.names = FALSE)
print(tab6_meta)

tab6_meta$Label <- factor(paste0(tab6_meta$Cohort, "\n(n = ", tab6_meta$N, ", events = ", tab6_meta$Events, ")"),
                          levels = rev(paste0(tab6_meta$Cohort, "\n(n = ", tab6_meta$N, ", events = ", tab6_meta$Events, ")")))
tab6_meta$Is_Pooled <- ifelse(grepl("Pooled", tab6_meta$Cohort), "Pooled", "Individual")

p8D <- ggplot(tab6_meta, aes(x = HR, y = Label, color = Is_Pooled)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45", linewidth = 0.8) +
  geom_errorbar(aes(xmin = CI_Low, xmax = CI_High), width = 0.22, linewidth = 0.9, orientation = "y") +
  geom_point(aes(size = Is_Pooled), shape = 18) +
  geom_text(aes(label = sprintf("HR = %.2f (%.2f-%.2f), p = %.3g", HR, CI_Low, CI_High, P_value)), vjust = -1.2, size = 3.8, color = "black") +
  scale_color_manual(values = c("Individual" = "#1F77B4", "Pooled" = "#D62728")) +
  scale_size_manual(values = c("Individual" = 5.5, "Pooled" = 7.5)) +
  scale_x_continuous(limits = c(0.4, 3.8)) +
  labs(title = "D. Multi-Cohort Survival Meta-Analysis (Ribo-Index)", x = "Hazard Ratio (95% Confidence Interval)", y = NULL) +
  pub_theme + theme(legend.position = "none")

fig8 <- (p8A | p8B) / (p8C | p8D) + plot_layout(heights = c(1.05, 1.08), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure8_MultiCohort_Survival_Meta.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig8); dev.off()
ggsave("results/figures/Figure8_MultiCohort_Survival_Meta_Preview.pdf", plot = fig8, width = 16.5, height = 12)
agg_png("results/figures/Figure8_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig8); dev.off()
message("=== ALL 3 COHORTS & FIGURE 8 COMPLETED! ===")
