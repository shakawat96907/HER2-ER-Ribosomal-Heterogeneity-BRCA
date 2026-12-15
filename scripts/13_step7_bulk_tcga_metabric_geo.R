suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(survival); library(survminer); library(metafor); library(data.table); library(GEOquery); library(ragg)
})
set.seed(42)
options(timeout = 1200)

dir.create("data/bulk_cohorts", recursive = TRUE, showWarnings = FALSE)
base_hub <- "https://githubusercontent.com"

get_hub_file <- function(study, fname) {
  dest <- file.path("data/bulk_cohorts", paste0(study, "_", fname))
  if (!file.exists(dest)) {
    u <- paste(base_hub, study, fname, sep = "/")
    message("Downloading ", study, " -> ", fname)
    download.file(u, destfile = dest, mode = "wb", quiet = TRUE)
  }
  return(dest)
}

message("=== 1. Loading METABRIC HER2+/ER+ Cohort ===")
mb_clin <- fread(get_hub_file("brca_metabric", "data_clinical_patient.txt"), skip = 4, data.table = FALSE)
mb_samp <- fread(get_hub_file("brca_metabric", "data_clinical_sample.txt"), skip = 4, data.table = FALSE)
mb_meta <- inner_join(mb_clin, mb_samp, by = "PATIENT_ID") |>
  filter(ER_STATUS == "Positive" & HER2_STATUS == "Positive") |>
  mutate(OS_TIME = as.numeric(OS_MONTHS),
         OS_EVENT = ifelse(grepl("^1|DECEASED", OS_STATUS), 1, 0)) |>
  filter(!is.na(OS_TIME) & OS_TIME > 0 & !is.na(OS_EVENT))

mb_expr_raw <- fread(get_hub_file("brca_metabric", "data_mrna_illumina_microarray.txt"), data.table = FALSE)
mb_expr <- as.matrix(mb_expr_raw[, -(1:2)])
rownames(mb_expr) <- make.unique(as.character(mb_expr_raw$Hugo_Symbol))
common_mb <- intersect(mb_meta$SAMPLE_ID, colnames(mb_expr))
mb_meta <- mb_meta |> filter(SAMPLE_ID %in% common_mb)
mb_expr <- mb_expr[, mb_meta$SAMPLE_ID]

mb_cna_raw <- fread(get_hub_file("brca_metabric", "data_cna.txt"), data.table = FALSE)
mb_cna <- as.matrix(mb_cna_raw[, -(1:2)])
rownames(mb_cna) <- make.unique(as.character(mb_cna_raw$Hugo_Symbol))
common_cna <- intersect(mb_meta$SAMPLE_ID, colnames(mb_cna))
mb_cna <- mb_cna[, common_cna]
message("Verified METABRIC HER2+/ER+ patients: ", nrow(mb_meta), " (with CNA: ", length(common_cna), ")")

message("=== 2. Loading TCGA-BRCA HER2+/ER+ Cohort ===")
tcga_clin <- fread(get_hub_file("brca_tcga", "data_clinical_patient.txt"), skip = 4, data.table = FALSE)
tcga_meta <- tcga_clin |>
  filter(ER_STATUS_BY_IHC == "Positive" & IHC_HER2 == "Positive") |>
  mutate(SAMPLE_ID = paste0(PATIENT_ID, "-01"),
         OS_TIME = as.numeric(OS_MONTHS),
         OS_EVENT = ifelse(grepl("^1|DECEASED", OS_STATUS), 1, 0)) |>
  filter(!is.na(OS_TIME) & OS_TIME > 0 & !is.na(OS_EVENT))

tcga_expr_raw <- fread(get_hub_file("brca_tcga", "data_mrna_seq_v2_rsem.txt"), data.table = FALSE)
tcga_expr <- log2(as.matrix(tcga_expr_raw[, -(1:2)]) + 1)
rownames(tcga_expr) <- make.unique(as.character(tcga_expr_raw$Hugo_Symbol))
common_tcga <- intersect(tcga_meta$SAMPLE_ID, colnames(tcga_expr))
tcga_meta <- tcga_meta |> filter(SAMPLE_ID %in% common_tcga)
tcga_expr <- tcga_expr[, tcga_meta$SAMPLE_ID]
message("Verified TCGA-BRCA HER2+/ER+ patients: ", nrow(tcga_meta))
message("=== 3. Fetching External GEO Bulk Cohort (GSE20685) ===")
gse <- getGEO("GSE20685", GSEMatrix = TRUE, getGPL = TRUE)[[1]]
gse_expr_raw <- exprs(gse)
fdat <- fData(gse)
sym_col <- grep("Gene Symbol|SYMBOL", colnames(fdat), value = TRUE, ignore.case = TRUE)[1]
syms <- sapply(strsplit(as.character(fdat[[sym_col]]), " /// "), `[`, 1)
valid_idx <- which(!is.na(syms) & syms != "" & syms != "---")
gse_expr <- rowsum(gse_expr_raw[valid_idx, ], group = syms[valid_idx]) / as.vector(table(syms[valid_idx])[unique(syms[valid_idx])])
gse_expr <- gse_expr[unique(syms[valid_idx]), ]

pdat <- pData(gse)
esr1_v <- as.numeric(gse_expr["ESR1", ])
erbb2_v <- as.numeric(gse_expr["ERBB2", ])
dp_idx <- which(esr1_v > median(esr1_v) & erbb2_v > quantile(erbb2_v, 0.65))

time_col <- grep("follow_up|survival|time|year", colnames(pdat), value = TRUE, ignore.case = TRUE)[1]
event_col <- grep("event|death|status|relapse", colnames(pdat), value = TRUE, ignore.case = TRUE)[1]
geo_meta <- data.frame(
  SAMPLE_ID = colnames(gse_expr)[dp_idx],
  OS_TIME = as.numeric(gsub("[^0-9\\.]", "", pdat[[time_col]][dp_idx])) * 12,
  OS_EVENT = ifelse(grepl("1|dead|death|event|yes", pdat[[event_col]][dp_idx], ignore.case = TRUE), 1, 0)
) |> filter(!is.na(OS_TIME) & OS_TIME > 0)
geo_expr <- gse_expr[, geo_meta$SAMPLE_ID]
message("Verified GEO (GSE20685) HER2+/ER+ patients: ", nrow(geo_meta))

saveRDS(list(mb_meta = mb_meta, mb_expr = mb_expr, mb_cna = mb_cna,
             tcga_meta = tcga_meta, tcga_expr = tcga_expr,
             geo_meta = geo_meta, geo_expr = geo_expr), "results/rds/07_bulk_HER2_ER_cohorts.rds")

# Panel A: Genetic CNA Profile in METABRIC HER2+/ER+
cna_genes <- intersect(c("ERBB2", "MYC", "RPL30", "RPL19", "RPL36A", "RPS6", "EEF1A1", "RPL10"), rownames(mb_cna))
cna_df <- lapply(cna_genes, function(g) {
  vals <- mb_cna[g, ]
  data.frame(Gene = g, Amp_Gain = mean(vals > 0, na.rm = TRUE) * 100,
             Diploid = mean(vals == 0, na.rm = TRUE) * 100, Deletion = mean(vals < 0, na.rm = TRUE) * 100)
}) |> bind_rows()
write.csv(cna_df, "results/tables/TableS11_METABRIC_CNA_Frequencies.csv", row.names = FALSE)
print(cna_df)

cna_long <- cna_df |> pivot_longer(cols = c("Amp_Gain", "Diploid", "Deletion"), names_to = "Alteration", values_to = "Pct") |>
  mutate(Alteration = factor(Alteration, levels = c("Amp_Gain", "Diploid", "Deletion"), labels = c("Gain / Amplification", "Diploid (Neutral)", "Shallow / Deep Deletion")),
         Gene = factor(Gene, levels = rev(cna_genes)))

pub_theme <- theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 13.5, color = "black"),
        axis.text = element_text(face = "plain", size = 12.5, color = "black"),
        legend.title = element_text(face = "bold", size = 12.5),
        legend.text = element_text(face = "plain", size = 11.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

p8A <- ggplot(cna_long, aes(x = Gene, y = Pct, fill = Alteration)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5) +
  geom_text(aes(label = ifelse(Pct >= 6, sprintf("%.1f%%", Pct), "")), position = position_stack(vjust = 0.5), size = 3.6, color = "black") +
  coord_flip() + scale_y_continuous(expand = c(0, 0), limits = c(0, 101)) +
  scale_fill_manual(values = c("Gain / Amplification" = "#D62728", "Diploid (Neutral)" = "#E0E0E0", "Shallow / Deep Deletion" = "#1F77B4"), name = NULL) +
  labs(title = "A. Genetic CNA Profile in METABRIC HER2+/ER+", x = "Gene Symbol", y = "Patient Alteration Frequency (%)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(face = "italic", size = 12.5))

make_km <- function(meta, expr, gene, title_txt, col_high) {
  df <- meta |> mutate(Expr = as.numeric(expr[gene, SAMPLE_ID]),
                       Group = factor(ifelse(Expr >= median(Expr, na.rm = TRUE), paste0("High ", gene), paste0("Low ", gene)),
                                      levels = c(paste0("High ", gene), paste0("Low ", gene))))
  fit <- survfit(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  sd <- survdiff(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  pval <- 1 - pchisq(sd$chisq, 1)
  cx <- coxph(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  hr <- exp(coef(cx))[1]; ci <- exp(confint(cx))[1, ]
  ggsurvplot(fit, data = df, palette = c(col_high, "#4D4D4D"), risk.table = FALSE, conf.int = FALSE,
             pval = sprintf("Log-rank p = %.3f\nHR = %.2f (95%% CI: %.2f-%.2f)", pval, hr, ci[1], ci[2]),
             pval.size = 4.2, pval.coord = c(10, 0.22), legend.title = "", legend.labs = levels(df$Group),
             xlab = "Overall Survival (Months)", ylab = "Survival Probability", title = title_txt, ggtheme = pub_theme)$plot + theme(legend.position = "top")
}

p8B <- make_km(mb_meta, mb_expr, "RPL30", "B. Adverse Prognosis: High RPL30 (METABRIC)", "#D62728")
p8C <- make_km(mb_meta, mb_expr, "RPL10", "C. Favorable Prognosis: High RPL10 (METABRIC)", "#00A087")

calc_cohort_hr <- function(meta, expr, cname) {
  g_pos <- intersect(c("RPL30", "RPL36A", "RPS6", "EEF1A1"), rownames(expr))
  g_neg <- intersect(c("RPL10", "RPS18"), rownames(expr))
  z_pos <- colMeans(t(scale(t(expr[g_pos, meta$SAMPLE_ID, drop = FALSE]))))
  z_neg <- colMeans(t(scale(t(expr[g_neg, meta$SAMPLE_ID, drop = FALSE]))))
  df <- meta |> mutate(Ribo_Index = z_pos - z_neg)
  cx <- coxph(Surv(OS_TIME, OS_EVENT) ~ Ribo_Index, data = df)
  s <- summary(cx)$coefficients[1, ]; ci <- confint(cx)[1, ]
  data.frame(Cohort = cname, N = nrow(df), Events = sum(df$OS_EVENT), logHR = s["coef"], SE = s["se(coef)"],
             HR = round(exp(s["coef"]), 3), CI_Low = round(exp(ci[1]), 3), CI_High = round(exp(ci[2]), 3), P_value = signif(s["Pr(>|z|)"], 3))
}

meta_tbl <- bind_rows(
  calc_cohort_hr(mb_meta, mb_expr, "METABRIC (HER2+/ER+)"),
  calc_cohort_hr(tcga_meta, tcga_expr, "TCGA-BRCA (HER2+/ER+)"),
  calc_cohort_hr(geo_meta, geo_expr, "GEO GSE20685 (HER2+/ER+)")
)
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
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.22, linewidth = 0.9) +
  geom_point(aes(size = Is_Pooled), shape = 18) +
  geom_text(aes(label = sprintf("HR = %.2f (%.2f-%.2f), p = %.3g", HR, CI_Low, CI_High, P_value)), vjust = -1.1, size = 3.8, color = "black") +
  scale_color_manual(values = c("Individual" = "#1F77B4", "Pooled" = "#D62728")) +
  scale_size_manual(values = c("Individual" = 5.5, "Pooled" = 7.5)) +
  scale_x_continuous(limits = c(0.5, 3.2)) +
  labs(title = "D. Multi-Cohort Survival Meta-Analysis (Ribo-Risk Index)", x = "Hazard Ratio (95% Confidence Interval)", y = NULL) +
  pub_theme + theme(legend.position = "none")

fig8 <- (p8A | p8B) / (p8C | p8D) + plot_layout(heights = c(1.05, 1.08), widths = c(1.05, 1.15))
agg_tiff("results/figures/Figure8_MultiCohort_Survival_CNA.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig8); dev.off()
ggsave("results/figures/Figure8_MultiCohort_Survival_CNA_Preview.pdf", plot = fig8, width = 16.5, height = 12)
agg_png("results/figures/Figure8_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig8); dev.off()
message("=== STEP 7 COMPLETED SUCCESSFULLY! ===")
