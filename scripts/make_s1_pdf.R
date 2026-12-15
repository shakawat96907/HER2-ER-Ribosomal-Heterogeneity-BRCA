library(dplyr); library(ggplot2); library(patchwork); library(survival); library(survminer)
d7 <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")
gene_hr <- read.csv("results/tables/supplementary_tables/TableS11_Ribosomal_Paralog_Hazard_Ratios.csv")
tab6_meta <- read.csv("results/tables/main_tables/Table6_MultiCohort_Survival_MetaAnalysis.csv")

pub_theme <- theme_classic(base_size = 15) + theme(plot.title = element_text(face = "bold", size = 15))
gene_hr$Sig <- ifelse(gene_hr$P_value < 0.05, "Significant (p < 0.05)", "Non-Significant (p >= 0.05)")
p8A <- ggplot(gene_hr, aes(x = reorder(Gene, -HR), y = HR, color = Sig)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(ymin = CI_Low, ymax = CI_High), width = 0.25, linewidth = 0.9) + geom_point(size = 4.5) +
  geom_text(aes(y = CI_High + 0.04, label = sprintf("HR=%.2f (p=%.3g)", HR, P_value)), hjust = 0, size = 3.6, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(0.35, 1.95)) +
  scale_color_manual(values = c("Significant (p < 0.05)" = "#00A087", "Non-Significant (p >= 0.05)" = "#7F7F7F"), name = NULL) +
  labs(title = "A. Pooled Cox Survival Impact Across 3 Cohorts (n = 223)", x = "Gene Symbol", y = "Hazard Ratio (95% CI)") + pub_theme + theme(legend.position = "top")

make_km <- function(meta, expr, gene, title_txt) {
  df <- meta |> mutate(Expr = as.numeric(expr[gene, SAMPLE_ID]), Group = factor(ifelse(Expr >= median(Expr, na.rm = TRUE), paste0("High ", gene), paste0("Low ", gene)), levels = c(paste0("Low ", gene), paste0("High ", gene))))
  fit <- survfit(Surv(OS_TIME, OS_EVENT) ~ Group, data = df)
  ggsurvplot(fit, data = df, palette = c("#D62728", "#00A087"), risk.table = FALSE, pval = TRUE, legend.title = "", legend.labs = levels(df$Group), xlab = "Survival Time (Months)", title = title_txt, ggtheme = pub_theme)$plot + theme(legend.position = "top")
}
p8B <- make_km(d7$meta1, d7$expr1, "EEF1A1", "B. EEF1A1 Survival (GSE20685)")
p8C <- make_km(d7$meta3, d7$expr3, "RPS6", "C. RPS6 Survival (GSE25066)")

tab6_meta$Label <- factor(paste0(tab6_meta$Cohort, "\n(n = ", tab6_meta$N, ")"), levels = rev(paste0(tab6_meta$Cohort, "\n(n = ", tab6_meta$N, ")")))
p8D <- ggplot(tab6_meta, aes(x = HR, y = Label, color = ifelse(grepl("Pooled", Cohort), "Pooled", "Ind"))) +
  geom_vline(xintercept = 1, linetype = "dashed") + geom_errorbar(aes(xmin = CI_Low, xmax = CI_High), width = 0.22, orientation = "y") + geom_point(size = 6, shape = 18) +
  geom_text(aes(label = sprintf("HR = %.2f (%.2f-%.2f), p = %.3g", HR, CI_Low, CI_High, P_value)), vjust = -1.2, size = 3.8, color = "black") +
  scale_color_manual(values = c("Ind" = "#1F77B4", "Pooled" = "#D62728")) + scale_x_continuous(limits = c(0.4, 6.8)) +
  labs(title = "D. Multi-Cohort Survival Meta-Analysis (n = 223)", x = "Hazard Ratio (95% CI)", y = NULL) + pub_theme + theme(legend.position = "none")

fig_s1 <- (p8A | p8B) / (p8C | p8D)
ggsave("results/figures/supplementary_figures/Supplementary_Figure_S1_Preview.pdf", plot = fig_s1, width = 16.5, height = 12)
