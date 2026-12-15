suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ggpubr); library(ragg); library(officer); library(flextable)
})

res8 <- readRDS("results/rds/08_immune_drug_sensitivity.rds")
d7   <- readRDS("results/rds/07_bulk_HER2_ER_cohorts.rds")
common_genes <- Reduce(intersect, list(rownames(d7$expr1), rownames(d7$expr2), rownames(d7$expr3)))
merged_expr <- cbind(t(scale(t(d7$expr1[common_genes, d7$meta1$SAMPLE_ID]))),
                     t(scale(t(d7$expr2[common_genes, d7$meta2$SAMPLE_ID]))),
                     t(scale(t(d7$expr3[common_genes, d7$meta3$SAMPLE_ID]))))

merged_meta <- res8$merged_meta; drug_ic50 <- res8$drug_ic50
imm_stats <- res8$imm_stats; icp_stats <- res8$icp_stats; drug_stats <- res8$drug_stats

pub_theme <- theme_classic(base_size = 18.5) +
  theme(plot.title = element_text(face = "bold", size = 18, hjust = 0, margin = margin(b = 12)),
        axis.title = element_text(face = "bold", size = 16.5, color = "black"),
        axis.text = element_text(face = "plain", size = 15, color = "black"),
        legend.title = element_text(face = "bold", size = 15),
        legend.text = element_text(face = "plain", size = 14.5, color = "black"),
        axis.line = element_line(linewidth = 1.0, color = "black"),
        axis.ticks = element_line(linewidth = 1.0, color = "black"),
        plot.margin = margin(t = 16, r = 16, b = 12, l = 12))

imm_plot <- imm_stats |>
  mutate(Sig = ifelse(P_value < 0.05, "Significant (p < 0.05)", "Not Significant (p >= 0.05)"),
         Stars = ifelse(P_value < 0.01, "**", ifelse(P_value < 0.05, "*", "")),
         Val_Label = sprintf("%+.3f%s", Diff, Stars))

p8A <- ggplot(imm_plot, aes(x = reorder(Immune_Cell, Diff), y = Diff, fill = Sig)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.55) +
  geom_hline(yintercept = 0, linewidth = 0.9, color = "black") +
  geom_text(aes(label = Val_Label, hjust = ifelse(Diff >= 0, -0.10, 1.10)), size = 4.8, color = "black") +
  annotate("text", x = 12.8, y = -0.075, label = "<- Depleted in High-Risk", size = 4.6, color = "#B2182B") +
  annotate("text", x = 12.8, y =  0.065, label = "Enriched in High-Risk ->", size = 4.6, color = "#2166AC") +
  coord_flip(clip = "off") +
  scale_x_discrete(expand = expansion(add = c(0.6, 1.2))) +
  scale_y_continuous(limits = c(-0.155, 0.135)) +
  scale_fill_manual(values = c("Significant (p < 0.05)" = "#D62728", "Not Significant (p >= 0.05)" = "#A6A6A6"), name = NULL) +
  labs(title = "A. TME Immune Infiltration Shift (High vs. Low Risk)", x = NULL, y = "Mean ssGSEA Score Difference") +
  pub_theme + theme(legend.position = "top")

icp_genes <- icp_stats$Gene
icp_long <- as.data.frame(t(merged_expr[icp_genes, ])) |> mutate(Risk_Group = merged_meta$Risk_Group) |> pivot_longer(cols = all_of(icp_genes), names_to = "Gene", values_to = "Z_Expr")
p8B <- ggplot(icp_long, aes(x = Gene, y = Z_Expr, fill = Risk_Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, color = "black", linewidth = 0.55) +
  stat_compare_means(aes(group = Risk_Group), method = "wilcox.test", label = "p.signif", label.y = 3.1, size = 5.4) +
  scale_y_continuous(limits = c(-3.3, 3.8)) +
  scale_fill_manual(values = c("Low-Risk (Ribo-High)" = "#1F77B4", "High-Risk (Ribo-Low)" = "#D62728"), name = NULL) +
  labs(title = "B. Immune Checkpoints & Antigen Presentation", x = NULL, y = "Z-Normalized Expression") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_text(face = "italic", angle = 30, hjust = 1))

drg_long <- drug_ic50 |> mutate(Risk_Group = merged_meta$Risk_Group) |> pivot_longer(cols = all_of(colnames(drug_ic50)), names_to = "Drug", values_to = "IC50")
p8C <- ggplot(drg_long, aes(x = Drug, y = IC50, fill = Risk_Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.68, alpha = 0.85, color = "black", linewidth = 0.55) +
  stat_compare_means(aes(group = Risk_Group), method = "wilcox.test", label = "p.signif", label.y = 1.6, size = 5.4) +
  scale_y_continuous(limits = c(-1.8, 2.0)) +
  scale_fill_manual(values = c("Low-Risk (Ribo-High)" = "#1F77B4", "High-Risk (Ribo-Low)" = "#D62728"), name = NULL) +
  labs(title = "C. Predicted Therapeutic Drug Sensitivity (IC50)", x = "Therapeutic Agent", y = "Estimated Relative IC50") +
  pub_theme + theme(legend.position = "top", axis.text.x = element_text(angle = 25, hjust = 1))

top2_drugs <- head(drug_stats$Drug, 2)
cor_long <- drug_ic50[, top2_drugs, drop = FALSE] |> mutate(Risk_Score = merged_meta$Risk_Score) |> pivot_longer(cols = all_of(top2_drugs), names_to = "Drug", values_to = "IC50")
p8D <- ggplot(cor_long, aes(x = Risk_Score, y = IC50, color = Drug)) +
  geom_point(alpha = 0.55, size = 2.2) + geom_smooth(method = "lm", se = TRUE, linewidth = 1.5) +
  stat_cor(method = "spearman", label.x = 0.25, label.y = c(1.44, 1.24), size = 5.2) +
  scale_y_continuous(limits = c(-1.3, 1.55)) +
  scale_color_manual(values = c("#D62728", "#1F77B4"), name = "Agent") +
  labs(title = "D. Risk Score vs. Drug IC50 Correlation", x = "Ribosomal-Deficiency Risk Score", y = "Estimated Relative IC50") +
  pub_theme + theme(legend.position = "top")

fig8 <- (p8A | p8B) / (p8C | p8D) + plot_layout(heights = c(1.08, 1.05), widths = c(1.08, 1.15))
agg_tiff("results/figures/Figure8_Immune_Drug_Sensitivity.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig8); dev.off()
ggsave("results/figures/Figure8_Immune_Drug_Sensitivity_Preview.pdf", plot = fig8, width = 16.5, height = 12)
agg_png("results/figures/Figure8_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig8); dev.off()
message("=== BIG-FONT FIGURE 8 RENDERED! ===")
