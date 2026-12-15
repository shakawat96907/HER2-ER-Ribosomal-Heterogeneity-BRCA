suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggpubr); library(ragg); library(officer); library(flextable)
})

ext_epi <- readRDS("results/rds/06_external_GSE180286_epi.rds")
ext_gsea <- read.csv("results/tables/TableS10_External_Hallmark_GSEA.csv")
rep_genes <- intersect(c("MYC", "EEF1A1", "ESR1", "ERBB2"), rownames(ext_epi))

pub_theme <- theme_classic(base_size = 15.5) +
  theme(plot.title = element_text(face = "bold", size = 15.5, hjust = 0, margin = margin(b = 8)),
        axis.title = element_text(face = "bold", size = 14, color = "black"),
        axis.text = element_text(face = "plain", size = 13, color = "black"),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(face = "plain", size = 12.5, color = "black"),
        axis.line = element_line(linewidth = 0.85, color = "black"),
        plot.margin = margin(t = 14, r = 14, b = 10, l = 10))

p7A <- DimPlot(ext_epi, reduction = "umap", group.by = "Ribo_Subtype", cols = c("Ribo-High" = "#D62728", "Ribo-Low" = "#1F77B4"), pt.size = 0.5) +
  labs(title = "A. External GSE180286 Cohort (n = 4,361)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.title = element_blank(), legend.position = "top") +
  guides(color = guide_legend(override.aes = list(size = 4.5)))

p7B <- FeaturePlot(ext_epi, features = "Ribo_AUCell", pt.size = 0.5) +
  scale_color_viridis_c(option = "magma", name = "AUCell\nScore") +
  labs(title = "B. External Ribosomal Biogenesis Score", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme

vdf <- FetchData(ext_epi, vars = c("Ribo_Subtype", rep_genes)) |> pivot_longer(cols = all_of(rep_genes), names_to = "Gene", values_to = "Expression")
vdf$Gene <- factor(vdf$Gene, levels = rep_genes)
p7C <- ggplot(vdf, aes(x = Ribo_Subtype, y = Expression, fill = Ribo_Subtype)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.85, color = "black", linewidth = 0.5) +
  geom_boxplot(width = 0.16, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  facet_wrap(~Gene, scales = "free_y", nrow = 1) +
  stat_compare_means(method = "wilcox.test", label = "p.signif", label.x = 1.45, size = 4.8) +
  scale_fill_manual(values = c("Ribo-High" = "#D62728", "Ribo-Low" = "#1F77B4")) +
  labs(title = "C. External Replication of Key Drivers", x = "External Subpopulation", y = "Log-Normalized Expression") +
  pub_theme + theme(strip.text = element_text(face = "italic", size = 13), axis.text.x = element_text(angle = 30, hjust = 1, size = 11.5), legend.position = "none")

top_eg <- ext_gsea |> arrange(desc(NES)) |> head(6) |> mutate(Dir = "Enriched in Ribo-High")
p7D <- ggplot(top_eg, aes(x = reorder(Pathway, NES), y = NES, fill = Dir)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", NES)), hjust = -0.15, size = 4.0, color = "black") +
  coord_flip() + scale_y_continuous(limits = c(0, 4.3), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = c("Enriched in Ribo-High" = "#D62728"), name = NULL) +
  labs(title = "D. External Hallmark Pathway Enrichment (GSEA)", x = NULL, y = "Normalized Enrichment Score (NES)") +
  pub_theme + theme(legend.position = "top", axis.text.y = element_text(size = 11.5))

fig7 <- (p7A | p7B) / (p7C | p7D) + plot_layout(heights = c(1.05, 1.08), widths = c(1.05, 1.18))
agg_tiff("results/figures/Figure7_External_scRNA_Validation.tiff", width = 16.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig7); dev.off()
ggsave("results/figures/Figure7_External_scRNA_Validation_Preview.pdf", plot = fig7, width = 16.5, height = 12)
agg_png("results/figures/Figure7_Word.png", width = 16.5, height = 12, units = "in", res = 300); print(fig7); dev.off()

# Save clean Step 6 Word draft without awkward 1-row main table
doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 6: External Single-Cell Cohort Validation (GSE180286)", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.9 Independent External Single-Cell Validation", style = "heading 3")
doc <- body_add_par(doc, "To verify cross-cohort reproducibility of our ribosomal biogenesis findings in an independent patient population, single-cell RNA-sequencing matrices from primary breast tumors in GSE180286 (Xu et al., 2021; n = 5 primary specimens) were retrieved from GEO. Identical quality control thresholds (nFeature_RNA 200-7,500, nCount_RNA >= 500, percent.mt < 20%) and epithelial receptor verification criteria (ESR1 positivity >= 5.0% and ERBB2 positivity >= 10.0% within EPCAM+/KRT18+/KRT8+/KRT19+ cells) were applied. Verified double-positive epithelial cells were scored using AUCell with the cytoplasmic ribosomal gene signature, stratified at the median into Ribo-High and Ribo-Low subpopulations, and evaluated via two-sided Wilcoxon rank-sum tests and MSigDB Hallmark GSEA.", style = "Normal")
doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.6 Independent External Single-Cell Validation Confirms Translational Driver Enrichment", style = "heading 3")
doc <- body_add_par(doc, "Single-cell receptor screening across the five primary breast carcinomas in GSE180286 isolated GSM5457202 (n = 10,023 total cells; 4,361 epithelial cells) as a verified double-positive HER2+/ER+ tumor (epithelial ESR1+: 31.16%, ERBB2+: 17.52%), whereas four ER-low or HER2-low tumors were excluded (Supplementary Table S8). Stratification of the 4,361 external epithelial cells via AUCell into Ribo-High (n = 2,181; 50.01%) and Ribo-Low (n = 2,180; 49.99%) states (cohort median AUCell = 0.1495; Figure 7A-B) robustly replicated the core translational signature observed in the discovery cohort: Ribo-High cells exhibited markedly elevated expression of MYC (mean 0.137 vs. 0.084, p = 1.27e-16) and EEF1A1 (mean 2.572 vs. 2.012, p = 4.13e-95), alongside significant enrichment of Epithelial-Mesenchymal Transition (NES = +3.62, p.adj = 4.80e-09), Coagulation (NES = +2.24), Myogenesis (NES = +2.13), KRAS Signaling Up (NES = +2.10), and Hypoxia (NES = +1.95) pathways (Figure 7C-D; Supplementary Tables S9-S10).", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table Legends & Footnotes", style = "heading 3")
doc <- body_add_par(doc, "Supplementary Table S8. Receptor screening and AUCell ribosomal stratification across primary breast tumors in external validation cohort GSE180286 (n = 5). Footnote: Tumors required epithelial ESR1+ >= 5.0% and ERBB2+ >= 10.0% for retention; GSM5457202 (n = 4,361 epithelial cells; median AUCell = 0.1495) partitioned into 2,181 Ribo-High and 2,180 Ribo-Low cells.", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S9. Two-sided Wilcoxon rank-sum test comparison of MYC, EEF1A1, ESR1, and ERBB2 between Ribo-High and Ribo-Low external epithelial cells (n = 4,361).", style = "Normal")
doc <- body_add_par(doc, "Supplementary Table S10. Enriched MSigDB Hallmark pathways between Ribo-High and Ribo-Low subpopulations in GSE180286 (GSEA, BH p.adj < 0.05).", style = "Normal")
doc <- body_add_par(doc, "Figure 7", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure7_Word.png", width = 7.25, height = 5.27)
doc <- body_add_par(doc, "Figure 7. Independent external single-cell validation of ribosomal biogenesis heterogeneity in HER2+/ER+ breast cancer (GSE180286; sample GSM5457202, n = 4,361 epithelial cells). (A) UMAP projection stratified into Ribo-High (n = 2,181) and Ribo-Low (n = 2,180) subpopulations. (B) Continuous AUCell ribosomal biogenesis score across external epithelial cells. (C) Violin and box plots replicating MYC, EEF1A1, ESR1, and ERBB2 expression shifts (two-sided Wilcoxon rank-sum test; ****p < 0.0001, **p < 0.01, ns, not significant). (D) Bar plot of top enriched MSigDB Hallmark pathways with exact Normalized Enrichment Score (NES) labels.", style = "Normal")
print(doc, target = "manuscript_drafts/Step6_Methods_Results_Figure7.docx")
message("=== STEP 6 POLISHED & SAVED WITHOUT 1-ROW TABLE! ===")
