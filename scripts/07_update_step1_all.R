suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ggrepel); library(ragg); library(officer); library(flextable)
})

merged <- readRDS("results/rds/01_integrated_HER2_ER_seurat.rds")

pal_cells <- c(
  "Epithelial"   = "#E64B35",
  "T Cells"      = "#4DBBD5",
  "NK Cells"     = "#91D1C2",
  "B Cells"      = "#3C5488",
  "Plasma Cells" = "#7E6148",
  "Myeloid"      = "#00A087",
  "Fibroblasts"  = "#F39B7F",
  "Endothelial"  = "#8491B4"
)

sample_order <- c("GSM4909294", "GSM4909293", "GSM4909289", "GSM5354513", "GSM5354521")
merged$sample_id <- factor(merged$sample_id, levels = sample_order)

pub_theme <- theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 14.5, hjust = 0, margin = margin(b = 8)),
    axis.title = element_text(face = "bold", size = 13, color = "black"),
    axis.text = element_text(face = "plain", size = 12, color = "black"),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(face = "plain", size = 11.5, color = "black"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    plot.margin = margin(t = 14, r = 14, b = 10, l = 10)
  )

df_qc <- merged@meta.data |> group_by(sample_id, dataset) |> summarise(Cells = n(), .groups = "drop")
pA <- ggplot(df_qc, aes(x = factor(sample_id, levels = rev(sample_order)), y = Cells, fill = dataset)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.6) +
  geom_text(aes(label = format(Cells, big.mark = ",")), hjust = -0.15, size = 4.2, fontface = "plain", color = "black") +
  coord_flip() + scale_fill_manual(values = c("GSE161529" = "#00A087", "GSE176078" = "#3C5488"), name = "Cohort:") +
  scale_y_continuous(limits = c(0, 21500), expand = expansion(mult = c(0, 0.04)), labels = scales::comma) +
  labs(title = "A. High-Quality Singlets per Tumor (n = 5)", x = "Patient Sample ID", y = "Retained Singlets (Cells)") +
  pub_theme + theme(legend.position = "top", legend.background = element_rect(color = "grey80", linewidth = 0.4))

pB <- DimPlot(merged, reduction = "umap", group.by = "CellType_Clean", cols = pal_cells, pt.size = 0.35, label = TRUE, repel = TRUE, label.size = 4.2, label.box = TRUE) +
  labs(title = "B. Harmony-Integrated TME Atlas (n = 36,118)", x = "UMAP Dimension 1", y = "UMAP Dimension 2") +
  pub_theme + theme(legend.title = element_blank(), legend.position = "right", legend.key.size = unit(0.55, "cm")) +
  guides(color = guide_legend(override.aes = list(size = 4.5)))

dot_genes <- intersect(c("EPCAM", "KRT18", "ERBB2", "ESR1", "CD3D", "CD3E", "NKG7", "GNLY", "MS4A1", "CD79A", "MZB1", "JCHAIN", "CD68", "LYZ", "COL1A1", "DCN", "PECAM1", "VWF"), rownames(merged))
pC <- DotPlot(merged, features = dot_genes, group.by = "CellType_Clean", cols = c("#E8ECEF", "#B2182B"), dot.scale = 6.2) +
  labs(title = "C. Canonical Lineage & Receptor Markers", x = "Marker Genes", y = "Cell Lineage") +
  pub_theme + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic", size = 11.5), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8), legend.position = "right")

# Panel D: Wide bars (0.62) + Exact ordered percentages inside bars (>= 3.5%) & clean callouts (< 3.5%)
df_prop <- merged@meta.data |>
  count(sample_id, CellType_Clean) |>
  group_by(sample_id) |>
  arrange(sample_id, desc(CellType_Clean)) |>
  mutate(
    Pct = n / sum(n) * 100,
    ypos = cumsum(Pct) - 0.5 * Pct,
    lbl = ifelse(Pct > 0, sprintf("%.1f%%", Pct), "")
  )

pD <- ggplot(df_prop, aes(x = sample_id, y = Pct, fill = CellType_Clean)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.55) +
  geom_text(data = subset(df_prop, Pct >= 3.5),
            aes(y = ypos, label = lbl), size = 3.6, fontface = "plain", color = "black") +
  geom_text_repel(data = subset(df_prop, Pct > 0 & Pct < 3.5),
                  aes(x = as.numeric(sample_id) + 0.31, y = ypos, label = lbl),
                  size = 3.0, fontface = "plain", color = "black",
                  direction = "y", nudge_x = 0.08, hjust = 0,
                  segment.size = 0.35, segment.color = "grey35",
                  min.segment.length = 0, box.padding = 0.06, point.padding = 0,
                  max.overlaps = 50) +
  scale_fill_manual(values = pal_cells, name = "Cell Lineage") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 101)) +
  labs(title = "D. Cellular Composition per Tumor (n = 5)", x = "Patient Sample ID", y = "Relative Proportion (%)") +
  pub_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, size = 11.5), legend.position = "right", legend.key.size = unit(0.5, "cm"))

fig2_clean <- (pA | pB) / (pC | pD) + plot_layout(heights = c(1.05, 1.15), widths = c(1, 1.25))
agg_tiff("results/figures/Figure2_scRNA_Landscape.tiff", width = 15.5, height = 12, units = "in", res = 1000, compression = "lzw"); print(fig2_clean); dev.off()
ggsave("results/figures/Figure2_scRNA_Landscape_Preview.pdf", plot = fig2_clean, width = 15.5, height = 12)
agg_png("results/figures/Figure2_Word.png", width = 15.5, height = 12, units = "in", res = 300); print(fig2_clean); dev.off()
tab1 <- read.csv("results/tables/Table1_HER2_ER_Cohort_CellCounts.csv", row.names = 1, check.names = FALSE)
full_s1 <- read.csv("results/tables/TableS1_Full_Cohort_ER_HER2_Screening.csv")

tab1_clean <- cbind(`Sample ID` = rownames(tab1), tab1)
colnames(tab1_clean)[ncol(tab1_clean)] <- "Total Cells"
tot <- data.frame(matrix(c("Total", colSums(tab1_clean[, -1])), nrow = 1))
colnames(tot) <- colnames(tab1_clean)
tab1_clean <- rbind(tab1_clean, tot)
tab1_clean[, -1] <- lapply(tab1_clean[, -1], as.numeric)

tabs1_clean <- data.frame(
  `Dataset` = full_s1$Dataset, `Sample ID` = full_s1$Sample, `Total Cells` = full_s1$Total_Cells,
  `Epithelial Cells` = full_s1$Epi_Cells, `ESR1+ (%)` = full_s1$ESR1_Pos_Pct,
  `ERBB2+ (%)` = full_s1$ERBB2_Pos_Pct, `Cohort Status` = full_s1$Status, check.names = FALSE
)

doc <- read_docx()
doc <- body_set_default_section(doc, prop_section(page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6)))
doc <- body_add_par(doc, "Manuscript Draft - Step 1: Verified HER2+/ER+ scRNA-seq Cohort & TME Atlas", style = "heading 1")
doc <- body_add_par(doc, "2. Materials and Methods", style = "heading 2")
doc <- body_add_par(doc, "2.1 Single-Cell RNA-Sequencing Data Acquisition and Stringent HER2+/ER+ Cohort Curation", style = "heading 3")
doc <- body_add_par(doc, "Publicly available single-cell RNA-sequencing (scRNA-seq) datasets of primary human breast carcinomas were retrieved from the Gene Expression Omnibus (GEO) repository under accession numbers GSE176078 (Wu et al., 2021) and GSE161529 (Pal et al., 2021). To ensure strict molecular fidelity to the double-positive (HER2+/ER+, Luminal B-like HER2-enriched) breast cancer subtype and eliminate confounding transcriptional profiles from HER2+/ER- or triple-negative tumors, we implemented a unified two-tier clinical and single-cell receptor verification pipeline across all eight candidate HER2-positive primary breast tumor specimens (n = 2 clinically annotated HER2+/ER+ specimens from GSE176078 and n = 6 treatment-naive HER2-enriched specimens from GSE161529; Supplementary Table S1). For each candidate specimen, epithelial compartments (EPCAM+ or KRT18+ cells) were evaluated at single-cell resolution, retaining exclusively tumors exhibiting clinical HER2+/ER+ annotation or robust epithelial co-expression of estrogen receptor alpha (ESR1 positivity in >=5.0% of epithelial cells) and human epidermal growth factor receptor 2 (ERBB2 positivity in >=10.0% of epithelial cells).", style = "Normal")

doc <- body_add_par(doc, "2.2 Quality Control, Doublet Removal, Batch Integration, and Lineage Annotation", style = "heading 3")
doc <- body_add_par(doc, "All scRNA-seq preprocessing and integrative analyses were executed in R (v4.5.1) using Seurat (v5). Low-quality cells were filtered out based on detected gene counts (nFeature_RNA < 200 or > 7,500), unique molecular identifier counts (nCount_RNA < 500), or mitochondrial transcript proportions (percent.mt >= 20%). Potential heterotypic doublets were predicted and removed independently within each tumor specimen using DoubletFinder (v2.0.6) assuming a 6% expected doublet formation rate (pN = 0.25, pK = 0.09, top 15 principal components). Filtered singlet objects across the five verified HER2+/ER+ tumors were merged, log-normalized (NormalizeData), and scaled across the top 2,500 highly variable features while regressing out percent.mt. Inter-patient technical batch effects were harmonized using Harmony (RunHarmony, grouped by sample_id), followed by Uniform Manifold Approximation and Projection (RunUMAP, top 25 Harmony dimensions) and shared nearest-neighbor (SNN) graph-based clustering (FindNeighbors and FindClusters, resolution = 0.6). Eight distinct cellular compartments within the tumor microenvironment (TME) were annotated using canonical lineage markers: Epithelial cells (EPCAM, KRT8, KRT18, KRT19, ERBB2, ESR1), T cells (CD3D, CD3E, CD8A, CD4, IL7R), NK cells (NKG7, GNLY, KLRD1, NCAM1, CD3D-), B cells (MS4A1, CD79A, CD19), Plasma cells (MZB1, JCHAIN, IGHG1, XBP1), Myeloid cells (CD68, LYZ, AIF1, C1QA, FCGR3A), Fibroblasts (COL1A1, COL1A2, DCN, ACTA2, FAP), and Endothelial cells (PECAM1, VWF, PLVAP, CLDN5).", style = "Normal")

doc <- body_add_par(doc, "3. Results", style = "heading 2")
doc <- body_add_par(doc, "3.1 Single-Cell Transcriptomic Atlas and Cellular Architecture of Verified HER2+/ER+ Primary Breast Tumors", style = "heading 3")
doc <- body_add_par(doc, "To establish a high-confidence single-cell transcriptomic reference of double-positive (HER2+/ER+) breast cancer free from ER-negative or triple-negative subtype contamination, we systematically evaluated eight candidate HER2-positive primary breast tumors across GSE176078 (n = 2) and GSE161529 (n = 6) (Supplementary Table S1). In GSE176078, both clinically verified HER2+/ER+ specimens—GSM5354513 (CID3586; epithelial ESR1+: 4.37%, ERBB2+: 15.59%) and GSM5354521 (CID4066; epithelial ESR1+: 14.22%, ERBB2+: 75.93%)—were confirmed and retained. In GSE161529, single-cell epithelial receptor profiling across the six HER2-enriched tumors identified three specimens demonstrating robust co-expression of ESR1 and ERBB2: GSM4909289 (ESR1+: 39.73%, ERBB2+: 83.82%), GSM4909293 (ESR1+: 75.10%, ERBB2+: 86.62%), and GSM4909294 (ESR1+: 7.81%, ERBB2+: 67.17%), whereas three ER-low tumors (GSM4909290, GSM4909291, and GSM4909292; ESR1+ < 2.5%) were excluded.", style = "Normal")

doc <- body_add_par(doc, "Following stringent quality control filtering and DoubletFinder singlet selection across all five verified HER2+/ER+ primary tumors, a total of 36,118 high-quality single cells were retained for downstream analysis, with patient-level yields comprising 16,277 cells in GSM4909294, 5,775 cells in GSM5354513, 4,979 cells in GSM5354521, 4,951 cells in GSM4909293, and 4,136 cells in GSM4909289 (Figure 2A; Table 1). Harmony batch integration effectively harmonized inter-patient technical variability while preserving biological lineage segregation across eight major tumor microenvironment (TME) compartments (Figure 2B): epithelial cells (n = 13,282; 36.77%), T cells (n = 13,079; 36.21%), fibroblasts (n = 2,832; 7.84%), B cells (n = 2,367; 6.55%), myeloid cells (n = 1,590; 4.40%), NK cells (n = 1,295; 3.59%), endothelial cells (n = 968; 2.68%), and plasma cells (n = 705; 1.95%). Bubble dot-plot analysis of canonical lineage markers confirmed sharp cell-type specificity across all eight annotated clusters, with epithelial cells exhibiting strong co-expression of EPCAM, KRT18, ERBB2, and ESR1, validating their double-positive molecular identity (Figure 2C). Furthermore, patient-stratified compositional profiling across all five tumors highlighted pronounced inter-tumoral heterogeneity in malignant epithelial dominance (ranging from 9.18% in GSM5354521 to 76.81% in GSM4909289) versus adaptive lymphoid, innate immune, and stromal infiltration (Figure 2D).", style = "Normal")

doc <- body_add_par(doc, "Table 1. Cellular composition across eight distinct cell lineages in verified HER2+/ER+ primary breast tumor specimens (n = 5).", style = "heading 3")
ft1 <- flextable(tab1_clean)
ft1 <- theme_booktabs(ft1)
ft1 <- autofit(ft1)
ft1 <- bold(ft1, part = "header")
ft1 <- bold(ft1, i = nrow(tab1_clean), part = "body")
doc <- body_add_flextable(doc, ft1)

doc <- body_add_par(doc, "Supplementary Table S1. Clinical and single-cell epithelial ESR1 and ERBB2 receptor screening across all candidate HER2-positive breast tumors in GSE176078 and GSE161529 (n = 8).", style = "heading 3")
fts1 <- flextable(tabs1_clean)
fts1 <- theme_booktabs(fts1)
fts1 <- autofit(fts1)
fts1 <- bold(fts1, part = "header")
doc <- body_add_flextable(doc, fts1)

doc <- body_add_par(doc, "Figure 2", style = "heading 3")
doc <- body_add_img(doc, src = "results/figures/Figure2_Word.png", width = 7.25, height = 5.61)
doc <- body_add_par(doc, "Figure 2. Single-cell transcriptomic landscape of verified HER2+/ER+ primary breast cancer (n = 5 tumors; 36,118 cells). (A) Horizontal bar chart showing the number of high-quality singlets retained per patient specimen across GSE161529 and GSE176078 following quality control and DoubletFinder filtering. (B) Harmony-integrated UMAP projection of 36,118 single cells color-coded and directly labeled across eight distinct cell lineages. (C) Bubble dot plot displaying average normalized expression (color gradient) and percentage of expressing cells (dot size) for canonical lineage markers, ERBB2, and ESR1. (D) Stacked bar chart illustrating all relative cellular proportions (%) with explicit lineage legend across all five HER2+/ER+ tumors ordered consistently with Panel A.", style = "Normal")

print(doc, target = "manuscript_drafts/Step1_Methods_Results_Figure2.docx")
message("=== Figure 2D wide bars & exact percentages synced to Word and GitHub! ===")