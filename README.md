# Single-Cell and Multi-Cohort Transcriptomic Dissection Reveals Ribosomal Biogenesis Heterogeneity, Receptor Switching, and Therapeutic Vulnerabilities in HER2+/ER+ Breast Cancer

[![R](https://shields.io)](https://r-project.org)
[![Seurat](https://shields.io)](https://satijalab.org)
[![License: MIT](https://shields.io)](https://opensource.org)

---

## Executive Summary & Key Findings

Double-positive **HER2+/ER+ breast cancer** represents a clinically heterogeneous subtype governed by bidirectional crosstalk between estrogen receptor (`ESR1`) nuclear transcription and `ERBB2` membrane signaling. Using single-cell RNA sequencing (`36,118` cells across 5 receptor-verified primary tumors), external single-cell validation (`4,361` epithelial cells), and multi-cohort bulk clinical integration (`n = 223` HER2+/ER+ patients across 3 independent cohorts), this study establishes cytoplasmic ribosomal biogenesis as a central regulator of tumor evolution and therapy response:

1. **Binary Malignant Ribosomal Substates:** Aneuploid malignant cells (`n = 7,372`, inferred via `CopyKAT`) bifurcate into **Ribo-High Malignant** (`n = 3,687`) and **Ribo-Low Malignant** (`n = 3,685`) states (`p < 2.2e-16`).
2. **Oncogenic Driver & Pathway Divergence:** `Ribo-High` cells exhibit strong upregulation of ***MYC***, ***EEF1A1***, and ***ESR1*** alongside `MYC Targets V1/V2` enrichment, whereas `Ribo-Low` cells are enriched for ***ERBB2***, Epithelial-Mesenchymal Transition (`EMT`), and intensified `MIF-(CD74+CD44)` immunosuppressive signaling toward myeloid and T cells.
3. **Evolutionary Receptor Switching:** `Slingshot` pseudotime trajectory reconstruction demonstrates cellular progression from `Ribo-Low` (`PT = 0.0`) to `Ribo-High` (`PT = 48.2`; median `32.86` vs. `20.06`, `p < 2.2e-16`), driven by progressive ***ERBB2*** downregulation (`rho = -0.437`) and coordinated ***EEF1A1*** (`+0.484`), ***ESR1*** (`+0.402`), and ***MYC*** (`+0.280`) induction.
4. **Cross-Cohort Survival Meta-Analysis:** Across `223` bulk HER2+/ER+ patients, fixed-effects inverse-variance meta-analysis confirms that ribosomal-deficiency risk predicts significantly worse survival (**Pooled HR = 2.11**, 95% CI: `1.33–3.34`, **`p = 0.00152`**).
5. **TME Depletion & Therapeutic Vulnerability Switch:** `High-Risk (Ribo-Low)` tumors show significant depletion of anti-tumor **Th1 cells** (`p = 0.0305`) and **mast cells** (`p = 0.00949`), resistance to anti-HER2 therapy, and heightened sensitivity to **Doxorubicin** (`p = 3.03e-05`), **Cisplatin** (`p = 5.05e-05`), and **Paclitaxel** (`p = 0.00743`). Conversely, `Low-Risk (Ribo-High)` tumors are significantly more sensitive to **Lapatinib** (`p = 0.0241`).
6. **Three-Gene 40S Ribosomal Prognostic Signature:** 10-fold cross-validated `LASSO-Cox` regression identifies ***RPS12***, ***RPS3***, and ***RPS8***, stratifying `High-Risk` vs. `Low-Risk` patients (**HR = 3.36**, 95% CI: `1.51–7.50`, **`p = 0.0017`**; 1-, 3-, and 5-year AUCs: **`0.733`**, **`0.681`**, and **`0.699`**).

---

## Repository Structure

```text
HER2-ER-Ribosomal-Heterogeneity-BRCA/
├── scripts/                                        # Reproducible R analysis pipeline (Modules 01–09)
│   ├── 01_scRNA_integration_and_clustering.R       # QC, receptor screening, Harmony integration & TME annotation
│   ├── 02_copykat_malignant_ribosomal_subtyping.R  # CopyKAT aneuploidy inference & AUCell ribosomal stratification
│   ├── 03_pathway_enrichment_and_regulons.R        # Differential expression, MSigDB Hallmark GSEA & DoRothEA regulons
│   ├── 04_cellchat_tme_intercellular_crosstalk.R   # CellChat v2 ligand-receptor network & signaling roles
│   ├── 05_slingshot_pseudotime_gene_kinetics.R     # Slingshot trajectory inference & GAM gene kinetics
│   ├── 06_external_scRNA_cohort_validation.R       # External single-cell replication in GSE180286
│   ├── 07_multicohort_survival_meta_analysis.R     # Cox regression, Kaplan-Meier & fixed-effects meta-analysis
│   ├── 08_tme_immune_infiltration_and_drug_ic50.R  # 12-lineage ssGSEA deconvolution & therapeutic IC50 prediction
│   └── 09_lasso_cox_model_roc_and_nomogram.R       # LASSO-Cox feature selection, time-dependent ROC & nomogram
└── results/
    ├── figures/
    │   ├── main_figures/                           # Main Figures 2–9 (1000 DPI LZW TIFF + PDF previews)
    │   └── supplementary_figures/                  # Supplementary Figure S1 (1000 DPI TIFF + PDF preview)
    └── tables/
        ├── main_tables/                            # Main Tables 1–8 (Publication-ready statistical summaries)
        └── supplementary_tables/                   # Supplementary Tables S01–S13 (Complete data tables)
```

---

## Public Datasets Analyzed

| Cohort Role | GEO Accession | Platform / Modality | Verified HER2+/ER+ Sample Size |
| :--- | :--- | :--- | :--- |
| **Discovery scRNA-seq** | `GSE176078` | 10x Genomics scRNA-seq | 4 primary tumors (`23,234` cells) |
| **Discovery scRNA-seq** | `GSE161529` | 10x Genomics scRNA-seq | 1 primary tumor (`12,884` cells) |
| **External Validation scRNA-seq** | `GSE180286` | 10x Genomics scRNA-seq | 1 primary tumor (`GSM5457202`, `4,361` epithelial cells) |
| **Clinical Bulk Validation 1** | `GSE20685` | Affymetrix GPL570 | `n = 47` HER2+/ER+ patients (`12` events) |
| **Clinical Bulk Validation 2** | `GSE1456` | Affymetrix GPL96 | `n = 40` HER2+/ER+ patients (`7` events) |
| **Clinical Bulk Validation 3** | `GSE25066` | Affymetrix GPL96 | `n = 136` HER2+/ER+ patients (`13` events) |

---

## Authors & Affiliation

**Md. Shakawat Hossain<sup>1</sup>, Tasnuba Tasnim Tuba<sup>1</sup>, and Dr. Farjana Islam<sup>1,*</sup>**

<sup>1</sup>Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh.  
<sup>*</sup>**Corresponding Author:** Dr. Farjana Islam, Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh.

---

## Citation & Usage

If you use the analytical pipelines, gene signatures, or processed results from this repository, please cite this study and the corresponding NCBI GEO source datasets (`GSE176078`, `GSE161529`, `GSE180286`, `GSE20685`, `GSE1456`, and `GSE25066`).
