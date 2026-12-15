# Single-Cell and Multi-Cohort Transcriptomic Dissection Reveals Ribosomal Biogenesis Heterogeneity, Receptor Switching, and Therapeutic Vulnerabilities in HER2+/ER+ Breast Cancer

**Platform:** `R (>= 4.5.1)` | **Core Frameworks:** `Seurat v5` · `CopyKAT` · `CellChat v2` · `Slingshot` · `glmnet` | **License:** `MIT`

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

### **Module 06: Independent External Single-Cell Validation (`06_external_scRNA_cohort_validation.R` | Figure 7)**
* **Procedure:** Receptor-verified single-cell replication in `GSE180286` (`GSM5457202`, `n = 4,361` epithelial cells).
* **Findings:** Stratified into `Ribo-High` (`n = 2,181`) and `Ribo-Low` (`n = 2,180`), robustly confirming significant upregulation of ***MYC*** (`0.137` vs. `0.084`, **`p = 1.27e-16`**) and ***EEF1A1*** (`2.572` vs. `2.012`, **`p = 4.13e-95`**) alongside `EMT` and `KRAS` pathway enrichment.

### **Module 07: Multi-Cohort Clinical Survival Meta-Analysis (`07_multicohort_survival_meta_analysis.R` | Supplementary Figure S1, Table 6)**
* **Procedure:** Univariate Cox proportional hazards modeling, Kaplan-Meier stratification, and fixed-effects inverse-variance meta-analysis (`metafor`) across `223` verified HER2+/ER+ patients (`GSE20685`, `GSE1456`, `GSE25066`).
* **Findings:** Higher expression of ***EEF1A1*** (`HR = 0.59, p = 0.00527`), ***RPS6*** (`HR = 0.63, p = 0.00871`), ***RPL36A*** (`HR = 0.72, p = 0.0239`), and ***RPS18*** (`HR = 0.67, p = 0.0348`) conferred favorable prognosis. Conversely, a composite Ribosomal-Deficiency Risk Score predicted significantly worse survival across cohorts (**Pooled HR = 2.11**, 95% CI: `1.33–3.34`, **`p = 0.00152`**).

### **Module 08: TME Immune Deconvolution & Therapeutic Drug Sensitivity (`08_tme_immune_infiltration_and_drug_ic50.R` | Figure 8, Table 7)**
* **Procedure:** 12-lineage `ssGSEA` immune infiltration profiling (`GSVA`) and relative half-maximal inhibitory concentration (`IC50`) pharmacogenomic modeling across 6 breast cancer agents.
* **Findings:** `High-Risk (Ribo-Low)` tumors exhibited significant depletion of anti-tumor **Th1 cells** (`p = 0.0305`) and **mast cells** (`p = 0.00949`). Crucially, `Low-Risk (Ribo-High)` tumors were significantly more sensitive to the anti-HER2 TKI **Lapatinib** (`p = 0.0241`), whereas `High-Risk (Ribo-Low)` tumors demonstrated superior sensitivity to cytotoxic chemotherapeutics: **Doxorubicin** (`p = 3.03e-05`), **Cisplatin** (`p = 5.05e-05`), and **Paclitaxel** (`p = 0.00743`).

### **Module 09: Machine Learning LASSO-Cox Signature & Clinical Nomogram (`09_lasso_cox_model_roc_and_nomogram.R` | Figure 9, Table 8)**
* **Procedure:** 10-fold cross-validated `LASSO-Cox` regression (`glmnet`), time-dependent `ROC` evaluation (`timeROC`), and quantitative clinical prognostic nomogram construction.
* **Findings:** Derived a parsimonious **three-gene 40S ribosomal signature** (`Risk Score = -0.2708 * RPS12 - 0.1668 * RPS3 - 0.0533 * RPS8`), stratifying `High-Risk` (`n = 111`) vs. `Low-Risk` (`n = 112`) patients with a **3.36-fold hazard difference** (**HR = 3.36**, 95% CI: `1.51–7.50`, **`p = 0.0017`**) and strong 1-, 3-, and 5-year predictive AUCs (**`0.733`**, **`0.681`**, and **`0.699`**).

---

## 4. Repository Directory Structure

```text
HER2-ER-Ribosomal-Heterogeneity-BRCA/
├── scripts/                                        # Reproducible R analysis pipeline (Modules 01–09)
│   ├── 01_scRNA_integration_and_clustering.R       # QC, receptor screening, Harmony integration & TME atlas
│   ├── 02_copykat_malignant_ribosomal_subtyping.R  # CopyKAT aneuploidy inference & AUCell ribosomal subtyping
│   ├── 03_pathway_enrichment_and_regulons.R        # Differential expression, Hallmark GSEA & DoRothEA regulons
│   ├── 04_cellchat_tme_intercellular_crosstalk.R   # CellChat v2 ligand-receptor network & signaling roles
│   ├── 05_slingshot_pseudotime_gene_kinetics.R     # Slingshot pseudotime trajectory & GAM gene kinetics
│   ├── 06_external_scRNA_cohort_validation.R       # External single-cell replication in GSE180286
│   ├── 07_multicohort_survival_meta_analysis.R     # Cox regression, Kaplan-Meier & fixed-effects meta-analysis
│   ├── 08_tme_immune_infiltration_and_drug_ic50.R  # 12-lineage ssGSEA deconvolution & therapeutic IC50 modeling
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

## 5. Authors & Affiliation

**Md. Shakawat Hossain<sup>1</sup>, Tasnuba Tasnim Tuba<sup>1</sup>, and Dr. Farjana Islam<sup>1,*</sup>**

<sup>1</sup>Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh.  
<sup>*</sup>**Corresponding Author:** Dr. Farjana Islam, Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh.

---

## 6. Data Availability & Citation

All single-cell and bulk transcriptomic datasets analyzed in this study are publicly accessible via the NCBI Gene Expression Omnibus (GEO) under accession numbers **`GSE176078`**, **`GSE161529`**, **`GSE180286`**, **`GSE20685`**, **`GSE1456`**, and **`GSE25066`**.
