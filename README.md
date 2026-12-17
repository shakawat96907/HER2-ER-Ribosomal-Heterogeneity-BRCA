# Single-Cell and Multi-Cohort Transcriptomic Dissection Reveals Ribosomal Biogenesis Heterogeneity, Receptor Switching, and Therapeutic Vulnerabilities in HER2+/ER+ Breast Cancer

![Graphical Abstract](assets/Graphical_Abstract.png)


**Platform:** `R (>= 4.5.1)` | **Core Frameworks:** `Seurat v5` · `Harmony` · `CopyKAT` · `AUCell` · `DoRothEA` · `CellChat v2` · `Slingshot` · `GSVA` · `glmnet` · `metafor` | **License:** `MIT`

---

## 1. Scientific Rationale & Study Overview

Double-positive **HER2+/ER+ breast cancer** represents a clinically heterogeneous subtype governed by dynamic, bidirectional crosstalk between estrogen receptor (`ESR1`) nuclear transcription and `ERBB2` membrane receptor tyrosine kinase signaling. Therapeutic blockade of either pathway frequently triggers adaptive upregulation of the reciprocal signaling axis, leading to incomplete pathological response and late disease relapse.

While specialized ribosomes and altered translational control are increasingly recognized as drivers of oncogenic plasticity, the **single-cell translational architecture** of HER2+/ER+ tumors remains largely unexplored. In this study, we integrated multi-cohort single-cell RNA sequencing (`36,118` cells across 5 receptor-verified primary tumors), independent external single-cell validation (`4,361` epithelial cells), and multi-cohort bulk clinical transcriptomics (`n = 223` HER2+/ER+ patients across 3 independent cohorts) to dissect how cytoplasmic ribosomal biogenesis shapes malignant evolution, tumor microenvironment (TME) remodeling, and patient survival.

---

## 2. Cohorts & Datasets Analyzed

| Cohort Role | GEO Accession | Platform / Modality | Verified HER2+/ER+ Sample Size | Key Analytical Usage |
| :--- | :--- | :--- | :--- | :--- |
| **Discovery scRNA-seq 1** | `GSE176078` | 10x Genomics scRNA-seq | 4 primary tumors (`23,234` cells) | TME atlas, CopyKAT, AUCell, GSEA, DoRothEA, CellChat, Slingshot |
| **Discovery scRNA-seq 2** | `GSE161529` | 10x Genomics scRNA-seq | 1 primary tumor (`12,884` cells) | Batch-integrated discovery cohort (`36,118` total cells) |
| **External Validation scRNA-seq** | `GSE180286` | 10x Genomics scRNA-seq | 1 primary tumor (`GSM5457202`, `4,361` epithelial cells) | Single-cell replication of `MYC`, `EEF1A1`, and pathway enrichment |
| **Clinical Bulk Cohort 1** | `GSE20685` | Affymetrix GPL570 | `n = 47` HER2+/ER+ patients (`12` events) | Survival meta-analysis, ssGSEA immune profiling, IC50 & LASSO-Cox |
| **Clinical Bulk Cohort 2** | `GSE1456` | Affymetrix GPL96 | `n = 40` HER2+/ER+ patients (`7` events) | Independent survival validation, immune deconvolution & risk scoring |
| **Clinical Bulk Cohort 3** | `GSE25066` | Affymetrix GPL96 | `n = 136` HER2+/ER+ patients (`13` events) | Large-scale survival validation, chemotherapy sensitivity & nomogram |

---

## 3. Comprehensive Analytical Pipeline & Step-by-Step Findings

### **Module 01: Single-Cell Receptor Screening & TME Atlas (`01_scRNA_integration_and_clustering.R` | Figure 2, Table 1, Table S01)**
* **Procedure:** Primary breast tumors were screened at single-cell epithelial resolution (`EPCAM+`/`KRT18+`/`KRT8+`/`KRT19+`), retaining strictly double-positive tumors (`ESR1+ >= 5.0%` and `ERBB2+ >= 10.0%`). High-quality cells (`n = 36,118`) were batch-corrected using `Harmony` (`theta = 2.0`).
* **Findings:** Resolved **8 major TME cell lineages**: Epithelial cells (`n = 11,481; 31.79%`), T cells (`n = 10,803; 29.91%`), Myeloid cells (`n = 4,661; 12.90%`), CAFs (`n = 2,949; 8.16%`), Endothelial cells (`n = 2,367; 6.55%`), Plasma cells (`n = 1,622; 4.49%`), B cells (`n = 1,551; 4.29%`), and NK cells (`n = 684; 1.89%`).

### **Module 02: CopyKAT Aneuploidy Inference & Ribosomal Subtyping (`02_copykat_malignant_ribosomal_subtyping.R` | Figure 3, Table 2, Tables S02–S04)**
* **Procedure:** `CopyKAT` genomic copy-number inference separated aneuploid cancer cells from diploid normal epithelium, followed by `AUCell` scoring of cytoplasmic ribosomal protein (`RPS*`/`RPL*`) biogenesis.
* **Findings:** Separated **7,372 aneuploid malignant cells** from **4,109 diploid normal epithelial cells**. Malignant cells displayed significantly elevated ribosomal biogenesis (`p < 2.2e-16`) and bifurcated at the median (`0.1419`) into **Ribo-High Malignant (`n = 3,687`)** and **Ribo-Low Malignant (`n = 3,685`)** substates.

### **Module 03: Oncogenic Pathways & Transcription Factor Regulons (`03_pathway_enrichment_and_regulons.R` | Figure 4, Table 3, Tables S05–S06)**
* **Procedure:** Differential expression (`Wilcoxon rank-sum test`), `MSigDB` Hallmark Gene Set Enrichment Analysis (`GSEA`), and `DoRothEA` + `VIPER` transcription factor regulon activity inference.
* **Findings:** `Ribo-High` cells showed marked activation of ***MYC***, ***EEF1A1***, ***ESR1***, `MYC Targets V1/V2` (`NES = +2.89`), and `Oxidative Phosphorylation`, driven by `MYC`, `E2F4`, and `HIF1A` regulons. Conversely, `Ribo-Low` cells exhibited higher ***ERBB2*** expression, Epithelial-Mesenchymal Transition (`EMT`, `NES = -2.31`), and `FOXA1`/`GATA3`/`ESR1` regulon activity.

### **Module 04: Intercellular TME Communication (`04_cellchat_tme_intercellular_crosstalk.R` | Figure 5, Table 4, Table S07)**
* **Procedure:** `CellChat v2` ligand-receptor interactome modeling across all 9 malignant and stromal/immune compartments.
* **Findings:** `Ribo-Low Malignant` cells exhibited heightened outgoing signaling toward Myeloid and T cells, dominated by immunosuppressive **`MIF-(CD74+CD44)`**, **`MDK`**, and **`APP`** ligand-receptor axes.

### **Module 05: Pseudotime Evolutionary Trajectory & Receptor Switching (`05_slingshot_pseudotime_gene_kinetics.R` | Figure 6, Table 5)**
* **Procedure:** `Slingshot` principal curve trajectory inference and Generalized Additive Model (`GAM`) dynamic gene kinetics across `7,372` malignant cells.
* **Findings:** Mapped continuous cellular evolution from `Ribo-Low` (`Origin, PT = 0.0`) toward `Ribo-High` (`Terminal, PT = 48.2`; median `32.86` vs. `20.06`, **`p < 2.2e-16`**). Along this trajectory, ***ERBB2*** progressively declined (`rho = -0.4370`), accompanied by coordinated induction of ***EEF1A1*** (`+0.4836`), ***ESR1*** (`+0.4022`), ***RPS6*** (`+0.3921`), and ***MYC*** (`+0.2801`), alongside divergent paralog kinetics (`RPL10` `rho = -0.1820`).

### **Module 06: Independent External Single-Cell Validation (`06_external_scRNA_cohort_validation.R` | Figure 7, Tables S08–S10)**
* **Procedure:** Receptor-verified single-cell replication in `GSE180286` (`GSM5457202`, `n = 4,361` epithelial cells).
* **Findings:** Stratified into `Ribo-High` (`n = 2,181`) and `Ribo-Low` (`n = 2,180`), robustly confirming significant upregulation of ***MYC*** (`0.137` vs. `0.084`, **`p = 1.27e-16`**) and ***EEF1A1*** (`2.572` vs. `2.012`, **`p = 4.13e-95`**) alongside `EMT` and `KRAS` pathway enrichment.

### **Module 07: Multi-Cohort Clinical Survival Meta-Analysis (`07_multicohort_survival_meta_analysis.R` | Table 6, Supplementary Figure S1, Table S11)**
* **Procedure:** Univariate Cox proportional hazards modeling, Kaplan-Meier stratification, and fixed-effects inverse-variance meta-analysis (`metafor`) across `223` verified HER2+/ER+ patients (`GSE20685`, `GSE1456`, `GSE25066`).
* **Findings:** Higher expression of ***EEF1A1*** (`HR = 0.59, p = 0.00527`), ***RPS6*** (`HR = 0.63, p = 0.00871`), ***RPL36A*** (`HR = 0.72, p = 0.0239`), and ***RPS18*** (`HR = 0.67, p = 0.0348`) conferred favorable prognosis. Conversely, a composite Ribosomal-Deficiency Risk Score predicted significantly worse survival across cohorts (**Pooled HR = 2.11**, 95% CI: `1.33–3.34`, **`p = 0.00152`**).

### **Module 08: TME Immune Deconvolution & Therapeutic Drug Sensitivity (`08_tme_immune_infiltration_and_drug_ic50.R` | Figure 8, Table 7, Tables S12–S13)**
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


