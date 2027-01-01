# Single-Cell and Multi-Cohort Transcriptomic Profiling Reveals Cytoplasmic Ribosomal-Protein Expression Heterogeneity and Microenvironmental Crosstalk in HER2+/ER+ Breast Cancer

**Platform:** `R (>= 4.5.1)` | **Core Frameworks:** `Seurat v5` · `Harmony` · `CopyKAT` · `AUCell` · `clusterProfiler` · `DoRothEA` · `CellChat v2` · `CytoTRACE` · `ESTIMATE` · `metafor` | **License:** MIT

> **Status:** Complete Reproducible Revision Pipeline (`Modules 00–08`) — All scripts, 1000 DPI LZW TIFF / vector PDF figures (`Figures 2–8`, `Supplementary Figures S1–S2`), and statistical tables (`Tables 1–6`, `Supplementary Tables S01–S12`) are verified and synchronized with the revised manuscript.

## Overview

This repository provides a transparent, end-to-end reproducible bioinformatics workflow dissecting intra-tumoral cytoplasmic ribosomal-protein (`RP`; *RPS*\*/*RPL*\*) and translational elongation (*EEF1A1*) heterogeneity in receptor-verified double-positive (**HER2+/ER+**) breast cancer.

Across **5 discovery primary tumors** (`36,138` quality-controlled cells; `8,792` `CopyKAT`-aneuploid malignant cells) and **12 independent external primary tumors** (`29,545` epithelial cells), alongside **4 bulk clinical survival cohorts** (*n* = 235 patients), **2 neoadjuvant chemotherapy trials** (*n* = 144 patients), and **empirical GDSC2 pharmacogenomics**, the pipeline controls for sequencing depth, mitochondrial fraction, cell-cycle phase, dissociation stress, single-cell pseudoreplication, chromosome `17q12` copy-number dosage, and `ESTIMATE` tumor purity.

## Public Datasets Analyzed

| Cohort Category | GEO / Database Accession | Analytical Role | Verified HER2+/ER+ Sample Size |
| :--- | :--- | :--- | :--- |
| **Discovery scRNA-seq** | `GSE176078`, `GSE161529` | Primary single-cell discovery, CNV inference, pseudobulk, regulons, TME & trajectory | 5 primary tumors (`36,138` cells; `8,792` malignant) |
| **External Primary scRNA-seq** | `GSE195861`, `GSE180286`, `GSE118389` | Independent primary-only single-cell meta-analysis (0% lymph-node/metastatic samples) | 12 primary tumors (`29,545` epithelial cells) |
| **Bulk Clinical Survival** | `GSE20685`, `GSE25066`, `GSE42568`, `GSE7390` | *A priori* 45-gene sc-RP signature survival & `ESTIMATE` tumor purity modeling | *n* = 235 patients across 4 cohorts |
| **Neoadjuvant Clinical Trials** | `GSE25066`, `GSE20194` | Empirical pathological complete response (`pCR`) vs. residual disease (`RD`) | *n* = 144 patients across 2 trials |
| **Cell-Line Pharmacology** | `GDSC2` (`cancerrxgene.org`) | Empirical `LN(IC50)` drug sensitivity across authenticated breast cancer cell lines | 5 HER2+/ER+ vs. 6 comparator cell lines |

## Step-by-Step Reproducible Pipeline (`Modules 00–08`)

1. **`scripts/00_download_public_datasets.R`** — Downloads and verifies raw expression matrices and clinical metadata from NCBI GEO (`data/dataset_manifest.csv`).
2. **`scripts/01_receptor_qc_harmony_tme.R`** — Enforces single-cell epithelial receptor verification (*ESR1*+ ≥ 5.0%, *ERBB2*+ ≥ 10.0%), sample-specific `DoubletFinder` doublet removal, `Harmony` integration (`iLISI`), and 8-lineage TME annotation (**Outputs:** `Figure 2`, `Table 1`, `Table S01`).
3. **`scripts/02_copykat_rp_confounder_control.R`** — Infers `CopyKAT` (`GRCh38`) single-cell CNVs (`8,792` aneuploid malignant vs. `4,225` diploid epithelial cells), runs Hartigan's dip test, stratifies within-tumor `RP-High` (*n* = 4,399) and `RP-Low` (*n* = 4,393) states, and fits confounder-adjusted multivariable models (**Outputs:** `Figure 3`, `Table 2`, `Table S02`).
4. **`scripts/03_pseudobulk_gsea_regulons.R`** — Performs patient-paired pseudobulk differential expression (`10` paired profiles) and non-circular MSigDB Hallmark `GSEA` (`clusterProfiler`) + `DoRothEA` TF regulon scoring after stripping all *RPS*\*/*RPL*\* genes (**Outputs:** `Figure 4`, `Table 3`, `Tables S03–S05`).
5. **`scripts/04_cellchat_tme_interactome.R`** — Runs 10-seed balanced bootstrap `CellChat v2` intercellular communication modeling (`31,913` cells across malignant `RP` substates and 7 TME compartments; reproducible in `≥5/10` seeds) (**Outputs:** `Figure 5`, `Table 4`, `Table S06`).
6. **`scripts/05_trajectory_chr17q12_cnv_control.R`** — Quantifies `CytoTRACE` differentiation potential, infers patient-aware `Harmony` pseudotime trajectories across all 5 discovery tumors, and adjusts models for chromosome `17q12` copy-number dosage (**Outputs:** `Figure 6`, `Table 5`, `Table S07`).
7. **`scripts/06_external_primary_sc_validation.R`** — Screens `GSE195861`, `GSE180286`, and `GSE118389` (excluding lymph-node/distant metastases) to curate `12` independent primary HER2+/ER+ tumors (`29,545` epithelial cells) and synthesizes within-tumor effects via DerSimonian–Laird random-effects meta-analysis (**Outputs:** `Figure 7`, `Figure S1`, `Table 6`, `Table S08`).
8. **`scripts/07_bulk_survival_purity_control.R`** — Evaluates the non-circular 45-gene *a priori* single-cell `RP` signature across `GSE20685`, `GSE25066`, `GSE42568`, and `GSE7390` (*n* = 235), adjusting Cox models for `ESTIMATE` tumor purity, immune, and stromal infiltration + 500 random gene-set permutations (**Outputs:** `Figure S2`, `Tables S09–S10`).
9. **`scripts/08_drug_response_pcr_validation.R`** — Evaluates baseline *a priori* `sc-RP` scores against pathological complete response (`pCR` vs. `RD`) in `GSE25066` (*n* = 120) and `GSE20194` (*n* = 24) and profiles empirical `GDSC2` `LN(IC50)` sensitivity across authenticated HER2+/ER+ cell lines (**Outputs:** `Figure 8`, `Tables S11–S12`).

## Repository Structure

```text
HER2-ER-Ribosomal-Heterogeneity-BRCA/
├── data/                     # GEO accession manifest (dataset_manifest.csv) & retrieval script
├── scripts/                  # Self-contained reproducible R modules (00 through 08)
├── results/
│   ├── figures/
│   │   ├── main_figures/            # Figures 2–8 (1000 DPI LZW TIFF + Vector PDF)
│   │   └── supplementary_figures/   # Supplementary Figures S1–S2
│   └── tables/
│       ├── main_tables/             # Tables 1–6 (CSV)
│       └── supplementary_tables/    # Supplementary Tables S01–S12 (CSV)
└── README.md


## Authors & Correspondence

**Shakawat Hossain<sup>1</sup>, Tasnuba Tasnim Tuba<sup>1</sup>, Farjana Islam<sup>1*</sup>**

<sup>1</sup>Dept. of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology, Sylhet-3114, Bangladesh

**Corresponding author name and email address:** Dr. Farjana Islam - farjana-bmb@sust.edu
