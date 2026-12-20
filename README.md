# Single-Cell and Multi-Cohort Transcriptomic Dissection of Cytoplasmic Ribosomal Protein Expression in HER2+/ER+ Breast Cancer

**Platform:** `R (>= 4.5.1)` | **Core Frameworks:** `Seurat v5` · `Harmony` · `CopyKAT` · `AUCell` · `decoupleR/VIPER` · `CellChat v2` · `Slingshot` · `CytoTRACE` · `GSVA` · `ESTIMATE` · `oncoPredict` · `glmnet` · `metafor` | **License:** `MIT`

> **Status:** Major Revision Pipeline — Updated reproducible scripts, high-resolution figures (`1000 DPI`), and statistical tables are sequentially populated as each analytical module (`Modules 01–09`) completes.

## Repository Structure
- `data/`: Public GEO accession manifest (`dataset_manifest.csv`) and reproducible retrieval script (`00_download_public_datasets.R`).
- `scripts/`: Modular R scripts (`01` through `09`) implementing patient-aware single-cell and multi-cohort clinical validation.
- `results/figures/`: Publication-grade `1000 DPI` TIFF and vector PDF figures (`main_figures/` and `supplementary_figures/`).
- `results/tables/`: Publication-ready statistical tables (`main_tables/` and `supplementary_tables/`).

## Authors & Correspondence

| Author | Affiliation | Role |
| :--- | :--- | :--- |
| **Shakawat Hossain** | Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh | First Author (Bioinformatics & Data Analysis) |
| **Tasnuba Tasnim Tuba** | Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh | Co-Author (Curation & Validation) |
| **Dr. Farjana Islam\*** | Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh | Corresponding Author (`farjana-bmb@sust.edu`) |
