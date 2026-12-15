# Public Datasets & Reproducible Data Retrieval

Large raw sequencing matrices (`>100 MB`) are excluded from version control in accordance with GitHub storage guidelines. All raw datasets are publicly hosted on the **NCBI Gene Expression Omnibus (GEO)** and summarized in `dataset_manifest.csv`.

## Quick Data Download
Run `Rscript data/00_download_public_datasets.R` from the repository root to automatically retrieve all six discovery and validation cohorts (`GSE176078`, `GSE161529`, `GSE180286`, `GSE20685`, `GSE1456`, and `GSE25066`).
