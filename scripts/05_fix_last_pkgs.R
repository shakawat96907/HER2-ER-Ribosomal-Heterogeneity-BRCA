m <- paste0("https://cloud.", "r-project.org")
install.packages(c("meta", "harmony", "fields"), repos = m, type = "binary")
if (!requireNamespace("DoubletFinder", quietly = TRUE)) {
  remotes::install_github("chris-mcginnis-ucsf/DoubletFinder", repos = m, upgrade = "never")
}
message("VERIFIED: meta=", requireNamespace("meta", quietly=TRUE),
        " | harmony=", requireNamespace("harmony", quietly=TRUE),
        " | DoubletFinder=", requireNamespace("DoubletFinder", quietly=TRUE))