# Probe: metadata of the per-patient Leukemic+Ambiguous objects, and a side-library install of MAST + msigdbr.
# Prints column names and level counts only (no barcodes, no genes).
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
dir.create(LIB, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(LIB, .libPaths()))
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/2023-10-24"), timeout = 600)
for (p in c("MAST", "msigdbr")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "MAST") BiocManager::install("MAST", lib = LIB, update = FALSE, ask = FALSE, version = "3.17")
    else install.packages(p, lib = LIB)
  }
  cat(p, "available:", requireNamespace(p, quietly = TRUE), "\n")
}
suppressPackageStartupMessages(library(Seurat))
for (S in c("PALM07_E", "PALM11_E", "PALM21_E", "sAML1")) {
  x <- readRDS(file.path(BASE, "q96_pheno/out", paste0(S, "_leuk_amb.rds")))
  md <- x@meta.data
  cat("==", S, ncol(x), "cells,", nrow(x), "genes; cols:", paste(colnames(md), collapse = ","), "\n")
  for (cn in intersect(c("compartment96", "ct96", "seurat_clusters", "RNA_snn_res.0.5", "RNA_snn_res.0.8",
                         "harmony_clusters", "Phase", "aggregated_ct"), colnames(md))) {
    tb <- table(md[[cn]][md$compartment96 == "Leukemic"], useNA = "ifany")
    cat("  ", cn, ":", paste(names(tb), tb, sep = "=", collapse = " "), "\n")
  }
}
