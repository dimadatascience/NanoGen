# #170: per-cell library size (nCount_RNA) of Leukemic cells, for the ambient-contamination sensitivity
# (decisions-166 §4.5). Writes cf/private/ncount_<S>.tsv; prints counts only.
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
.libPaths(c(LIB, .libPaths()))
suppressPackageStartupMessages(library(Seurat))
for (S in args[-(1:2)]) {
  x <- readRDS(file.path(BASE, "q96_pheno/out", paste0(S, "_leuk_amb.rds")))
  md <- x@meta.data[x$compartment96 == "Leukemic", ]
  d <- data.frame(cell16 = md$cell16, nCount = md$nCount_RNA)
  write.table(d, file.path(BASE, "qgp_nonclonal/cf/private", paste0("ncount_", S, ".tsv")), sep = "\t",
              quote = FALSE, row.names = FALSE)
  cat(S, nrow(d), "Leukemic cells; median nCount", median(d$nCount), "\n")
}
