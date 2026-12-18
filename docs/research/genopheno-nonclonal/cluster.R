# Per-patient genotype-blind clustering of Leukemic cells (design.md §5), cached for the later stages.
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
.libPaths(c(LIB, .libPaths()))
source(file.path(BASE, "qgp_nonclonal/code/gp_lib.R"))
P <- gp_paths(BASE)
for (S in c("PALM11_E", "sAML1")) {
  obj <- load_patient(P, S)
  tb <- table(obj$cluster)
  cat(S, ncol(obj), "Leukemic cells;", length(tb), "clusters:", paste(names(tb), tb, sep = "=", collapse = " "), "\n")
}
