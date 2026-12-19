# #170 Stage A: genotype-blind Louvain labels (descriptive only) for eligible-target patients that have none.
# Same recipe and seed as design.md §5 (gp_lib.R patient_clusters, seed 20261218); existing label files are
# reused, never recomputed. Prints cluster sizes only.
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
.libPaths(c(LIB, .libPaths()))
source(file.path(BASE, "qgp_nonclonal/code/gp_lib.R"))
P <- gp_paths(BASE)
for (S in args[-(1:2)]) {
  existed <- file.exists(P$CLUST(S))
  obj <- load_patient(P, S)
  tb <- table(obj$cluster)
  cat(S, if (existed) "reused" else "computed", ncol(obj), "Leukemic cells;", length(tb), "clusters:",
      paste(names(tb), tb, sep = "=", collapse = " "), "\n")
}
