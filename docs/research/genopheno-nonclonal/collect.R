# Stage 4 (design.md §8): replication PALM11E T3 vs sAML1 T8, and the aggregate tables (T-ids, counts only).
# Gene- and set-level replication detail stays on HPC (private/replication_*.rds).
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
.libPaths(c(LIB, .libPaths()))
source(file.path(BASE, "qgp_nonclonal/code/gp_lib.R"))
P <- gp_paths(BASE)
rd <- function(pat) {
  f <- list.files(P$OUT, pattern = pat, full.names = TRUE)
  l <- lapply(f, read.delim)
  cols <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] }))
}
for (k in c("de_summary", "composition", "target_gene", "power_analytic", "power_sim")) {
  d <- rd(paste0("^", k, "_.*\\.tsv$"))
  if (k == "power_sim") d <- aggregate(cbind(power, false_hits) ~ sample + T + log2FC + tier, d, mean)
  write.table(d, file.path(P$OUT, paste0("agg_", k, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---------------- replication ----------------
A <- c("PALM11_E", "T3"); Bt <- c("sAML1", "T8")
pv <- function(t) file.path(P$PRIV, paste0(t[1], "_", t[2]))
ga <- readRDS(file.path(pv(A), "genes_primary_v3_k5.rds")); gb <- readRDS(file.path(pv(Bt), "genes_primary_v3_k5.rds"))
pa <- readRDS(file.path(pv(A), "tperm_primary_v3_k5.rds")); pb <- readRDS(file.path(pv(Bt), "tperm_primary_v3_k5.rds"))
sh <- intersect(ga$gene, gb$gene)
ta <- ga$t[match(sh, ga$gene)]; tb <- gb$t[match(sh, gb$gene)]
rho <- cor(ta, tb, method = "spearman")
nb <- pb$tperm[match(sh, pb$genes), , drop = FALSE]
rho_null <- apply(nb, 2, function(v) cor(ta, v, method = "spearman"))
p_rho <- (1 + sum(abs(rho_null) >= abs(rho))) / (length(rho_null) + 1)
topn <- function(t, n = 100) order(-abs(t))[1:n]
ia <- topn(ta); ib <- topn(tb)
conc_a <- mean(sign(ta[ia]) == sign(tb[ia])); conc_b <- mean(sign(ta[ib]) == sign(tb[ib]))
# null for sign concordance: A's top 100 against B's permuted t
conc_null <- apply(nb, 2, function(v) mean(sign(ta[ia]) == sign(v[ia])))
p_conc_a <- (1 + sum(conc_null >= conc_a)) / (length(conc_null) + 1)
sa <- readRDS(file.path(pv(A), "sets_primary_v3_k5.rds")); sb <- readRDS(file.path(pv(Bt), "sets_primary_v3_k5.rds"))
rep_sets <- list()
for (coll in unique(sa$collection)) {
  a <- sa[sa$collection == coll, ]; b <- sb[sb$collection == coll, ]
  m <- merge(a, b, by = "pathway", suffixes = c("_a", "_b"))
  sig_a <- m$pathway[m$padj_a <= 0.05]; sig_b <- m$pathway[m$padj_b <= 0.05]
  top_a <- m$pathway[order(m$pval_a)][1:20]; top_b <- m$pathway[order(m$pval_b)][1:20]
  both_top <- intersect(top_a, top_b)
  rep_sets[[coll]] <- data.frame(collection = coll, n_sets_shared = nrow(m),
    sig_A = length(sig_a), sig_B = length(sig_b), sig_both = length(intersect(sig_a, sig_b)),
    sig_both_same_sign = sum(sign(m$NES_a[m$pathway %in% intersect(sig_a, sig_b)]) == sign(m$NES_b[m$pathway %in% intersect(sig_a, sig_b)])),
    top20_overlap = length(both_top),
    top20_overlap_same_sign = sum(sign(m$NES_a[match(both_top, m$pathway)]) == sign(m$NES_b[match(both_top, m$pathway)])),
    top20_overlap_expected = 20 * 20 / nrow(m),
    rho_NES = cor(m$NES_a, m$NES_b, method = "spearman", use = "complete.obs"))
  saveRDS(m, file.path(P$PRIV, paste0("replication_sets_", coll, ".rds")))
}
rep <- data.frame(A = paste(A, collapse = " "), B = paste(Bt, collapse = " "), shared_genes = length(sh),
                  rho_t = rho, p_rho_perm = p_rho, null_rho_sd = sd(rho_null),
                  sign_conc_topA = conc_a, p_sign_conc_topA = p_conc_a, sign_conc_topB = conc_b)
write.table(rep, file.path(P$OUT, "agg_replication_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, rep_sets), file.path(P$OUT, "agg_replication_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(rep); print(do.call(rbind, rep_sets))
