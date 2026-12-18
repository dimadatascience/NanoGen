# Shared functions for the non-clonal genotype-phenotype analysis (design.md). No paths, no gene symbols:
# the base folder comes from the command line, and gene symbols are read from HPC-only tables.
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })

gp_paths <- function(BASE) {
  Q <- file.path(BASE, "qgp_nonclonal")
  list(Q = Q, OUT = file.path(Q, "out"), PRIV = file.path(Q, "private"),
       RDS = function(S) file.path(BASE, "q96_pheno/out", paste0(S, "_leuk_amb.rds")),
       CELLS = function(S, T) file.path(Q, "out/cells", paste0(S, "_", T, ".tsv")),
       CLUST = function(S) file.path(Q, "private", paste0("clusters_", S, ".tsv")),
       ELIG = file.path(Q, "out/elig_full.tsv"))
}

# Per-patient clustering of Leukemic cells, genotype-blind (design §5). Cached.
patient_clusters <- function(P, S, obj) {
  f <- P$CLUST(S)
  if (file.exists(f)) return(read.delim(f, colClasses = c("character", "character")))
  set.seed(20261218)
  x <- NormalizeData(obj, verbose = FALSE)
  x <- FindVariableFeatures(x, nfeatures = 2000, verbose = FALSE)
  x <- ScaleData(x, verbose = FALSE)
  x <- RunPCA(x, npcs = 20, verbose = FALSE, seed.use = 20261218)
  x <- FindNeighbors(x, dims = 1:20, verbose = FALSE)
  x <- FindClusters(x, resolution = 0.5, random.seed = 20261218, verbose = FALSE)
  d <- data.frame(cell16 = x$cell16, cluster = paste0("c", as.character(x$seurat_clusters)))
  write.table(d, f, sep = "\t", quote = FALSE, row.names = FALSE)
  d
}

load_patient <- function(P, S) {
  obj <- readRDS(P$RDS(S))
  obj <- subset(obj, cells = colnames(obj)[obj$compartment96 == "Leukemic"])
  cl <- patient_clusters(P, S, obj)
  obj$cluster <- cl$cluster[match(obj$cell16, cl$cell16)]
  obj
}

target_gene <- function(P, S, T) {
  e <- read.delim(P$ELIG, colClasses = "character")
  e$gene[e$sample == S & e$T == T]
}

# Build the analysis set. grp: column of the cells table ("grp_k5", "ub_grp_k5", ...). labels: optional
# named vector cell16 -> "MUT"/"WT" overriding the table (negative control). mut_min_n: depth-matched sensitivity.
build_set <- function(P, S, T, obj, grp = "grp_k5", labels = NULL, mut_min_n = 0, min_det = 0.10) {
  ct <- read.delim(P$CELLS(S, T), colClasses = c(bc = "character"))
  gene <- target_gene(P, S, T)
  if (is.null(labels)) {
    ct <- ct[ct[[grp]] %in% c("MUT", "WT"), ]
    ct <- ct[!(ct[[grp]] == "MUT" & ct$n < mut_min_n), ]
    lab <- setNames(ct[[grp]], ct$bc)
  } else lab <- labels
  cells <- colnames(obj)[obj$cell16 %in% names(lab)]
  cnt <- GetAssayData(obj, slot = "counts")[, cells, drop = FALSE]
  md <- obj@meta.data[cells, , drop = FALSE]
  b <- md$cell16
  depth <- ct$n[match(b, ct$bc)]
  if (!is.null(labels)) depth <- labels_depth(P, S, T, b)
  lib <- colSums(cnt)
  logn <- log1p(t(t(cnt) / lib) * 1e4)                       # LogNormalize, scale 1e4
  texpr <- if (gene %in% rownames(logn)) as.numeric(logn[gene, ]) else rep(0, length(cells))
  det <- rowMeans(cnt > 0)
  keep <- det >= min_det & rownames(cnt) != gene
  cl <- as.character(md$cluster)
  x <- as.integer(lab[b] == "MUT")
  # pool clusters with < 5 analysis cells (design §5)
  small <- names(which(table(cl) < 5)); cl[cl %in% small] <- "c_pooled"
  cov <- data.frame(cluster = factor(cl), lnc = log(lib), cdr = scale(colSums(cnt > 0) / nrow(cnt))[, 1],
                    texpr = texpr, ldepth = log1p(depth))
  list(S = S, T = T, gene = gene, cells = cells, bc = b, x = x, cov = cov,
       Y = as.matrix(logn[keep, , drop = FALSE]), counts = cnt, lib = lib,
       agg_ct = as.character(md$aggregated_ct), target_det = if (gene %in% rownames(cnt)) mean(cnt[gene, ] > 0) else NA)
}

labels_depth <- function(P, S, T, b) {
  ct <- read.delim(P$CELLS(S, T), colClasses = c(bc = "character"))
  d <- ct$n[match(b, ct$bc)]
  d[is.na(d)] <- 0
  d
}

design_Z <- function(cov) {
  f <- if (nlevels(cov$cluster) > 1) ~ cluster + lnc + cdr + texpr + ldepth else ~ lnc + cdr + texpr + ldepth
  model.matrix(f, cov)
}

# Within-cluster permutations of a 0/1 label; column 1 = observed.
perm_labels <- function(x, strata, B, seed) {
  set.seed(seed)
  M <- matrix(x, length(x), B + 1)
  for (s in unique(strata)) {
    i <- which(strata == s)
    if (length(i) > 1) for (b in 2:(B + 1)) M[i, b] <- x[i][sample.int(length(i))]
  }
  M
}

# Residualised OLS t for every gene x every label column (Frisch-Waugh). Returns G x (B+1) t and beta.
resid_t <- function(Y, Z, X) {
  q <- qr(Z)
  Yr <- t(qr.resid(q, t(Y)))
  Xr <- qr.resid(q, X)
  df <- ncol(Y) - q$rank - 1
  sxx <- colSums(Xr^2)
  BXY <- Yr %*% Xr
  syy <- rowSums(Yr^2)
  beta <- sweep(BXY, 2, sxx, "/")
  rss <- pmax(syy - sweep(BXY^2, 2, sxx, "/"), 1e-12)
  tt <- beta / sqrt(sweep(rss / df, 2, sxx, "/"))
  list(t = tt, beta = beta, df = df, sxx = sxx, s_resid = sqrt(rowSums(Yr^2) / (ncol(Y) - q$rank)))
}

# van Elteren stratified rank-sum z for each label column (labels permuted within strata keep n_c fixed).
van_elteren <- function(Y, strata, X) {
  z <- matrix(0, nrow(Y), ncol(X)); num <- z; vtot <- numeric(nrow(Y))
  for (s in unique(strata)) {
    i <- which(strata == s); n <- length(i); m <- sum(X[i, 1])
    if (m == 0 || m == n) next
    R <- t(apply(Y[, i, drop = FALSE], 1, rank))
    w <- 1 / (n + 1)
    tie <- apply(Y[, i, drop = FALSE], 1, function(v) { tb <- table(v); sum(tb^3 - tb) })
    E <- m * (n + 1) / 2
    V <- m * (n - m) / 12 * ((n + 1) - tie / (n * (n - 1)))
    num <- num + w * (R %*% X[i, , drop = FALSE] - E)
    vtot <- vtot + w^2 * V
  }
  num / sqrt(pmax(vtot, 1e-12))
}

# Empirical FDR from the pooled permutation null; gene-wise permutation p.
emp_fdr <- function(tobs, tperm) {
  a <- abs(tobs); nul <- sort(abs(as.vector(tperm))); B <- ncol(tperm)
  n_null <- (length(nul) - findInterval(a, nul, left.open = TRUE)) / B
  o <- order(a, decreasing = TRUE)
  n_obs <- rank(-a, ties.method = "max")
  fdr <- pmin(1, n_null / n_obs)
  q <- numeric(length(a)); q[o] <- rev(cummin(rev(fdr[o])))
  p <- (1 + rowSums(abs(tperm) >= a)) / (B + 1)
  list(q = q, p = p)
}

run_primary <- function(set, B = 1000, seed = 1, ve = TRUE) {
  Z <- design_Z(set$cov)
  X <- perm_labels(set$x, as.character(set$cov$cluster), B, seed)
  r <- resid_t(set$Y, Z, X)
  e <- emp_fdr(r$t[, 1], r$t[, -1, drop = FALSE])
  out <- data.frame(gene = rownames(set$Y), t = r$t[, 1], beta_ln = r$beta[, 1], log2_shift = r$beta[, 1] / log(2),
                    q_emp = e$q, p_perm = e$p, s_resid = r$s_resid, stringsAsFactors = FALSE)
  m1 <- rowMeans(expm1(set$Y[, set$x == 1, drop = FALSE])); m0 <- rowMeans(expm1(set$Y[, set$x == 0, drop = FALSE]))
  out$log2FC_raw <- log2((m1 + 0.01) / (m0 + 0.01))
  out$det_mut <- rowMeans(set$Y[, set$x == 1, drop = FALSE] > 0); out$det_wt <- rowMeans(set$Y[, set$x == 0, drop = FALSE] > 0)
  res <- list(table = out, tperm = r$t[, -1, drop = FALSE], X = X, df = r$df, sxx = r$sxx[1])
  if (ve) {
    z <- van_elteren(set$Y, as.character(set$cov$cluster), X)
    ez <- emp_fdr(z[, 1], z[, -1, drop = FALSE])
    res$table$ve_z <- z[, 1]; res$table$ve_q_emp <- ez$q
  }
  res
}

# Gene sets: GO BP (propagated, org.Hs.eg.db) and Hallmark (msigdbr), restricted to the universe, size 15-500.
gene_sets <- function(universe) {
  suppressPackageStartupMessages({ library(org.Hs.eg.db); library(AnnotationDbi); library(msigdbr) })
  go <- AnnotationDbi::select(org.Hs.eg.db, keys = "BP", keytype = "ONTOLOGYALL", columns = c("GOALL", "SYMBOL"))
  go <- unique(go[, c("GOALL", "SYMBOL")])
  go <- go[go$SYMBOL %in% universe, ]
  gol <- split(go$SYMBOL, go$GOALL)
  h <- msigdbr(species = "Homo sapiens", category = "H")
  hl <- split(h$gene_symbol, h$gs_name)
  hl <- lapply(hl, function(g) intersect(unique(g), universe))
  sz <- function(l) l[lengths(l) >= 15 & lengths(l) <= 500]
  list(GOBP = sz(gol), HALLMARK = sz(hl))
}

go_terms <- function(ids) {
  suppressPackageStartupMessages(library(GO.db))
  tt <- AnnotationDbi::select(GO.db, keys = ids, columns = "TERM", keytype = "GOID")
  setNames(tt$TERM, tt$GOID)
}

# fgsea plus a label-permutation p for each set (mean t of the set vs the within-cluster permutations).
enrich <- function(res, sets, seed = 1) {
  suppressPackageStartupMessages(library(fgsea))
  stats <- setNames(res$table$t, res$table$gene)
  stats <- stats[!duplicated(names(stats))]
  out <- list()
  # each run has its own gene universe (detection >= 10 % of its cells): restrict and re-filter set sizes
  sets <- lapply(sets, function(l) { l <- lapply(l, intersect, res$table$gene); l[lengths(l) >= 15 & lengths(l) <= 500] })
  for (coll in names(sets)) {
    set.seed(seed)
    fg <- fgseaMultilevel(sets[[coll]], stats, minSize = 15, maxSize = 500, eps = 0)
    M <- sparseMatrix(i = rep(seq_along(sets[[coll]]), lengths(sets[[coll]])),
                      j = match(unlist(sets[[coll]]), res$table$gene), x = 1,
                      dims = c(length(sets[[coll]]), nrow(res$table)))
    M <- Diagonal(x = 1 / pmax(rowSums(M), 1)) %*% M
    obs <- as.vector(M %*% res$table$t); nul <- as.matrix(M %*% res$tperm)
    pl <- (1 + rowSums(abs(nul) >= abs(obs))) / (ncol(nul) + 1)
    lp <- data.frame(pathway = names(sets[[coll]]), mean_t = obs, p_labelperm = pl)
    fg <- merge(as.data.frame(fg[, c("pathway", "pval", "padj", "NES", "size")]), lp, by = "pathway")
    fg$collection <- coll
    out[[coll]] <- fg[order(fg$pval), ]
  }
  do.call(rbind, out)
}
