# Stage 2 (design.md §9): power before DE. Uses the group sizes and the label/covariate structure only:
# analytic detectable shift per gene, and a spike-in simulation on randomly relabelled cells.
# Labels are permuted within cluster x nanopore-depth bin, so the label-depth collinearity of the real
# design is kept while any real genotype effect is destroyed.
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
.libPaths(c(LIB, .libPaths()))
here <- file.path(BASE, "qgp_nonclonal/code"); source(file.path(here, "gp_lib.R"))
P <- gp_paths(BASE)
TARGETS <- list(c("PALM11_E", "T3"), c("sAML1", "T8"), c("sAML1", "T1"))
L2 <- c(0.5, 1, log2(3)); REPS <- 3; B <- 200
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))
tg <- TARGETS[[task + 1]]; S <- tg[1]; T <- tg[2]

obj <- load_patient(P, S)
set <- build_set(P, S, T, obj, grp = "grp_k5")
n1 <- sum(set$x == 1); n0 <- sum(set$x == 0)
cat(sprintf("%s %s: n_MUT %d n_WT %d genes %d clusters %d\n", S, T, n1, n0, nrow(set$Y), nlevels(set$cov$cluster)))

# --- analytic: detectable beta at 80 % power given the real label structure (sxx) and residual SD ---
Z <- design_Z(set$cov)
r <- resid_t(set$Y, Z, matrix(set$x))
mu <- rowMeans(expm1(set$Y))
tier <- cut(rank(mu) / length(mu), c(0, 1/3, 2/3, 1), labels = c("low", "mid", "high"))
an <- do.call(rbind, lapply(c(0.05, 1e-4), function(a) {
  d <- (qnorm(1 - a / 2) + qnorm(0.8)) * r$s_resid / sqrt(r$sxx[1]) / log(2)
  data.frame(sample = S, T = T, alpha = a, tier = c(levels(tier), "all"),
             median_log2_detectable = c(tapply(d, tier, median), median(d)),
             frac_genes_le_0.5 = c(tapply(d <= 0.5, tier, mean), mean(d <= 0.5)),
             frac_genes_le_1 = c(tapply(d <= 1, tier, mean), mean(d <= 1)))
}))
an$n_MUT <- n1; an$n_WT <- n0; an$n_genes <- nrow(set$Y)
# variance inflation of the genotype term from the covariates (depth collinearity)
an$vif_genotype <- 1 / (r$sxx[1] / sum((set$x - mean(set$x))^2))

# --- simulation: spike-ins by binomial thinning on relabelled cells ---
dbin <- cut(set$cov$ldepth, c(-Inf, log1p(c(2, 4, 8)), Inf))
strata <- paste(set$cov$cluster, dbin)
genes <- rownames(set$Y)
sim <- list()
for (rep in seq_len(REPS)) {
  set.seed(1000 + rep)
  xr <- perm_labels(set$x, strata, 1, 1000 + rep)[, 2]
  spk <- unlist(lapply(levels(tier), function(lv) sample(genes[tier == lv], 100)))
  for (l2 in L2) {
    cnt <- set$counts
    wt <- which(xr == 0)
    sub <- cnt[spk, wt, drop = FALSE]
    sub@x <- as.numeric(rbinom(length(sub@x), sub@x, 2^-l2))
    cnt[spk, wt] <- sub
    lib <- colSums(cnt)
    s2 <- set
    s2$Y <- as.matrix(log1p(t(t(cnt[genes, , drop = FALSE]) / lib) * 1e4))
    s2$cov$lnc <- log(lib); s2$cov$cdr <- scale(colSums(cnt > 0) / nrow(cnt))[, 1]
    s2$x <- xr
    res <- run_primary(s2, B = B, seed = 2000 + rep, ve = FALSE)$table
    hit <- res$q_emp <= 0.10
    isspk <- res$gene %in% spk
    for (lv in levels(tier)) {
      g <- spk[tier[match(spk, genes)] == lv]
      sim[[length(sim) + 1]] <- data.frame(sample = S, T = T, rep = rep, log2FC = l2, tier = lv,
                                           power = mean(hit[match(g, res$gene)]),
                                           false_hits = sum(hit & !isspk))
    }
    cat(sprintf("  rep %d log2FC %.2f: power %.2f, non-spiked hits %d\n", rep, l2, mean(hit[isspk]), sum(hit & !isspk)))
  }
}
sim <- do.call(rbind, sim)
write.table(an, file.path(P$OUT, sprintf("power_analytic_%s_%s.tsv", S, T)), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sim, file.path(P$OUT, sprintf("power_sim_%s_%s.tsv", S, T)), sep = "\t", quote = FALSE, row.names = FALSE)
print(an); print(aggregate(power ~ log2FC + tier, sim, mean))
