# Stage 3 (design.md §4-7): DE and enrichment for one exploratory target (array task -> target).
# Runs: primary (v3, WT k>=5), v3-ub sensitivity, depth-matched sensitivity (MUT n>=5), nCount-matched
# sensitivity (if |SMD| > 0.25), and 5 random-split negative controls. Gene- and set-level tables stay on HPC
# (private/); aggregate rows (counts only, T-ids) go to out/.
args <- commandArgs(TRUE); BASE <- args[1]; LIB <- args[2]
.libPaths(c(LIB, .libPaths()))
source(file.path(BASE, "qgp_nonclonal/code/gp_lib.R"))
P <- gp_paths(BASE)
TARGETS <- list(c("PALM11_E", "T3"), c("sAML1", "T8"), c("sAML1", "T1"))
task <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))
tg <- TARGETS[[task + 1]]; S <- tg[1]; T <- tg[2]
B <- 1000; MIN <- 30
PRIV <- file.path(P$PRIV, paste0(S, "_", T)); dir.create(PRIV, showWarnings = FALSE)

obj <- load_patient(P, S)
smd <- function(v, x) (mean(v[x == 1]) - mean(v[x == 0])) / sqrt((var(v[x == 1]) + var(v[x == 0])) / 2)

perm_chisq <- function(f, x, nperm = 10000, seed = 7) {
  stat <- function(xx) suppressWarnings(chisq.test(table(f, xx))$statistic)
  if (length(unique(f)) < 2) return(c(NA, NA))
  s0 <- stat(x); set.seed(seed)
  ns <- replicate(nperm, stat(sample(x)))
  c(s0, (1 + sum(ns >= s0)) / (nperm + 1))
}

run_mast <- function(set) {
  suppressPackageStartupMessages(library(MAST))
  options(mc.cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
  e <- log2(expm1(set$Y) + 1)
  cd <- data.frame(wellKey = set$cells, set$cov, genotype = factor(ifelse(set$x == 1, "MUT", "WT"), levels = c("WT", "MUT")))
  sca <- suppressMessages(FromMatrix(e, cData = cd, fData = data.frame(primerid = rownames(e)), check_sanity = FALSE))
  f <- if (nlevels(set$cov$cluster) > 1) ~ genotype + cdr + lnc + texpr + ldepth + cluster else ~ genotype + cdr + lnc + texpr + ldepth
  zz <- suppressMessages(zlm(f, sca, method = "bayesglm", ebayes = TRUE, parallel = TRUE))
  sm <- summary(zz, doLRT = "genotypeMUT")$datatable
  h <- sm[sm$contrast == "genotypeMUT" & sm$component == "H", c("primerid", "Pr(>Chisq)")]
  lf <- sm[sm$contrast == "genotypeMUT" & sm$component == "logFC", c("primerid", "coef", "z")]
  m <- merge(as.data.frame(h), as.data.frame(lf), by = "primerid")
  names(m) <- c("gene", "mast_p", "mast_logFC", "mast_z")
  m$mast_padj <- p.adjust(m$mast_p, "BH")
  m
}

summ <- list()
analyse <- function(label, set, sets, do_mast = FALSE, save_perm = FALSE, seed = 1) {
  n1 <- sum(set$x == 1); n0 <- sum(set$x == 0)
  row <- data.frame(sample = S, T = T, run = label, n_MUT = n1, n_WT = n0, n_genes = nrow(set$Y),
                    n_clusters = nlevels(set$cov$cluster))
  if (n1 < MIN || n0 < MIN) { row$status <- "skipped (< 30 in a group)"; summ[[label]] <<- row; return(NULL) }
  t0 <- Sys.time()
  res <- run_primary(set, B = B, seed = seed, ve = TRUE)
  tab <- res$table
  row$status <- "run"
  row$deg_q10 <- sum(tab$q_emp <= 0.10); row$deg_q10_up <- sum(tab$q_emp <= 0.10 & tab$t > 0)
  row$deg_q05 <- sum(tab$q_emp <= 0.05)
  row$ve_deg_q10 <- sum(tab$ve_q_emp <= 0.10)
  row$min_q <- min(tab$q_emp)
  row$rho_t_ve <- cor(tab$t, tab$ve_z, method = "spearman")
  for (v in c("lnc", "cdr", "texpr", "ldepth")) row[[paste0("smd_", v)]] <- smd(set$cov[[v]], set$x)
  if (do_mast) {
    m <- run_mast(set); tab <- merge(tab, m, by = "gene", all.x = TRUE)
    row$mast_deg_bh10 <- sum(tab$mast_padj <= 0.10, na.rm = TRUE)
    row$rho_t_mast <- cor(tab$t, tab$mast_z, method = "spearman", use = "complete.obs")
    top <- function(v) tab$gene[order(-abs(v))][1:100]
    row$top100_overlap_mast <- length(intersect(top(tab$t), top(tab$mast_z)))
  }
  en <- enrich(res, sets, seed = seed)
  for (coll in names(sets)) {
    e <- en[en$collection == coll, ]
    row[[paste0(coll, "_padj05")]] <- sum(e$padj <= 0.05)
    row[[paste0(coll, "_padj05_and_labelperm05")]] <- sum(e$padj <= 0.05 & e$p_labelperm <= 0.05)
    row[[paste0(coll, "_labelperm_min_p")]] <- min(e$p_labelperm)
  }
  if (row$deg_q10 >= 20) {
    suppressPackageStartupMessages(library(fgsea))
    degs <- tab$gene[tab$q_emp <= 0.10]
    ora <- do.call(rbind, lapply(names(sets), function(coll) {
      o <- as.data.frame(fora(sets[[coll]], degs, universe = tab$gene, minSize = 15, maxSize = 500)); o$collection <- coll; o }))
    row$ora_padj05 <- sum(ora$padj <= 0.05)
    saveRDS(ora[, c("pathway", "pval", "padj", "overlap", "size", "collection")], file.path(PRIV, paste0("ora_", label, ".rds")))
  } else row$ora_padj05 <- NA
  row$minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  saveRDS(tab, file.path(PRIV, paste0("genes_", label, ".rds")))
  saveRDS(en, file.path(PRIV, paste0("sets_", label, ".rds")))
  if (save_perm) saveRDS(list(tperm = res$tperm, genes = res$table$gene), file.path(PRIV, paste0("tperm_", label, ".rds")))
  summ[[label]] <<- row
  cat(sprintf("%s %s %s: n %d/%d genes %d DEG(q<=.1) %d VE %d GO %d H %d [%.1f min]\n", S, T, label, n1, n0, nrow(set$Y),
              row$deg_q10, row$ve_deg_q10, row$GOBP_padj05, row$HALLMARK_padj05, row$minutes))
  res
}

# ---------------- primary ----------------
prim <- build_set(P, S, T, obj, grp = "grp_k5")
sets <- gene_sets(rownames(prim$Y))
cat("gene sets:", paste(names(sets), lengths(sets), collapse = " "), "\n")
res <- analyse("primary_v3_k5", prim, sets, do_mast = TRUE, save_perm = TRUE)

# balance and composition (a phenotype in its own right; design §5)
comp <- list()
for (what in c("cluster", "aggregated_ct")) {
  f <- if (what == "cluster") as.character(prim$cov$cluster) else prim$agg_ct
  pc <- perm_chisq(f, prim$x)
  tb <- table(f, ifelse(prim$x == 1, "MUT", "WT"))
  comp[[what]] <- data.frame(sample = S, T = T, run = "primary_v3_k5", partition = what, n_levels = nrow(tb),
                             chisq = unname(pc[1]), p_perm = unname(pc[2]),
                             max_abs_diff_frac = max(abs(prop.table(tb, 2)[, "MUT"] - prop.table(tb, 2)[, "WT"])))
  saveRDS(tb, file.path(PRIV, paste0("composition_", what, ".rds")))
}
# target gene itself (reported apart; selection on depth makes WT higher by construction)
tgt <- data.frame(sample = S, T = T, target_det_all = prim$target_det,
                  target_mean_ln_MUT = mean(prim$cov$texpr[prim$x == 1]), target_mean_ln_WT = mean(prim$cov$texpr[prim$x == 0]),
                  depth_median_MUT = median(expm1(prim$cov$ldepth[prim$x == 1])), depth_median_WT = median(expm1(prim$cov$ldepth[prim$x == 0])))

# ---------------- sensitivities ----------------
analyse("sens_v3ub_k5", build_set(P, S, T, obj, grp = "ub_grp_k5"), sets)
dm <- build_set(P, S, T, obj, grp = "grp_k5", mut_min_n = 5)
analyse("sens_depthmatched_mut_n5", dm, sets)
if (sum(dm$x == 1) >= MIN) {
  for (what in c("cluster", "aggregated_ct")) {
    f <- if (what == "cluster") as.character(dm$cov$cluster) else dm$agg_ct
    pc <- perm_chisq(f, dm$x)
    tb <- table(f, ifelse(dm$x == 1, "MUT", "WT"))
    comp[[paste0(what, "_dm")]] <- data.frame(sample = S, T = T, run = "sens_depthmatched_mut_n5", partition = what,
      n_levels = nrow(tb), chisq = unname(pc[1]), p_perm = unname(pc[2]),
      max_abs_diff_frac = max(abs(prop.table(tb, 2)[, "MUT"] - prop.table(tb, 2)[, "WT"])))
  }
}
if (abs(smd(prim$cov$lnc, prim$x)) > 0.25) {
  # 1:1 nearest neighbour on log nCount within cluster, caliper 0.2 SD, without replacement
  cal <- 0.2 * sd(prim$cov$lnc); keep <- logical(length(prim$x))
  for (cl in levels(prim$cov$cluster)) {
    i1 <- which(prim$x == 1 & prim$cov$cluster == cl); i0 <- which(prim$x == 0 & prim$cov$cluster == cl)
    for (i in i1) {
      if (!length(i0)) break
      d <- abs(prim$cov$lnc[i0] - prim$cov$lnc[i]); j <- which.min(d)
      if (d[j] <= cal) { keep[c(i, i0[j])] <- TRUE; i0 <- i0[-j] }
    }
  }
  lab <- setNames(ifelse(prim$x[keep] == 1, "MUT", "WT"), prim$bc[keep])
  ms <- build_set(P, S, T, obj, labels = lab)
  analyse("sens_ncount_matched", ms, sets)
}

# ---------------- negative control: random splits of covered tumour cells ----------------
ct <- read.delim(P$CELLS(S, T), colClasses = c(bc = "character"))
pool <- intersect(ct$bc[ct$n >= 1], obj@meta.data$cell16)
n1 <- sum(prim$x == 1); n0 <- sum(prim$x == 0)
for (d in 1:5) {
  set.seed(5000 + d)
  pick <- sample(pool, n1 + n0)
  lab <- setNames(c(rep("MUT", n1), rep("WT", n0)), pick)
  analyse(sprintf("negctrl_random_%d", d), build_set(P, S, T, obj, labels = lab), sets, seed = 5000 + d)
}

out <- do.call(rbind, lapply(summ, function(r) { r[setdiff(unique(unlist(lapply(summ, names))), names(r))] <- NA; r }))
write.table(out, file.path(P$OUT, sprintf("de_summary_%s_%s.tsv", S, T)), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, comp), file.path(P$OUT, sprintf("composition_%s_%s.tsv", S, T)), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tgt, file.path(P$OUT, sprintf("target_gene_%s_%s.tsv", S, T)), sep = "\t", quote = FALSE, row.names = FALSE)
print(out)
