# #171: 10x counts of the myeloid marker set (prespec §3) and of sAML1's target genes, for every sAML1 cell of
# 01_tme_annotation.rds. Output stays on HPC: <Q>/private/expr.tsv (cell16, nCount_RNA, one column per gene).
suppressPackageStartupMessages(library(Seurat))
Q <- Sys.getenv("Q171")
M <- c("LYZ", "S100A8", "S100A9", "CD14", "FCN1", "VCAN", "CST3", "MPO", "ELANE", "AZU1", "PRTN3", "CTSG",
       "CD34", "SPINK2", "CD33")
tg <- read.csv("/beegfs/scratch/ieo6129/scmseq/q79_full/runs/v3_sAML1/results/sAML1/sAML1_targets.csv")
targ <- unique(tg$gene)
stopifnot(length(intersect(M, targ)) == 0)
x <- readRDS("/hpcnfs/scratch/P_DIMA_SCMSEQ/softwares/phenotype_genotype/data/01_tme_annotation.rds")
x <- subset(x, subset = sample_id == "sAML1")
cnt <- GetAssayData(x, assay = "RNA", slot = "counts")
genes <- intersect(c(M, targ), rownames(cnt))
cat(sprintf("cells %d; marker genes found %d/%d; target genes found %d/%d\n", ncol(cnt),
            sum(M %in% rownames(cnt)), length(M), sum(targ %in% rownames(cnt)), length(targ)))
bc16 <- regmatches(colnames(cnt), regexpr("[ACGT]{16}", colnames(cnt)))
stopifnot(length(bc16) == ncol(cnt), !anyDuplicated(bc16))
out <- data.frame(cell16 = bc16, nCount_RNA = Matrix::colSums(cnt), t(as.matrix(cnt[genes, , drop = FALSE])),
                  check.names = FALSE)
dir.create(file.path(Q, "private"), showWarnings = FALSE)
write.table(out, file.path(Q, "private", "expr.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("EXTRACT171_OK\n")
