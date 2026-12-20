# Ticket 84 intake: tumour compartment for the old-panel samples (AML4, AML5, sAML1).
# Source: SRSF2_AML phenotype_genotype Seurat objects (the census object 11_genotyped.rds lacks these samples).
# Prints aggregate tables only to the log; per-cell CSVs stay on the HPC.
suppressMessages(library(Seurat))
P <- "/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/scrnaseq/zhan_analysis/chiara_samples/to_Zhan/phenotype_genotype/data"
SEU <- "/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/seu_objects"
outdir <- "/beegfs/scratch/ieo6129/scmseq/q84_restart/annot"
dir.create(outdir, showWarnings = FALSE)
S <- c("AML4", "AML5", "sAML1")
for (f in c("final_seurat.rds", "00_malignant_non_malignant_annotation.rds", "01_tme_annotation.rds")) {
  cat("\n\n================ OBJECT", f, "================\n")
  md <- readRDS(file.path(P, f))@meta.data; invisible(gc())
  cat("columns:", paste(colnames(md), collapse = ", "), "\n")
  rn <- rownames(md)
  md$cell16 <- ifelse(grepl("[ACGT]{16}", rn), regmatches(rn, regexpr("[ACGT]{16}", rn)), NA)
  md$rn_shape <- gsub("[0-9]+", "<N>", gsub("[ACGT]{16}", "<BC16>", rn))
  scol <- intersect(c("sample_id", "sample", "orig.ident", "Sample"), colnames(md))
  for (k in scol) { cat("\n-- table", k, "\n"); print(table(md[[k]], useNA = "ifany")) }
  cats <- colnames(md)[sapply(md, function(x) (is.character(x) || is.factor(x)) && length(unique(x)) <= 40)]
  key <- scol[1]
  for (s in S) {
    sub <- md[!is.na(md[[key]]) & grepl(paste0("^", s, "$"), md[[key]]), , drop = FALSE]
    if (nrow(sub) == 0) for (k in scol) { sub <- md[md[[k]] %in% s, , drop = FALSE]; if (nrow(sub)) break }
    cat("\n######## SAMPLE", s, "cells", nrow(sub), "########\n")
    if (nrow(sub) == 0) next
    qc <- readLines(file.path(SEU, paste0(s, "_qc_10x_barcodes.txt")))
    tbd <- read.csv(file.path(SEU, paste0(s, "_T_B_barcodes.csv")), colClasses = "character")
    qc16 <- unique(regmatches(qc, regexpr("[ACGT]{16}", qc))); tb16 <- unique(regmatches(tbd$cell, regexpr("[ACGT]{16}", tbd$cell)))
    cat("QC", length(qc16), "TB", length(tb16), "TB in QC", sum(tb16 %in% qc16), "\n")
    print(table(shape = sub$rn_shape))
    cat("duplicated cell16:", sum(duplicated(sub$cell16)), "| seurat cells in QC:", sum(sub$cell16 %in% qc16),
        "| QC cells in seurat:", sum(qc16 %in% sub$cell16), "| TB in seurat:", sum(tb16 %in% sub$cell16), "\n")
    grp <- paste0(ifelse(sub$cell16 %in% qc16, "QC", "nonQC"), "_", ifelse(sub$cell16 %in% tb16, "TB", "nonTB"))
    for (k in setdiff(cats, c(scol, "rn_shape", "cell16"))) {
      cat("\n-- ", k, " x QC/TB\n"); print(table(sub[[k]], grp, useNA = "ifany"))
    }
    write.csv(cbind(cell16 = sub$cell16, sub[, setdiff(cats, c("rn_shape", "cell16")), drop = FALSE]),
              file.path(outdir, paste0("meta_", sub("\\.rds$", "", f), "_", s, ".csv")), row.names = FALSE)
  }
  rm(md); invisible(gc())
}
