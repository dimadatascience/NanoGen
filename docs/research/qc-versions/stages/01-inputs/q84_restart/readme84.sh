#!/bin/bash
# Append the ticket 84 section (inputs + target key) to the HPC README. Run once.
set -euo pipefail
W=/beegfs/scratch/ieo6129/scmseq
grep -q "ticket 84" $W/README.md && { echo "already present"; exit 0; }
{
  echo
  echo "## FASTQ restart, old-panel samples (ticket 84, map 72), 2026-11-11"
  echo "Folder: q84_restart/ (code/NanoGen-proto = q85 driver snapshot, aa30310 + regen.nf md5 5ecad5cd; scripts/, sheets/, runs/{mock,full_<S>}, annot/, derived/, out/full/{census.tsv,report.md})"
  echo "Inputs: FASTQ /hpcnfs/scratch/P_DIMA_SCMSEQ/data/nanopore_enrichment/old_panel/<S>.fastq.gz (1 lane); known_bc = seu_objects/<S>_qc_10x_barcodes.txt; negatives seu_objects/<S>_T_B_barcodes.csv"
  echo "BED: q84_restart/derived/<S>.bed (LF copy of old_panel/<S>.bed, which is CRLF)"
  echo "Tumour compartment: scrnaseq/zhan_analysis/chiara_samples/to_Zhan/phenotype_genotype/data/01_tme_annotation.rds compartment==tumor (tierI, phenotype-only) -> Leukemic; undefined -> Ambiguous; cells in the T/B/NK list are never Leukemic. Labels q84_restart/derived/<S>_ct.csv"
  echo "Tagged BAMs: q84_restart/runs/full_<S>/results/bams/<S>_knownbc_CB_UB.bam (sample name in sheets = <S>)"
  echo "No WES found for these patients -> calibration-only for now."
  echo "Target key (BED order):"
  for s in AML4 AML5 sAML1; do
    printf "%s: " $s
    awk -F'\t' '{printf "T%d %s %s>%s; ", NR, $6, $4, $5}' $W/q84_restart/derived/$s.bed
    echo
  done
} >> $W/README.md
tail -12 $W/README.md | cut -c1-120
