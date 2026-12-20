#!/bin/bash
# Write q84 samplesheets (light). Usage: sheets84.sh
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q84_restart
SEU=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/seu_objects
O=/hpcnfs/scratch/P_DIMA_SCMSEQ/data/nanopore_enrichment/old_panel
NT_AML4=11; NT_AML5=16; NT_sAML1=16
{
  echo "sample,lane,fastq,known_bc"
  for s in AML4 AML5 sAML1; do echo "$s,l1,$W/mock/fastq/${s}_l1.fastq.gz,$SEU/${s}_qc_10x_barcodes.txt"; done
} > $W/sheets/mock.csv
for s in AML4 AML5 sAML1; do
  printf "sample,lane,fastq,known_bc\n%s,l1,%s,%s\n" $s $O/$s.fastq.gz $SEU/${s}_qc_10x_barcodes.txt > $W/sheets/full_$s.csv
done
: > $W/sheets/cov_mock.tsv; : > $W/sheets/cov_full.tsv
for s in AML4 AML5 sAML1; do
  nt=NT_$s
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $s $W/runs/mock/results/bams/${s}_knownbc_CB_UB.bam $W/derived/$s.bed \
    $SEU/${s}_qc_10x_barcodes.txt $SEU/${s}_T_B_barcodes.csv $W/derived/${s}_ct.csv ${!nt} >> $W/sheets/cov_mock.tsv
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" $s $W/runs/full_$s/results/bams/${s}_knownbc_CB_UB.bam $W/derived/$s.bed \
    $SEU/${s}_qc_10x_barcodes.txt $SEU/${s}_T_B_barcodes.csv $W/derived/${s}_ct.csv ${!nt} >> $W/sheets/cov_full.tsv
done
cat > $W/scripts/mock.env <<'EOF'
export PROBE_QUEUE=short
export BLAZE_CPUS=8 BLAZE_MB=8192 BLAZE_MIN=30
export MERGE_MB=1024 MERGE_MIN=10
export MM2_CPUS=16 MM2_MB=34816 MM2_MIN=30
export FIX_MB=1024 FIX_MIN=10
export SORT_CPUS=4 SORT_MB=6144 SORT_MIN=15
EOF
wc -l $W/sheets/*
