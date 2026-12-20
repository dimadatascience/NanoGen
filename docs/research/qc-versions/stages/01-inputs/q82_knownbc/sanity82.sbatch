#!/bin/bash
#SBATCH --job-name=q82_sanity
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=1:00:00
# Ticket 82 sanity metrics, counts only (no barcodes printed).
# Usage: sbatch sanity82.sbatch <BED> <arm>=<run dir | tagged BAM> ...
#   run dir: whitelist share of each BLAZE lane (default mode only) + on-target reads of the FIXTAGS BAM.
#   .bam   : on-target reads of that BAM (canonical reference).
set -euo pipefail
umask 027
BED=$1; shift
O=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis
QC=$O/seu_objects/PALM14_E_qc_10x_barcodes.txt
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
RUN="singularity exec -B /hpcnfs -B /beegfs $IMG"
ontarget() {  # BAM -> "reads_in_QC reads_not_QC distinct_CB_QC distinct_CB_not_QC"
  $RUN samtools view -F 0x904 -L "$BED" "$1" | grep -o 'CB:Z:[ACGTN]*' | cut -c6- | sort | uniq -c |
    awk -v qc="$QC" 'BEGIN{while((getline l < qc)>0) q[l]=1}
      {if($2 in q){r1+=$1;c1++}else{r0+=$1;c0++}} END{printf "%d %d %d %d\n", r1, r0, c1, c0}'
}
for spec in "$@"; do
  arm=${spec%%=*}; p=${spec#*=}
  if [[ $p == *.bam ]]; then
    echo "$arm on-target reads in QC / not QC, CBs in QC / not QC: $(ontarget "$p")"
    continue
  fi
  for wl in $(find "$p/work" -name 'PALM14_E_*_whitelist.csv' 2>/dev/null); do
    lane=$(basename "$wl" | sed -E 's/PALM14_E_(.*)_whitelist.csv/\1/')
    n=$(wc -l < "$wl"); inqc=$(cut -d- -f1 "$wl" | grep -c -x -F -f "$QC" || true)
    echo "$arm lane $lane: BLAZE whitelist $n barcodes, in QC list $inqc"
  done
  bam=$(find "$p/work" -name CB_UB.bam | head -1)
  echo "$arm on-target reads in QC / not QC, CBs in QC / not QC: $(ontarget "$bam")"
done
