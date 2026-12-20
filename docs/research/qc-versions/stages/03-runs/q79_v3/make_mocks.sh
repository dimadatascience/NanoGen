#!/bin/bash
#SBATCH --job-name=q79_mock
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=4:00:00
# Wayfinder ticket 79 (map 72): resource mock for one patient. Per-CB record counts of the full
# tagged BAM, then a mock BAM of 150 random QC cells (seed 79) + the 3 deepest barcodes, so the
# heaviest CONSENSUS task is measured. Usage: sbatch make_mocks.sh <SAMPLE>  (inputs: sheets/inputs.tsv)
# Writes q79_full/mock/<SAMPLE>/ (patient data, HPC only). stdout: aggregate counts only.
set -euo pipefail
umask 027
S=$1
Q=/beegfs/scratch/ieo6129/scmseq/q79_full
read -r _ BAM BED NEG QC < <(awk -F'\t' -v s="$S" '$1==s' $Q/sheets/inputs.tsv)
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
SX="singularity exec -B /hpcnfs -B /beegfs $IMG"
M=$Q/mock/$S
mkdir -p "$M/mock"
echo -e "bam_bytes\t$(stat -c %s "$BAM")" > "$M/full_stats.tsv"
$SX samtools idxstats "$BAM" | awk '{m+=$3; u+=$4} END {print "full_mapped\t"m"\nfull_unmapped\t"u}' >> "$M/full_stats.tsv"
$SX samtools view -@ 3 "$BAM" \
  | awk '{for (i = 12; i <= NF; i++) if (substr($i, 1, 5) == "CB:Z:") {c[substr($i, 6)]++; break}} END {for (k in c) print k "\t" c[k]}' \
  | sort -k2,2nr > "$M/cb_counts.tsv"
awk '{n++; r+=$2} END {print "full_cb\t"n"\nfull_records_with_cb\t"r}' "$M/cb_counts.tsv" >> "$M/full_stats.tsv"
awk 'NR<=3 {print "top_cb_records\t"$2}' "$M/cb_counts.tsv" >> "$M/full_stats.tsv"
head -3 "$M/cb_counts.tsv" | cut -f1 > "$M/top3.txt"
grep -v -x -F -f "$M/top3.txt" "$QC" | shuf -n 150 --random-source=<(yes 79) > "$M/random.txt"
cat "$M/random.txt" "$M/top3.txt" > "$M/mock/cells.txt"
$SX samtools view -@ 3 -b -D CB:"$M/mock/cells.txt" -o "$M/mock/$S.bam" "$BAM"
$SX samtools index "$M/mock/$S.bam"
printf 'sample,bam\n%s,%s\n' "$S" "$M/mock/$S.bam" > "$M/mock/samplesheet.csv"
echo -e "mock_records\t$($SX samtools view -c "$M/mock/$S.bam")" >> "$M/full_stats.tsv"
cat "$M/full_stats.tsv"
