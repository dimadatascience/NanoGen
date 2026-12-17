#!/bin/bash
# Ticket #112 (U2): short-read UMIs per QC cell x target for the 5 PALM patients (h5 paths from q108 sheet.tsv).
#SBATCH -J q112sr
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q112_umiqc/logs/%x_%j.log
set -euo pipefail
unset LD_PRELOAD
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q112_umiqc
P=/hpcnfs/data/DIMA/singularity_cache/depot.galaxyproject.org-singularity-scanpy-1.7.2--pyhdfd78af_0.img
mkdir -p $Q/out/sr
for pair in PALM07_E:lib2 PALM08_E:cr PALM11_E:cr PALM14_E:cr PALM21_E:cr2025; do
  S=${pair%%:*}; LAB=${pair##*:}
  H5=$(awk -F'\t' -v s=$S -v l=$LAB '$1==s && $2==l{print $3}' $W/q108_anchor/scripts/sheet.tsv)
  read -r _ BAM BED NEG QC < <(awk -v s=$S '$1==s' $W/q79_full/sheets/inputs.tsv)
  singularity exec -B /hpcnfs,/beegfs $P python $Q/code/sr_export.py $S $H5 $QC $BED $Q/out/sr/$S.tsv.gz
done
