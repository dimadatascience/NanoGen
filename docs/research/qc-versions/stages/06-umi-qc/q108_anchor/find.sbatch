#!/bin/bash
#SBATCH -J q108find
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 01:00:00
#SBATCH -o logs/find_%j.log
unset LD_PRELOAD
for d in /hpcnfs/scratch/P_DIMA_SCMSEQ /hpcnfs/scratch/P_DIMA_PALM /hpcnfs/scratch/DIMA/zhan; do
  echo "== $d"
  find "$d" -maxdepth 10 \( -name 'molecule_info.h5' -o -name '*molecule_info*.h5' -o -name 'possorted_genome_bam.bam' -o -name 'web_summary.html' -o -name 'metrics_summary.csv' \) 2>/dev/null
done
echo "== fastq dirs (10x illumina)"
find /hpcnfs/scratch/P_DIMA_SCMSEQ/data /hpcnfs/scratch/P_DIMA_PALM -maxdepth 8 -name '*_R2_001.fastq.gz' 2>/dev/null | sed 's#/[^/]*$##' | sort | uniq -c
echo DONE
