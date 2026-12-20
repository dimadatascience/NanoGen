#!/bin/bash
#SBATCH --job-name=q84_sub
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=3:00:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q84_restart/logs/sub_%A_%a.log
# One array task per row of sheets/lanes.tsv: mock input = first 250k reads; full read count + mean read length (sizes the runs).
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q84_restart
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
read S L F K < <(awk -F'\t' -v i=$SLURM_ARRAY_TASK_ID 'NR==i' $W/sheets/lanes.tsv)
mkdir -p $W/mock/fastq
cat_=cat; [[ $F == *.gz ]] && cat_="singularity exec -B /hpcnfs $IMG pigz -dc -p 3"
{ $cat_ "$F" || true; } | head -n 1000000 | gzip -1 > $W/mock/fastq/${S}_${L}.fastq.gz
start=$(date +%s)
read n b < <($cat_ "$F" | awk 'NR%4==2{n++; b+=length($0)} END{print n, b}')
echo -e "COUNT\t$S\t$L\t$n\t$b\t$(stat -L -c %s "$F")\t$(( $(date +%s) - start ))s"
