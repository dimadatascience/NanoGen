#!/bin/bash
#SBATCH --job-name=q85_sort14
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=14G
#SBATCH --time=1:00:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q85_regen/logs/sort14_%j.log
# PALM14E: the pilot's known-list tagged BAM (q82, both lanes), coordinate-sorted and indexed like the driver's SORT_INDEX.
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
mkdir -p $W/q85_regen/bams
out=$W/q85_regen/bams/PALM14_E_knownbc_CB_UB.bam
t0=$(date +%s)
singularity exec -B /hpcnfs -B /beegfs $IMG samtools sort -@ 8 -m 1G -o $out $W/q82_knownbc/bams/PALM14_E_knownbc_CB_UB.bam
echo "sort: $(( $(date +%s) - t0 )) s"
singularity exec -B /hpcnfs -B /beegfs $IMG samtools index -@ 8 $out
ls -l $W/q85_regen/bams
