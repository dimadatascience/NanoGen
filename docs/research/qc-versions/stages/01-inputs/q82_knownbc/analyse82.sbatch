#!/bin/bash
#SBATCH --job-name=q82_cov
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=1:00:00
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q82_knownbc
BED=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/zhan_analysis/panel2026/PALM14E/target.bed
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
singularity exec -B /hpcnfs -B /beegfs $IMG python $W/scripts/cov82.py $BED default=$W/runs/full_default known=$W/runs/full_known canonical=$W/runs/canonical
echo "--- sanity"
bash $W/scripts/sanity82.sbatch $BED default=$W/runs/full_default known=$W/runs/full_known canonical=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/bam_files/PALM14_E_sorted_CB_UB.bam
