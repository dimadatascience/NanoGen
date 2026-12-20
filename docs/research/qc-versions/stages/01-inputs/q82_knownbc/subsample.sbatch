#!/bin/bash
#SBATCH --job-name=q82_sub
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=0:30:00
# Mock input: the first 250k reads of each PALM14E lane, plus blaze --help from the pinned image.
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q82_knownbc
F=/hpcnfs/techunits/genomics/PublicData/Dima/gfrige/20251121_1403_P2S-01169-A_PBG82525_8abc027d/barcoding
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
mkdir -p $W/mock/fastq
for b in 28 29; do
  head -n 1000000 $F/*_barcode${b}.fastq | gzip -1 > $W/mock/fastq/l${b}.fastq.gz
done
ls -l $W/mock/fastq
singularity exec -B /hpcnfs -B /beegfs $IMG blaze --help | grep -E -- "--known-bc-list|--no-whitelisting"
singularity exec -B /hpcnfs -B /beegfs $IMG pip show blaze2 | grep -i version
