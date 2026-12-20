#!/bin/bash
#SBATCH -J q79_check
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
# Ticket 79: implementation check + aggregate stats. Usage: sbatch check79.sbatch <run root> <SAMPLE...>
# Python from the pinned v3 image (pandas, scipy). Aggregate output only.
set -uo pipefail
umask 027
ROOT=$1; shift
Q=/beegfs/scratch/ieo6129/scmseq/q79_full
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
for S in "$@"; do
  singularity exec -B /hpcnfs -B /beegfs $IMG python3 -B $Q/scripts/check79.py "$ROOT" "$S" || echo "=== $S check79 crashed"
done
