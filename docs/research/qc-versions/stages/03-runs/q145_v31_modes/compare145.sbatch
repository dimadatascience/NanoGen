#!/bin/bash
#SBATCH -J q145_compare
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --nice=1000000
# Ticket 145: acceptance checks after all 16 heads (8 patients x relaxed/strict) exited 0.
# Usage: sbatch --chdir=/beegfs/scratch/ieo6129/scmseq/q145_accept --output=logs/compare145_%j.log scripts/compare145.sbatch
# Runs in the pinned pipeline image (same as q94). Aggregate output only (no barcodes, no target names).
set -euo pipefail; umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q145_accept
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
echo "== md5"; md5sum $Q/scripts/compare145.py
singularity exec -B /hpcnfs -B /beegfs $IMG python3 -B $Q/scripts/compare145.py $Q/out 2>&1 | grep -v -E '[ACGT]{16}'
echo "== done"
