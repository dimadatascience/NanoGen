#!/bin/bash
#SBATCH -J q114_kmin
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH --time=0:10:00
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q114_kmin/logs/%x_%j.log
# Ticket 114 (map 106): apply the pre-registered k_min rule to the sealed #113 tables.
set -euo pipefail; umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q114_kmin
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
echo "== md5"; md5sum $Q/code/*.py
singularity exec -B /hpcnfs -B /beegfs $IMG python3 -B $Q/code/kmin114.py \
  /beegfs/scratch/ieo6129/scmseq/q113_callqc/out/full/collect $Q/out
