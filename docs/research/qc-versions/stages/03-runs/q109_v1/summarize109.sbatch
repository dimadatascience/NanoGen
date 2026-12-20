#!/bin/bash
#SBATCH -J q109_sum
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q109_v1canon/logs/summarize_%j.log
# Ticket 109: aggregate health + call totals of the main runs on the canonical BAMs. Usage: sbatch summarize109.sbatch [_mock]
# Library q89_score/code (common89: bare, read_list, bed_keys), as the q97g census.
set -euo pipefail; umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q109_v1canon
L=/beegfs/scratch/ieo6129/scmseq/q89_score
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
echo "== md5"; md5sum $Q/scripts/summarize109.py
singularity exec -B /hpcnfs -B /beegfs --env GENOTYPING_DIR=/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-v3/bin/long_reads,PYTHONPATH=$L/code $IMG \
  python3 -B $Q/scripts/summarize109.py "${1:-}" 2>&1 | grep -v -E '[ACGT]{16}'
