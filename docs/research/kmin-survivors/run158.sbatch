#!/bin/bash
#SBATCH -J q158_surv
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q149_report/kmin_survivors/logs/%x_%j.log
# Ticket 158 (map 106): het-exclusion survivors of the replaced WT clause. Usage:
#   sbatch --mem=2G --time=0:15:00 run158.sbatch one <outdir> <SAMPLE>   (dry run)
#   sbatch --mem=..G --time=.. run158.sbatch all <outdir>
set -euo pipefail; umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q149_report/kmin_survivors
L=/beegfs/scratch/ieo6129/scmseq/q89_score
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
echo "== md5"; md5sum $Q/code/*.py /beegfs/scratch/ieo6129/scmseq/q113_callqc/code/callqc113.py
singularity exec -B /hpcnfs -B /beegfs \
  --env GENOTYPING_DIR=/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-v3/bin/long_reads,PYTHONPATH=$L/code $IMG \
  python3 -B $Q/code/survivors158.py "$@" 2>&1 | grep -v -E '[ACGT]{16}'
