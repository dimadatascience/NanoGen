#!/bin/bash
#SBATCH -J q113_callqc
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q113_callqc/logs/%x_%A_%a.log
# Ticket 113 (map 106): call-layer QC. Usage:
#   sbatch --mem=24G --time=1:00:00 -J q113_prep run113.sbatch prep <outdir>
#   sbatch --mem=..G --time=.. --array=0-7 run113.sbatch one <outdir> <B>     (array index -> patient)
set -euo pipefail; umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q113_callqc
L=/beegfs/scratch/ieo6129/scmseq/q89_score
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
PATIENTS=(PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1)
echo "== md5"; md5sum $Q/code/*.py
MODE=$1; OUT=$2
ARGS=("$MODE" "$OUT")
if [ "$MODE" = one ]; then ARGS+=("${PATIENTS[$SLURM_ARRAY_TASK_ID]}" "$3"); fi
singularity exec -B /hpcnfs -B /beegfs \
  --env GENOTYPING_DIR=/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-v3/bin/long_reads,PYTHONPATH=$L/code $IMG \
  python3 -B $Q/code/callqc113.py "${ARGS[@]}" 2>&1 | grep -v -E '[ACGT]{16}'
