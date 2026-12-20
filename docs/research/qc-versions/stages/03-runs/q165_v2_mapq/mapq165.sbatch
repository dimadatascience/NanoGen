#!/bin/bash
# v2 at MAPQ 20 / 15 / 10 for one patient (ticket #165, map #106).
# usage: sbatch [resources] mapq165.sbatch <SAMPLE> [MAX_CELLS (0 = all)]
#SBATCH -J q165
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q165_mapq/logs/%x_%j.log
set -euo pipefail
umask 027
S=$1; MAX=${2:-0}
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q165_mapq
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
REF=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard/GRCh38_full_analysis_set_plus_decoy_hla.fa
echo "host $(hostname) code $(cat $Q/code/NanoGen-v2/.rev) sample $S max $MAX"
singularity exec -B /hpcnfs,/beegfs $IMG python $Q/scripts/mapq165.py --sample $S \
  --inputs $W/q79_full/sheets/inputs.tsv --ref $REF --v2-bin $Q/code/NanoGen-v2/bin/long_reads \
  --c89 $W/q89_score/code --out $Q/out --tmp $Q/tmp --workers ${SLURM_CPUS_PER_TASK:-8} --max-cells $MAX ${EXTRA:-}
