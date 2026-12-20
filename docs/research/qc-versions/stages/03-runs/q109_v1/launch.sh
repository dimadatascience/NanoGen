#!/bin/bash
# Ticket 109: submit main heads. Usage: launch.sh <mock|full> <SAMPLE...>
# mock: runs/main_<S>_mock from q79_full/mock/<S>/mock/samplesheet.csv (150 random QC cells + 3 deepest barcodes
#       of the canonical BAM), probe.config defaults, head on short.
# full: runs/main_<S> from q79_full/sheets/full_<S>.csv, resources from envs/full_<S>.env, head on medium.
set -euo pipefail
W=/beegfs/scratch/ieo6129/scmseq; Q=$W/q109_v1canon
MODE=$1; shift
cd $Q; mkdir -p logs
for S in "$@"; do
  if [ $MODE = mock ]; then
    R=runs/main_${S}_mock; SS=$W/q79_full/mock/$S/mock/samplesheet.csv; ENVF=""; P=(-p short --mem=8G --time=8:00:00)
  else
    R=runs/main_${S}; SS=$W/q79_full/sheets/full_$S.csv; ENVF=$Q/envs/full_$S.env; P=(-p medium --mem=10G --time=1-00:00:00 --nice=1000000)
  fi
  mkdir -p $R
  j=$(ENVF=$ENVF sbatch --parsable --export=ALL "${P[@]}" -J q109_${S}_${MODE} --chdir=$Q/$R \
       --output=$Q/logs/head_${MODE}_${S}_%j.log $Q/scripts/run_head.sh $S $SS)
  echo "$MODE $S $j"
done
