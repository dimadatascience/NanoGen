#!/bin/bash
# Ticket 79: submit heads. Usage: launch.sh <mock|full> <SAMPLE...>
# mock: q79_full/runs/<arm>_<S>_mock from mock/<S>/mock/samplesheet.csv, base resources (probe.config defaults), head on short.
# full: q79_full/runs/<arm>_<S> from sheets/full_<S>.csv, resources from envs/full_<S>.env, head on medium.
set -euo pipefail
Q=/beegfs/scratch/ieo6129/scmseq/q79_full
MODE=$1; shift
cd $Q
for S in "$@"; do
  for ARM in v3 proto; do
    if [ $MODE = mock ]; then
      R=runs/${ARM}_${S}_mock; SS=$Q/mock/$S/mock/samplesheet.csv; ENVF=""; P=(-p short --mem=8G --time=8:00:00)
    else
      R=runs/${ARM}_${S}; SS=$Q/sheets/full_$S.csv; ENVF=$Q/envs/full_$S.env; P=(-p medium --mem=10G --time=3-00:00:00)
    fi
    mkdir -p $R
    j=$(ENVF=$ENVF sbatch --parsable --export=ALL "${P[@]}" -J q79_${ARM}_${S} --chdir=$Q/$R \
         --output=$Q/logs/head_${MODE}_${ARM}_${S}_%j.log $Q/scripts/run_head.sh $ARM $S $SS)
    echo "$MODE $ARM $S $j"
  done
done
