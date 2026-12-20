#!/bin/bash
# Ticket 145: submit heads. Usage: launch.sh <mock|full> <SAMPLE...>
# For each sample: a relaxed head, then a strict head in the SAME run dir with --dependency=afterok on it
# (strict -resumes relaxed's work dir: only GENOTYPING re-runs).
# mock: runs/<S>_mock from q79_full/mock/<S>/mock/samplesheet.csv (150 random QC cells + 3 deepest barcodes),
#       probe.config defaults, head on short. A wiring/image check only: strict may legitimately stop with the
#       zero-match error if no negative-control cell is among the mock's cells.
# full: runs/<S> from q79_full/sheets/full_<S>.csv, resources from envs/full_<S>.env (q79's, <= measured + 50 %),
#       head on medium with low priority; tasks via scripts/polite.config (nice, queue cap).
set -euo pipefail
W=/beegfs/scratch/ieo6129/scmseq; Q=$W/q145_accept
MODE=$1; shift
cd $Q; mkdir -p logs
for S in "$@"; do
  if [ $MODE = mock ]; then
    R=runs/${S}_mock; SS=$W/q79_full/mock/$S/mock/samplesheet.csv; ENVF=""; P=(-p short --mem=8G --time=8:00:00)
  else
    R=runs/${S}; SS=$W/q79_full/sheets/full_$S.csv; ENVF=$Q/envs/full_$S.env; P=(-p medium --mem=10G --time=2-00:00:00 --nice=1000000)
  fi
  mkdir -p $R
  j1=$(ENVF=$ENVF sbatch --parsable --export=ALL "${P[@]}" -J q145_${S}_${MODE}_relaxed --chdir=$Q/$R \
        --output=$Q/logs/head_${MODE}_relaxed_${S}_%j.log $Q/scripts/run_head.sh relaxed $S $SS)
  j2=$(ENVF=$ENVF sbatch --parsable --export=ALL "${P[@]}" --dependency=afterok:$j1 -J q145_${S}_${MODE}_strict --chdir=$Q/$R \
        --output=$Q/logs/head_${MODE}_strict_${S}_%j.log $Q/scripts/run_head.sh strict $S $SS)
  echo "$MODE $S relaxed=$j1 strict=$j2"
done
