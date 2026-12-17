#!/bin/bash
# Ticket #112: collect alarms, flags and the noise floor.  usage: sbatch collect112.sbatch <OUTDIR>
#SBATCH -J q112coll
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 0:15:00
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q112_umiqc/logs/%x_%j.log
set -euo pipefail
unset LD_PRELOAD
Q=/beegfs/scratch/ieo6129/scmseq/q112_umiqc
singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$Q/pylib:/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib,LD_LIBRARY_PATH=/mambaforge/lib \
  /hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img python -u $Q/code/collect112.py $Q/$1
