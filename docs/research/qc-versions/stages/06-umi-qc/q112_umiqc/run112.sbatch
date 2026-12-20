#!/bin/bash
# Ticket #112: UMI-layer QC for one patient.
# usage: sbatch [resources] run112.sbatch <OUTDIR> <SAMPLE> <B> [extra umiqc112.py args]
#SBATCH -J q112run
#SBATCH -p short
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q112_umiqc/logs/%x_%j.log
set -euo pipefail
unset LD_PRELOAD
Q=/beegfs/scratch/ieo6129/scmseq/q112_umiqc
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
P110=/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib
OUT=$1; S=$2; B=$3; shift 3
singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$Q/pylib:$P110,LD_LIBRARY_PATH=/mambaforge/lib,OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} $A \
  python -u $Q/code/umiqc112.py $Q/$OUT $S $B "$@"
