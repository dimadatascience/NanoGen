#!/bin/bash
#SBATCH -J gp_r
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
# Runs one R stage in the pinned report image (R 4.3.1 / Bioc 3.17) with the side library GP_RLIB.
# Usage: sbatch --chdir=<GP_BASE>/qgp_nonclonal --mem=..G --time=.. -o logs/%x_%j.log \
#          --export=ALL,GP_BASE=<base>,GP_RIMG=<report image>,GP_RLIB=<side lib> code/run_r.sbatch <script.R> [args]
set -euo pipefail; umask 027
Q=$GP_BASE/qgp_nonclonal
md5sum $Q/code/*.R
unset LD_PRELOAD
singularity exec --cleanenv -B /hpcnfs -B /beegfs \
  --env OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-1},SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID:-0} \
  "$GP_RIMG" Rscript "$Q/code/$1" "$GP_BASE" "$GP_RLIB" "${@:2}" 2>&1 | grep -v -E '[ACGT]{16}'
