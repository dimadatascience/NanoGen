#!/bin/bash
#SBATCH -J cf170
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
# #170 carrier fraction: one Python stage in the pinned v3 image (numpy/scipy/pandas).
# Usage: sbatch --chdir=<GP_BASE>/qgp_nonclonal/cf --mem=4G --time=1:00:00 [--array=0-N] -o logs/%x_%A_%a.log \
#          --export=ALL,GP_BASE=<base>,GP_IMG=<v3 image> code/cf.sbatch <script.py> <args...>
set -euo pipefail; umask 027
Q=$GP_BASE/qgp_nonclonal/cf
[ "${SLURM_ARRAY_TASK_ID:-0}" = 0 ] && sha256sum $Q/code/*.py
singularity exec -B /hpcnfs -B /beegfs \
  --env GENOTYPING_DIR=$GP_BASE/q65_probe/code/NanoGen-v3/bin/long_reads,PYTHONPATH=$Q/code:$GP_BASE/q89_score/code,GP_BASE=$GP_BASE,OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID:-0} \
  "$GP_IMG" python3 -B "$Q/code/$1" "${@:2}" 2>&1 | { grep -v -E "[ACGT]{16}" || true; }
