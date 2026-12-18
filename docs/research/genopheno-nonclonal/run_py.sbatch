#!/bin/bash
#SBATCH -J gp_py
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
# Runs one Python stage of the genotype-phenotype analysis in the pinned v3 image.
# Usage: sbatch --chdir=<GP_BASE>/qgp_nonclonal --mem=8G --time=0:30:00 -o logs/%x_%j.log \
#          --export=ALL,GP_BASE=<base>,GP_IMG=<v3 image> code/run_py.sbatch <script.py> [args]
set -euo pipefail; umask 027
Q=$GP_BASE/qgp_nonclonal
md5sum $Q/code/*.py
singularity exec -B /hpcnfs -B /beegfs \
  --env GENOTYPING_DIR=$GP_BASE/q65_probe/code/NanoGen-v3/bin/long_reads,PYTHONPATH=$GP_BASE/q89_score/code,GP_BASE=$GP_BASE,GP_DRIVERS=$Q/private/drivers.txt \
  "$GP_IMG" python3 -B "$Q/code/$1" "${@:2}" 2>&1 | grep -v -E '[ACGT]{16}'
