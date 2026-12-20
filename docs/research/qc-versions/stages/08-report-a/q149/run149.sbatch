#!/bin/bash
#SBATCH -J q149_report
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
#SBATCH -o logs/%x_%j.log
# Ticket 159 (map 106): build report (A). Submit from q149_report/ (logs relative to --chdir):
#   sbatch --chdir=<q149_report> --mem=2G --time=0:15:00 \
#     --export=ALL,Q149_BASE=<scmseq dir>,Q149_IMG=<nanogen v3 image>,Q149_SHA=<git sha> run149.sbatch <outdir>
# Paths are passed at submit time so this file carries none.
set -euo pipefail; umask 027
OUT=${1:?outdir}
: "${Q149_BASE:?}" "${Q149_IMG:?}"
mkdir -p "$OUT"
echo "== md5"; md5sum code/build149.py code/run149.sbatch inputs.tsv
singularity exec -B /hpcnfs -B /beegfs "$Q149_IMG" \
  python3 -B -I code/build149.py --base "$Q149_BASE" --inputs inputs.tsv --out "$OUT" --build-sha "${Q149_SHA:-uncommitted}"
