#!/bin/bash
#SBATCH -J q133_arm
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=2:00:00
# Ticket 133 (§9 supplementary arm, PALM07E T1/T3). Usage: sbatch --chdir=<q133 dir> run133.sbatch <wes|stage1|stage2|summary|check>
# Same pinned v3 image and genotype-v3@61d8809 call() as #89's run89.sbatch; #89's frozen code at 23e407c in code/.
# Aggregate output only.
set -euo pipefail
umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q133_arm
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
GT=/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-v3/bin/long_reads
echo "== md5"; md5sum $GT/genotyping.py $Q/code/*.py $Q/code/pool86.tsv
mkdir -p $Q/out
RUN="singularity exec -B /hpcnfs -B /beegfs --env GENOTYPING_DIR=$GT,PYTHONPATH=$Q/code $IMG python3 -B"
NOBC='[ACGT]{16}'
case $1 in
  wes)     $RUN $Q/code/wes133.py /beegfs/scratch/ieo6129/scmseq/q95_wes/out 2>&1 | grep -v -E "$NOBC" ;;
  stage1|stage2) $RUN $Q/code/arm133.py $1 $Q/out 2>&1 | grep -v -E "$NOBC" ;;
  summary|check) $RUN $Q/code/arm133.py $1 $Q/out $Q/main 2>&1 | grep -v -E "$NOBC" ;;
esac
echo "== done"
