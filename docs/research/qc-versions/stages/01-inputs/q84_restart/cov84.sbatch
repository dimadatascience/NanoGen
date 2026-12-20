#!/bin/bash
#SBATCH -J q84_cov
#SBATCH -p short
#SBATCH --cpus-per-task=1
# Outcome-blind power check (#76 code at 9a2d94f, unchanged; no allele read) on the old-panel tagged BAMs.
# One array task per row of <samples tsv>; summarise at raw, worst-case (wc_) and central (cen_) proxy->v3 scales, as #76.
# Usage: sbatch --array=1-N -o logs/cov_<tag>_%A_%a.log --mem=.. --time=.. cov84.sbatch <samples tsv> <tag>
# Columns: sample bam bed qc negatives labels n_targets
set -eo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q76_power
R=$W/q84_restart
TSV=$1; TAG=$2
SIF=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
GT=$W/q65_probe/code/NanoGen-v3/bin/long_reads
RUN="singularity exec -B /hpcnfs -B /beegfs --env GENOTYPING_DIR=$GT,PYTHONPATH=$Q/scripts $SIF python3 $Q/scripts/power_check.py"
read S BAM BED QC NEG LAB NT < <(awk -v i=$SLURM_ARRAY_TASK_ID 'NR==i' $TSV)
mkdir -p $R/cells/$TAG $R/out/$TAG
echo "== $S $TAG task $SLURM_ARRAY_TASK_ID start $(date)"
$RUN coverage --bam $BAM --bed $BED --qc $QC --negatives $NEG --out $R/cells/$TAG/$S.tsv.gz
echo "== coverage done $(date)"
C="--sample $S --cells $R/cells/$TAG/$S.tsv.gz --qc $QC --negatives $NEG --labels $LAB --n-targets $NT"
$RUN summarise $C --out $R/out/$TAG/raw_$S.tsv
$RUN summarise $C --scale-umis 0.685 --scale-cells 0.709 --out $R/out/$TAG/wc_$S.tsv
$RUN summarise $C --scale-umis 0.9073 --scale-cells 0.9513 --out $R/out/$TAG/cen_$S.tsv
echo "== done $(date)"
