#!/bin/bash
#SBATCH -J q84_collect
#SBATCH -p short
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q84_restart/logs/collect_%j.log
set -eo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q76_power
R=$W/q84_restart
SIF=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
GT=$W/q65_probe/code/NanoGen-v3/bin/long_reads
singularity exec -B /hpcnfs -B /beegfs --env GENOTYPING_DIR=$GT,PYTHONPATH=$Q/scripts $SIF \
  python3 $R/scripts/collect84.py $R/out/full $Q/out > $R/out/full/report.md
echo "== done"
