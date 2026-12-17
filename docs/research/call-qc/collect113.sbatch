#!/bin/bash
#SBATCH -J q113_collect
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH --time=0:20:00
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q113_callqc/logs/%x_%j.log
# Ticket 113 (map 106): alarms, flags, delta_noise and k_min inputs. Usage: sbatch collect113.sbatch <outdir>
set -euo pipefail; umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q113_callqc
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
echo "== md5"; md5sum $Q/code/*.py
singularity exec -B /hpcnfs -B /beegfs $IMG python3 -B $Q/code/collect113.py "$1" 2>&1 | grep -v -E '[ACGT]{16}'
