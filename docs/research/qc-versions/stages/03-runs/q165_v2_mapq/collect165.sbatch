#!/bin/bash
# MAPQ-20 identity check vs q79 v3 for the 8 patients, then the comparison tables (ticket #165).
#SBATCH -J q165coll
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q165_mapq/logs/%x_%j.log
set -euo pipefail
umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q165_mapq
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
R="singularity exec -B /hpcnfs,/beegfs $IMG python"
cd $Q
for S in PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1; do $R scripts/check165.py out $S $S; done
$R scripts/compare165.py out out/collect
