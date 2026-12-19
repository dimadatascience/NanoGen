#!/bin/bash
#SBATCH -J s171
#SBATCH -p short
#SBATCH -c 1
#SBATCH --nice=1000000
# #171 driver. Usage (from Q171): sbatch --mem=8G --time=2:00:00 -o logs/%x_%j.log --export=ALL,Q171=$PWD[,QUICK=1] \
#   code/run171.sbatch
# Step 1 (R extract) runs only if private/expr.tsv is missing.
set -euo pipefail; umask 027
W=/beegfs/scratch/ieo6129/scmseq
PYIMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
RIMG=/hpcnfs/data/DIMA/singularity_cache/scmseq-report-r4.3.1-bioc3.17-seurat4.3.0.1.sif
md5sum $Q171/code/*
if [ ! -s $Q171/private/expr.tsv ]; then
  (unset LD_PRELOAD; singularity exec --cleanenv -B /hpcnfs -B /beegfs --env Q171=$Q171 $RIMG Rscript $Q171/code/extract171.R)
fi
singularity exec -B /hpcnfs -B /beegfs \
  --env GENOTYPING_DIR=$W/q65_probe/code/NanoGen-v3/bin/long_reads,PYTHONPATH=$W/q89_score/code:$Q171/code,Q171=$Q171,QUICK=${QUICK:-0} \
  $PYIMG python3 -B $Q171/code/run171.py 2>&1 | grep -v -E '[ACGT]{16}'
