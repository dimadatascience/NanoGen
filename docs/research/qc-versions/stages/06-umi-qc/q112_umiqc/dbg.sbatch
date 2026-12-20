#!/bin/bash
#SBATCH -J q112dbg
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 0:20:00
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q112_umiqc/logs/%x_%j.log
unset LD_PRELOAD
Q=/beegfs/scratch/ieo6129/scmseq/q112_umiqc
singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$Q/pylib:/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib,LD_LIBRARY_PATH=/mambaforge/lib /hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img python -u $Q/code/$1
