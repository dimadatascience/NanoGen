#!/bin/bash
#SBATCH -p short
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH --chdir=/beegfs/scratch/ieo6129/scmseq/q95_wes
#SBATCH -o logs/build_%j.log
singularity exec -B /hpcnfs -B /beegfs /hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img python3 build_wes.py "$@"
