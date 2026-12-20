#!/bin/bash
#SBATCH -p short
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q77_clonal/logs/wes14_%j.log
singularity exec -B /hpcnfs -B /beegfs /hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img python3 /beegfs/scratch/ieo6129/scmseq/q77_clonal/wes14.py
