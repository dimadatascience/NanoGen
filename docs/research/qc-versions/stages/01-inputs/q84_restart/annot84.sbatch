#!/bin/bash
#SBATCH -p short
#SBATCH -J q84_annot
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 01:30:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q84_restart/logs/%x_%j.out
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q84_restart
singularity exec -B /hpcnfs,/beegfs /hpcnfs/data/DIMA/singularity_cache/satijalab-seurat-4.1.0.img Rscript $W/scripts/annot84.R
