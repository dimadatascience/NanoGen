#!/bin/bash
#SBATCH --job-name=q173figs
#SBATCH --partition=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=q173figs.%j.out
#SBATCH --error=q173figs.%j.err
singularity exec -B /hpcnfs,/beegfs /hpcnfs/data/DIMA/singularity_cache/scmseq-report-r4.3.1-bioc3.17-seurat4.3.0.1.sif \
  Rscript /beegfs/scratch/ieo6129/scmseq/peds_isoform_explore/q173_scripts/figs.R
