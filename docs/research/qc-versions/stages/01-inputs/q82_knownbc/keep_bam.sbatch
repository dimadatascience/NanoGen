#!/bin/bash
#SBATCH --job-name=q82_keep
#SBATCH --partition=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=1:00:00
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q82_knownbc
mkdir -p $W/bams
src=$(find $W/runs/full_known/work -name CB_UB.bam -type f | head -1)
cp "$src" $W/bams/PALM14_E_knownbc_CB_UB.bam
ls -l $W/bams
