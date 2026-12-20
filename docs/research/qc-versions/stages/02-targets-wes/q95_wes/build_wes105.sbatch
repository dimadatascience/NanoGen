#!/bin/bash
#SBATCH -p short
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --chdir=/beegfs/scratch/ieo6129/scmseq/q95_wes
#SBATCH -o logs/build105_%j.log
SIX="out/PALM08_E_wes.tsv out/PALM11_E_wes.tsv out/PALM14_E_wes.tsv out/AML4_wes.tsv out/AML5_wes.tsv out/sAML1_wes.tsv out/summary.txt"
md5sum $SIX > logs/six_md5_before_$SLURM_JOB_ID.txt
singularity exec -B /hpcnfs -B /beegfs /hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img python3 build_wes105.py
echo "exit $?"
md5sum -c logs/six_md5_before_$SLURM_JOB_ID.txt && echo "SIX UNCHANGED"
