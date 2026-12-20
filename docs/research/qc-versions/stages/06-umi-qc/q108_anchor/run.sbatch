#!/bin/bash
#SBATCH -J q108run
#SBATCH -p short
#SBATCH -c 1
#SBATCH -t 02:00:00
#SBATCH -o logs/run_%x_%j.log
# usage: sbatch --mem=XG run.sbatch SAMPLE LABEL H5
set -euo pipefail
unset LD_PRELOAD
S=$1; LAB=$2; H5=$3
W=/beegfs/scratch/ieo6129/scmseq/q108_anchor
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
P=/hpcnfs/data/DIMA/singularity_cache/depot.galaxyproject.org-singularity-scanpy-1.7.2--pyhdfd78af_0.img
read -r _ BAM BED NEG QC < <(awk -v s=$S '$1==s' /beegfs/scratch/ieo6129/scmseq/q79_full/sheets/inputs.tsv)
mkdir -p $W/out/lr $W/out/anchor
LR=$W/out/lr/$S.tsv
if [ ! -s $LR ]; then
  singularity exec -B /hpcnfs,/beegfs $A python $W/scripts/lr_dump.py $S $BAM $BED $QC $LR.tmp && mv $LR.tmp $LR
fi
awk 'NF{print "T"NR"\t"$6}' $BED > $LR.genes
singularity exec -B /hpcnfs,/beegfs $P python $W/scripts/anchor.py $S $LAB $H5 $QC $LR $W/out/anchor/${S}_${LAB}
