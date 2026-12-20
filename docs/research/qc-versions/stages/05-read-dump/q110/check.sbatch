#!/bin/bash
# Validation only (ticket #110): sbatch check.sbatch <SAMPLE> <NAME>
#SBATCH -J q110check
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q110_readdump/logs/%x_%j.log
set -euo pipefail
S=$1; NAME=$2
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q110_readdump
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
RUN="singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$Q/pylib,LD_LIBRARY_PATH=/mambaforge/lib $A"
BED=$(awk -F'\t' -v s=$S '$1==s{print $3}' $W/q79_full/sheets/inputs.tsv)
MAINS=$W/q109_v1canon/runs/main_$S/results/$S/$S.csv
[ "$S" = PALM14_E ] && MAINS="$MAINS $W/q109_v1canon/runs/main_PALM14_E_rep2/results/PALM14_E/PALM14_E.csv"
$RUN python $Q/scripts/check_dump.py --sample $NAME --dump $Q/out/$NAME/reads.parquet --bed $BED \
  --v3 $W/q79_full/runs/v3_$S/results/$S/$S.csv --main $MAINS --out $Q/out/validation
