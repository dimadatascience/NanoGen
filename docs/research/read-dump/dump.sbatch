#!/bin/bash
# Read-level dump (ticket #110, map #106) for one patient, then its validation.
# usage: sbatch [resources] dump.sbatch <SAMPLE> [MAX_CELLS (0 = all)] [CHECK_BRC] [HASHSEED]
#SBATCH -J q110dump
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q110_readdump/logs/%x_%j.log
set -euo pipefail
S=$1; MAX=${2:-0}; CHK=${3:-0}; HS=${4:-0}
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q110_readdump
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
REF=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard/GRCh38_full_analysis_set_plus_decoy_hla.fa
RUN="singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$Q/pylib,LD_LIBRARY_PATH=/mambaforge/lib $A"
NAME=$S; [ "$MAX" != 0 ] && NAME=${S}_mock$MAX; [ "$HS" != 0 ] && NAME=${NAME}_h$HS
$RUN python $Q/scripts/dump_reads.py --sample $S --inputs $W/q79_full/sheets/inputs.tsv \
  --key $W/q116_classkey/target_class_key.tsv --ref $REF \
  --main-bin $W/q65_probe/code/NanoGen-main/bin/long_reads --v3-bin $W/q65_probe/code/NanoGen-v3/bin/long_reads \
  --c89 $W/q89_score/code --out $Q/out --tmp $Q/tmp --workers ${SLURM_CPUS_PER_TASK:-8} \
  --max-cells $MAX --check-brc $CHK --hashseed $HS
BED=$(awk -F'\t' -v s=$S '$1==s{print $3}' $W/q79_full/sheets/inputs.tsv)
MAINS=$W/q109_v1canon/runs/main_$S/results/$S/$S.csv
[ "$S" = PALM14_E ] && MAINS="$MAINS $W/q109_v1canon/runs/main_PALM14_E_rep2/results/PALM14_E/PALM14_E.csv"
$RUN python $Q/scripts/check_dump.py --sample $NAME --dump $Q/out/$NAME/reads.parquet --bed $BED \
  --v3 $W/q79_full/runs/v3_$S/results/$S/$S.csv --main $MAINS --out $Q/out/validation
