#!/bin/bash
#SBATCH -J q86_sum
#SBATCH -p short
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q86_pool/logs/sum_%j.log
# Ticket 86 (final pool): power check (#76 power_check.py @ 9a2d94f, unchanged; no allele read) on each census
# sample's FINAL canonical BAM. Coverage per cell was already computed on those BAMs by the same code
# (q85 cells/full for PALM08/11/14/21_E, q88 cells/lib2 for PALM07_E); re-summarised here at raw, worst-case (wc_)
# and central (cen_) proxy->v3 scales, as #76/#84. The raw table must equal the q85/q88 raw table to 1e-9 (same86.py; last float bit varies).
# Restart samples (AML4, AML5, sAML1) are linked from q84 out/full. Then collect86.py pools.
set -eo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq
Q=$W/q76_power
P=$W/q86_pool
SIF=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
GT=$W/q65_probe/code/NanoGen-v3/bin/long_reads
PY="singularity exec -B /hpcnfs -B /beegfs --env GENOTYPING_DIR=$GT,PYTHONPATH=$Q/scripts $SIF python3"
md5sum $Q/scripts/power_check.py $Q/scripts/collect.py $Q/scripts/score_lib.py
mkdir -p $P/out
# columns: sample cells qc negatives labels n_targets ref_raw
while read S CELLS QC NEG LAB NT REF; do
  C="--sample $S --cells $CELLS --qc $QC --negatives $NEG --labels $LAB --n-targets $NT"
  $PY $Q/scripts/power_check.py summarise $C --out $P/out/raw_$S.tsv
  $PY $Q/scripts/power_check.py summarise $C --scale-umis 0.685 --scale-cells 0.709 --out $P/out/wc_$S.tsv
  $PY $Q/scripts/power_check.py summarise $C --scale-umis 0.9073 --scale-cells 0.9513 --out $P/out/cen_$S.tsv
  echo -n "== $S raw vs $REF: "; python3 $P/scripts/same86.py $P/out/raw_$S.tsv $REF
done < $P/sheets/census.tsv
for S in AML4 AML5 sAML1; do for k in raw wc cen; do ln -sf $W/q84_restart/out/full/${k}_$S.tsv $P/out/${k}_$S.tsv; done; done
$PY $P/scripts/collect86.py $P/out > $P/out/report.md
echo "== done $(date)"
