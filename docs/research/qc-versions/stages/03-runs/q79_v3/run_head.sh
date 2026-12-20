#!/bin/bash
#SBATCH --job-name=q79_head
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=8:00:00
# Wayfinder ticket 79 (map 72): Nextflow head for one patient and one arm, from the tagged BAM.
#   v3    = genotype-v3 @ 61d8809 (q65_probe/code/NanoGen-v3), --negative_cells = T/B/NK, --min_mut_umis 1
#   proto = prototype/position-tolerant-indel @ c77e147 (q75_indel/code/NanoGen-proto), --indel_window 12, otherwise identical
# Usage: sbatch --export=ALL --chdir=<run dir> run_head.sh <v3|proto> <SAMPLE> <samplesheet sample,bam>
# BED and negatives come from q79_full/sheets/inputs.tsv. Per-process resources come from the environment
# via q65_probe/scripts/probe.config (unset = mock defaults); source the env INSIDE this script with ENVF.
# Outputs are patient data, HPC only; the Nextflow log holds cell barcodes in process tags and stays in the run dir.
set -euo pipefail
umask 027
VER=$1; S=$2; SS=$3
W=/beegfs/scratch/ieo6129/scmseq
if [ -n "${ENVF:-}" ]; then source "$ENVF"; fi
read -r _ _ BED NEG _ < <(awk -F'\t' -v s="$S" '$1==s' $W/q79_full/sheets/inputs.tsv)
REF=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard/GRCh38_full_analysis_set_plus_decoy_hla.fa
export JAVA_HOME=/hpcnfs/data/PGP/zhan/miniconda3/envs/biomodal
export JAVA_CMD=$JAVA_HOME/bin/java
export PATH=$JAVA_HOME/bin:$PATH
export NXF_OPTS="-Xms1g -Xmx6g"
export NXF_SINGULARITY_CACHEDIR=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache
case $VER in
  v3)    CODE=$W/q65_probe/code/NanoGen-v3;    EXTRA=() ;;
  proto) CODE=$W/q75_indel/code/NanoGen-proto; EXTRA=(--indel_window 12) ;;
  *) echo "unknown arm $VER"; exit 2 ;;
esac
echo "host: $(hostname)  arm: $VER $(cat $CODE/.rev)  sample: $S  env: ${ENVF:-none}"
echo "queue=${PROBE_QUEUE:-default} SPLIT=${SPLIT_MB:-d}MB/${SPLIT_MIN:-d}min CONS=${CONS_MB:-d}MB/${CONS_MIN:-d}min COLL=${COLL_MB:-d}/${COLL_MIN:-d} GENO=${GENO_MB:-d}/${GENO_MIN:-d}"
status=0
nextflow run "$CODE/main.nf" -entry LONG_READS -profile singularity -c "$W/q65_probe/scripts/probe.config" \
  --input "$SS" --input_type tagged_bam --bedfile "$BED" --minimap2_input_genome "$REF" \
  --negative_cells "$NEG" --min_mut_umis 1 ${EXTRA[@]+"${EXTRA[@]}"} \
  --outdir "$PWD/results" -work-dir "$PWD/work" -ansi-log false -resume \
  > nextflow_head.log 2>&1 || status=$?
echo "--- process status"
awk -F"\t" 'NR>1 {print $4, $5}' trace.txt | sort | uniq -c
echo "nextflow exit: $status"
exit $status
