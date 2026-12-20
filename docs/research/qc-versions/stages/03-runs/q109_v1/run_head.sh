#!/bin/bash
#SBATCH --job-name=q109_head
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Wayfinder ticket 109 (map 106): v1 = main @ 9fe147a on the CANONICAL tagged BAMs of the 8 pool patients.
# main has no tagged-BAM entry point: q65_probe/code/NanoGen-main/from_bam.nf chains main's own
# SPLIT_BAM -> CONSENSUS -> COLLAPSE -> GENOTYPING modules, as long_reads() does after FIXTAGS (same as q66 / q97g mainold_*).
# Usage: sbatch --export=ALL --chdir=<run dir> run_head.sh <SAMPLE> <samplesheet sample,bam>   (ENVF = resource env, optional)
# BED from q79_full/sheets/inputs.tsv (the same BED the q79 v3 runs used). Outputs are patient data, HPC only;
# the Nextflow log holds cell barcodes in process tags and stays in the run dir.
set -euo pipefail; umask 027
S=$1; SS=$2
W=/beegfs/scratch/ieo6129/scmseq
if [ -n "${ENVF:-}" ]; then source "$ENVF"; fi
read -r _ _ BED _ < <(awk -F'\t' -v s="$S" '$1==s' $W/q79_full/sheets/inputs.tsv)
REF=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard/GRCh38_full_analysis_set_plus_decoy_hla.fa
export JAVA_HOME=/hpcnfs/data/PGP/zhan/miniconda3/envs/biomodal
export JAVA_CMD=$JAVA_HOME/bin/java PATH=$JAVA_HOME/bin:$PATH NXF_OPTS="-Xms1g -Xmx6g"
export NXF_SINGULARITY_CACHEDIR=/hpcnfs/data/DIMA/singularity_cache
CODE=$W/q65_probe/code/NanoGen-main
echo "host: $(hostname)  main $(cat $CODE/.rev)  sample: $S  env: ${ENVF:-none}"
echo "queue=${PROBE_QUEUE:-default} SPLIT=${SPLIT_MB:-d}MB/${SPLIT_MIN:-d}min CONS=${CONS_MB:-d}MB/${CONS_MIN:-d}min COLL=${COLL_MB:-d}/${COLL_MIN:-d} GENO=${GENO_MB:-d}/${GENO_MIN:-d}"
status=0
nextflow run "$CODE/from_bam.nf" -profile singularity -c "$W/q65_probe/scripts/probe.config" -c "$W/q109_v1canon/scripts/polite.config" \
  --input "$SS" --bedfile "$BED" --minimap2_input_genome "$REF" \
  --outdir "$PWD/results" -work-dir "$PWD/work" -ansi-log false -resume \
  > nextflow_head.log 2>&1 || status=$?
echo "--- process status"; awk -F'\t' 'NR>1 {print $4, $5}' trace.txt | sed 's/ (.*//' | sort | uniq -c
echo "nextflow exit: $status"; exit $status
