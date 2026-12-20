#!/bin/bash
#SBATCH --job-name=q145_head
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Ticket 145 (spec 138): HPC acceptance run of --genotyping_mode on genotype-v3 @ e657b4f (code/NanoGen-e657b4f),
# from the SAME canonical tagged BAMs, negatives, BED and params as the scored q79 v3 @ 61d8809 runs
# (q79_full/sheets/inputs.tsv; --min_mut_umis 1). Only bin/long_reads/genotyping.py and genotyping.nf differ
# between 61d8809 and e657b4f, so upstream tasks are unchanged.
# One launch dir per sample: relaxed runs first; strict runs AFTER it in the same dir with -resume, so only
# GENOTYPING re-runs and both modes see identical counts. Outputs go to results_<mode>/.
# Usage: sbatch --export=ALL --chdir=<run dir> run_head.sh <relaxed|strict> <SAMPLE> <samplesheet sample,bam>
#        (ENVF = resource env, optional; unset = probe.config mock defaults)
# Outputs are patient data, HPC only; the Nextflow log holds cell barcodes in process tags and stays in the run dir.
set -euo pipefail; umask 027
MODE=$1; S=$2; SS=$3
case $MODE in relaxed|strict) ;; *) echo "unknown mode $MODE"; exit 2 ;; esac
W=/beegfs/scratch/ieo6129/scmseq; Q=$W/q145_accept
if [ -n "${ENVF:-}" ]; then source "$ENVF"; fi
read -r _ _ BED NEG _ < <(awk -F'\t' -v s="$S" '$1==s' $W/q79_full/sheets/inputs.tsv)
REF=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard/GRCh38_full_analysis_set_plus_decoy_hla.fa
export JAVA_HOME=/hpcnfs/data/PGP/zhan/miniconda3/envs/biomodal
export JAVA_CMD=$JAVA_HOME/bin/java PATH=$JAVA_HOME/bin:$PATH NXF_OPTS="-Xms1g -Xmx6g"
export NXF_SINGULARITY_CACHEDIR=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache
CODE=$Q/code/NanoGen-e657b4f
echo "host: $(hostname)  code $(cat $CODE/.rev)  mode: $MODE  sample: $S  env: ${ENVF:-none}"
echo "queue=${PROBE_QUEUE:-default} SPLIT=${SPLIT_MB:-d}MB/${SPLIT_MIN:-d}min CONS=${CONS_MB:-d}MB/${CONS_MIN:-d}min COLL=${COLL_MB:-d}/${COLL_MIN:-d} GENO=${GENO_MB:-d}/${GENO_MIN:-d}"
echo "== md5 (must match scripts/code.md5)"; (cd $CODE && md5sum -c --quiet $Q/scripts/code.md5) && echo "code md5 OK"
status=0
nextflow run "$CODE/main.nf" -entry LONG_READS -profile singularity \
  -c "$W/q65_probe/scripts/probe.config" -c "$Q/scripts/polite.config" \
  --input "$SS" --input_type tagged_bam --bedfile "$BED" --minimap2_input_genome "$REF" \
  --negative_cells "$NEG" --min_mut_umis 1 --genotyping_mode "$MODE" \
  --outdir "$PWD/results_$MODE" -work-dir "$PWD/work" -ansi-log false -resume \
  > nextflow_head_$MODE.log 2>&1 || status=$?
cp -f trace.txt trace_$MODE.txt 2>/dev/null || true
echo "--- process status ($MODE)"; awk -F'\t' 'NR>1 {print $4, $5}' trace_$MODE.txt | sed 's/ (.*//' | sort | uniq -c
echo "nextflow exit: $status"; exit $status
