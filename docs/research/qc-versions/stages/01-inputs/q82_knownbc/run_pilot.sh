#!/bin/bash
#SBATCH --job-name=q82_head
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Nextflow head for the ticket 82 pilot.
# Usage: sbatch -p <part> --time=<t> --chdir=<run dir> run_pilot.sh <fastq|tagged_bam> <samplesheet>
# Per-process resources from the environment (pilot.config). Outputs in <run dir>: patient data, HPC only.
# The Nextflow log holds cell barcodes in process tags: it stays in the run dir.
set -euo pipefail
umask 027
MODE=$1; SS=$2
W=/beegfs/scratch/ieo6129/scmseq/q82_knownbc
O=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis
REFD=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard
BED=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/zhan_analysis/panel2026/PALM14E/target.bed
export JAVA_HOME=/hpcnfs/data/PGP/zhan/miniconda3/envs/biomodal
export JAVA_CMD=$JAVA_HOME/bin/java
export PATH=$JAVA_HOME/bin:$PATH
export NXF_OPTS="-Xms1g -Xmx6g"
export NXF_SINGULARITY_CACHEDIR=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache
echo "host: $(hostname)  code: $(cat $W/code/NanoGen-proto/.rev)  mode: $MODE"
status=0
nextflow run "$W/code/NanoGen-proto/main.nf" -entry LONG_READS -profile singularity -c "$W/scripts/pilot.config" \
  --input "$SS" --input_type "$MODE" --bedfile "$BED" \
  --minimap2_input_genome "$REFD/GRCh38_full_analysis_set_plus_decoy_hla.fa" \
  --minimap2_mindex "$REFD/GRCh38_full_analysis_set_plus_decoy_hla.fa.mmi" \
  --negative_cells "$O/seu_objects/PALM14_E_T_B_barcodes.csv" \
  --outdir "$PWD/results" -work-dir "$PWD/work" -ansi-log false -resume > nextflow_head.log 2>&1 || status=$?
echo "--- process status"
awk -F'\t' 'NR>1 {print $4, $5}' trace.txt | sort | uniq -c
echo "nextflow exit: $status"
exit $status
