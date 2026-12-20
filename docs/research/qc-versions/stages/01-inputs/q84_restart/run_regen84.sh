#!/bin/bash
#SBATCH --job-name=q84_head
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
# Nextflow head for ticket 84 (q85's driver, snapshot in q84_restart/code). Usage: sbatch -p <part> --time=<t> --chdir=<run dir> run_regen84.sh <samplesheet>
# Per-process resources from the environment (regen.config). Outputs in <run dir>: patient data, HPC only.
set -euo pipefail
umask 027
SS=$1
W=/beegfs/scratch/ieo6129/scmseq/q84_restart
REFD=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard
export JAVA_HOME=/hpcnfs/data/PGP/zhan/miniconda3/envs/biomodal
export JAVA_CMD=$JAVA_HOME/bin/java
export PATH=$JAVA_HOME/bin:$PATH
export NXF_OPTS="-Xms1g -Xmx6g"
export NXF_SINGULARITY_CACHEDIR=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache
echo "host: $(hostname)  code: $(cat $W/code/NanoGen-proto/.rev)  sheet: $SS"
status=0
nextflow run "$W/code/NanoGen-proto/regen.nf" -profile singularity -c "$W/scripts/regen.config" \
  --input "$SS" \
  --minimap2_input_genome "$REFD/GRCh38_full_analysis_set_plus_decoy_hla.fa" \
  --minimap2_mindex "$REFD/GRCh38_full_analysis_set_plus_decoy_hla.fa.mmi" \
  --outdir "$PWD/results" -work-dir "$PWD/work" -ansi-log false -resume > nextflow_head.log 2>&1 || status=$?
echo "--- process status"
awk -F'\t' 'NR>1 {print $4, $6}' trace.txt | sort | uniq -c
echo "nextflow exit: $status"
exit $status
