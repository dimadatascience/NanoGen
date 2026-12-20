#!/bin/bash
#SBATCH -J q165brc
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q165_mapq/logs/%x_%j.log
set -euo pipefail
W=/beegfs/scratch/ieo6129/scmseq
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
REF=/hpcnfs/scratch/P_DIMA_SCMSEQ/resources/ref_standard/GRCh38_full_analysis_set_plus_decoy_hla.fa
BED=$(awk -F'\t' '$1=="PALM14_E"{print $3}' $W/q79_full/sheets/inputs.tsv)
BAM=$(awk -F'\t' '$1=="PALM14_E"{print $2}' $W/q79_full/sheets/inputs.tsv)
T=$(mktemp -d /tmp/q165.XXXX)
R="singularity exec -B /hpcnfs,/beegfs,/tmp $IMG"
cut -f1-3 $BED | head -1 | awk '{print $1"\t"$2-60"\t"$3+60}' > $T/r.bed
$R samtools view -b -s 0.001 -L $T/r.bed -o $T/s.bam $BAM; $R samtools index $T/s.bam
cut -f1-3 $BED > $T/sites.bed; $R bam-readcount -f $REF --site-list $T/sites.bed -b 20 $T/s.bam -p 2>&1 | grep -v LD_PRELOAD | head -3 | cut -c1-150
echo "reads $($R samtools view -c $T/s.bam)"
ls -la $REF* | head
t=$(date +%s%N); for i in 1 2 3; do $R bam-readcount -f $REF --site-list $T/sites.bed -b 20 $T/s.bam -p > /dev/null 2>&1; done; echo "shared ref x3: $(( ($(date +%s%N) - t)/1000000 )) ms"
t=$(date +%s%N); for i in 1 2 3; do $R bash -c "true"; done; echo "container start x3: $(( ($(date +%s%N) - t)/1000000 )) ms"
t=$(date +%s%N); $R bash -c "for i in 1 2 3; do bam-readcount -f $REF --site-list $T/sites.bed -b 20 $T/s.bam -p > /dev/null 2>&1; done"; echo "shared ref x3 one container: $(( ($(date +%s%N) - t)/1000000 )) ms"
CH=$(cut -f1 $BED | sort -u | tr '\n' ' ')
$R samtools faidx $REF $CH > $T/sub.fa; $R samtools faidx $T/sub.fa
t=$(date +%s%N); $R bash -c "for i in 1 2 3; do bam-readcount -f $T/sub.fa --site-list $T/sites.bed -b 20 $T/s.bam -p > /dev/null 2>&1; done"; echo "sub ref x3: $(( ($(date +%s%N) - t)/1000000 )) ms"
$R bash -c "bam-readcount -f $REF --site-list $T/sites.bed -b 20 $T/s.bam -p 2>/dev/null | md5sum; bam-readcount -f $T/sub.fa --site-list $T/sites.bed -b 20 $T/s.bam -p 2>/dev/null | md5sum"
rm -rf $T
