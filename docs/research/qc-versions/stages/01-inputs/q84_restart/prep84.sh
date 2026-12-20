#!/bin/bash
# Run on hpc_new login node (light): copy driver config, write LF copies of the old-panel BEDs, report variant classes.
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq/q84_restart
cd $W
cp /beegfs/scratch/ieo6129/scmseq/q85_regen/scripts/regen.config scripts/
chmod +x scripts/*.sh
for s in AML4 AML5 sAML1; do
  tr -d '\r' < /hpcnfs/scratch/P_DIMA_SCMSEQ/data/nanopore_enrichment/old_panel/$s.bed > derived/$s.bed
done
wc -l derived/*.bed
echo "CR left: $(cat derived/*.bed | tr -cd '\r' | wc -c)"
for s in AML4 AML5 sAML1; do
  echo "$s: SNV $(awk -F'\t' 'length($4)==1 && length($5)==1' derived/$s.bed | wc -l), indel $(awk -F'\t' '!(length($4)==1 && length($5)==1)' derived/$s.bed | wc -l), distinct sites $(cut -f1,2 derived/$s.bed | sort -u | wc -l)"
done
