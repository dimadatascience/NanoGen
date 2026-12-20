#!/bin/bash
#SBATCH -p short
#SBATCH -J q88_derive
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 00:10:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q88_lib2/logs/%x_%j.out
# Ticket 88: PALM07E library-2 (orig.ident PALM07_2) QC universe, negatives (T/NK u B), labels; same rule as q74 library 1.
# Checks against the original QC list and T/B/NK CSV (aggregate counts only).
set -euo pipefail
umask 027
W=/beegfs/scratch/ieo6129/scmseq
A=$W/q74_intake/out/annot_PALM07_E.csv
SEU=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/seu_objects
D=$W/q88_lib2/derived
mkdir -p $D
tr -d '"' < $A | awk -F, 'NR>1 && $2=="PALM07_2"{print $1}' > $D/PALM07_E_lib2_qc_10x_barcodes.txt
{ echo "sample,cell"; tr -d '"' < $A | awk -F, 'NR>1 && $2=="PALM07_2" && ($4=="T/NK_cells"||$4=="B_cells"){print "PALM07_E,"$1}'; } > $D/PALM07_E_lib2_T_B_barcodes.csv
tr -d '"' < $A | awk -F, 'NR>1 && $2=="PALM07_2"{print $1","$4}' > $D/PALM07_E_lib2_ct.csv
bc16() { grep -oE '[ACGT]{16}' "$1" | sort -u; }
bc16 $D/PALM07_E_lib2_qc_10x_barcodes.txt > $W/q88_lib2/tmp_lib2qc
bc16 $SEU/PALM07_E_qc_10x_barcodes.txt > $W/q88_lib2/tmp_qc
tail -n +2 $D/PALM07_E_lib2_T_B_barcodes.csv | bc16 /dev/stdin > $W/q88_lib2/tmp_lib2tb
tail -n +2 $SEU/PALM07_E_T_B_barcodes.csv | bc16 /dev/stdin > $W/q88_lib2/tmp_tb
c() { comm $1 $2 $3 | wc -l; }
T=$W/q88_lib2
echo "lib2 annotation cells: $(wc -l < $T/tmp_lib2qc); original QC list: $(wc -l < $T/tmp_qc); shared: $(c -12 $T/tmp_lib2qc $T/tmp_qc); annot-only: $(c -23 $T/tmp_lib2qc $T/tmp_qc); QC-only: $(c -13 $T/tmp_lib2qc $T/tmp_qc)"
echo "lib2 derived negatives: $(wc -l < $T/tmp_lib2tb); original T/B/NK CSV: $(wc -l < $T/tmp_tb); original in lib2 QC: $(c -12 $T/tmp_tb $T/tmp_qc); derived ⊆ original: $(c -12 $T/tmp_lib2tb $T/tmp_tb); original-in-QC not derived: $(comm -12 $T/tmp_tb $T/tmp_qc | comm -23 - $T/tmp_lib2tb | wc -l)"
echo "lib2 labels:"; cut -d, -f2 $D/PALM07_E_lib2_ct.csv | sort | uniq -c
rm -f $T/tmp_*
