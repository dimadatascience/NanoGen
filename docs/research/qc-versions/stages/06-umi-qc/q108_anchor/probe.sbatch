#!/bin/bash
#SBATCH -J q108probe
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 00:30:00
#SBATCH -o logs/probe_%j.log
IMG=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
SC=/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/scrnaseq
echo "== petagene test (LD_PRELOAD=$LD_PRELOAD)"
G=/hpcnfs/techunits/genomics/PublicData/Dima/gfrige/FASTQ
for f in $G/230619_A00302_0537_AHGNTHDMXY/Sample_S51432_Badami/FASTERQ/*_R2_001.fastq.gz $G/230811_A00302_0554_BHF55LDSX7/Sample_S52267_UV_esordio/FASTERQ/*_R1_001.fastq.gz; do
  echo "$(basename $f)"; zcat "$f" 2>&1 | head -2 | cut -c1-30
done
ls $G/*/Sample_S51431_Badami/FASTERQ/ $G/*/Sample_S51432_Badami/FASTERQ/ $G/*/Sample_S52267_UV_esordio/FASTERQ/ | grep -E "^/|_R[12]_001.fasterq$"
unset LD_PRELOAD
echo "== python modules"
singularity exec -B /hpcnfs,/beegfs $IMG python -c "import h5py,pysam,numpy;print(h5py.__version__,pysam.__version__,numpy.__version__)"
echo "== long-read tags"
singularity exec -B /hpcnfs,/beegfs $IMG samtools view /beegfs/scratch/ieo6129/scmseq/q85_regen/bams/PALM14_E_knownbc_CB_UB.bam chr5 2>/dev/null | head -3 | tr '\t' '\n' | grep -E "^(CB|UB|CR|UR|UY|CY):" 
echo "== h5 schema"
singularity exec -B /hpcnfs,/beegfs $IMG python - <<'PY'
import h5py
f=h5py.File('/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/scrnaseq/piva_analysis/tenx/samples_pre032024/results/cellranger/count/S54694_Palm_14_E/outs/molecule_info.h5','r')
def show(n,o):
    if isinstance(o,h5py.Dataset): print(n,o.shape,o.dtype)
f.visititems(show)
print(dict(f.attrs))
print(f['barcodes'][:2], f['umi'][:3], f['features/name'][:3])
PY
echo "== PALM21 2026 BAM header"
singularity exec -B /hpcnfs,/beegfs $IMG samtools view -H $SC/ozay_analysis/tenx/samples_260901/cellranger/count/PALM21_E/outs/possorted_genome_bam.bam | grep -E "^@(RG|CO|PG)" | cut -c1-250 | head -12
for m in $SC/piva_analysis/tenx/samples_022025/results/cellranger/count/S60984_PALM_21 $SC/ozay_analysis/tenx/samples_260901/cellranger/count/PALM21_E; do echo "-- $m"; cat $m/outs/metrics_summary.csv; echo; done
grep -i palm21 $SC/ozay_analysis/tenx/samples_260901/*.csv $SC/ozay_analysis/tenx/samples_260901/pipeline_info/*.txt 2>/dev/null | cut -c1-300 | head
echo DONE
