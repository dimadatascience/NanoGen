#!/bin/bash
#SBATCH -p short
#SBATCH --time=00:10:00
#SBATCH --mem=2G
#SBATCH -c 1
#SBATCH --nice=1000000
#SBATCH -J q110probe
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q110_readdump/logs/probe_%j.log
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
V=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
for I in $A $V; do
  echo "== $I"
  sha256sum $I | cut -c1-16
  singularity exec -B /hpcnfs,/beegfs $I bash -c 'which python umi_tools bam-readcount samtools; umi_tools --version 2>&1 | head -2; samtools --version | head -1; bam-readcount --version 2>&1 | head -2; python -c "import sys,pysam,pandas,numpy;print(sys.version.split()[0],pysam.__version__,pandas.__version__,numpy.__version__)"; python -c "import pyarrow;print(\"pyarrow\",pyarrow.__version__)" 2>&1 | tail -1; python -c "import fastparquet;print(\"fastparquet\",fastparquet.__version__)" 2>&1 | tail -1; python -c "import scipy;print(\"scipy\",scipy.__version__)" 2>&1|tail -1'
done
