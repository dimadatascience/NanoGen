#!/bin/bash
# Ticket #112: install rapidfuzz next to pyarrow and probe the dump sizes.
#SBATCH -J q112probe
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=40G
#SBATCH -t 01:00:00
#SBATCH --nice=1000000
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q112_umiqc/logs/%x_%j.log
set -euo pipefail
unset LD_PRELOAD
Q=/beegfs/scratch/ieo6129/scmseq/q112_umiqc
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
P110=/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib
singularity exec -B /hpcnfs,/beegfs $A python -c 'import sys,numpy,scipy,pandas;print(sys.version,numpy.__version__,scipy.__version__,pandas.__version__)'
if [ ! -d $Q/pylib/rapidfuzz ]; then
  singularity exec -B /hpcnfs,/beegfs $A python -m pip install --no-deps --target $Q/pylib rapidfuzz
fi
RUN="singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$Q/pylib:$P110,LD_LIBRARY_PATH=/mambaforge/lib $A"
$RUN python -c 'import rapidfuzz,pyarrow;from rapidfuzz.distance import Levenshtein as L;print(rapidfuzz.__version__,pyarrow.__version__,L.distance("ACGTACGTACGT","ACGTACGAACGT"))'
$RUN python $Q/code/probe112.py PALM14_E AML4 PALM08_E PALM11_E
