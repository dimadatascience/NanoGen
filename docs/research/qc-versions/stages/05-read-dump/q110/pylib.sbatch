#!/bin/bash
#SBATCH -p short
#SBATCH --time=00:20:00
#SBATCH --mem=4G
#SBATCH -c 1
#SBATCH --nice=1000000
#SBATCH -J q110pylib
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q110_readdump/logs/pylib_%j.log
A=/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img
L=/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib
mkdir -p $L
echo skip-install
singularity exec -B /hpcnfs,/beegfs --env PYTHONPATH=$L,LD_LIBRARY_PATH=/mambaforge/lib $A python -c "import pyarrow, pyarrow.parquet, pandas as pd; print('ok', pyarrow.__version__); pd.DataFrame({'a':[1]}).to_parquet('/tmp/x.parquet'); print(pd.read_parquet('/tmp/x.parquet'))"
