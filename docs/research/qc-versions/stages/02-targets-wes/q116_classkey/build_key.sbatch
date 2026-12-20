#!/bin/bash
#SBATCH -J q116key
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 00:10:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q116_classkey/logs/build_%j.log
set -euo pipefail
cd /beegfs/scratch/ieo6129/scmseq/q116_classkey
python3 -I build_key.py
