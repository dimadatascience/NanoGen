#!/bin/bash
#SBATCH -J q109_renice
#SBATCH -p medium
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH --time=2-00:00:00
#SBATCH -o /beegfs/scratch/ieo6129/scmseq/q109_v1canon/logs/renice_%j.log
# Ticket 109 (user request, 2026-12-16): keep every q109 task at the lowest priority (nice 1000000, as q97g nice.config)
# so the user's other jobs go first. The heads were launched without nice.config, so new Nextflow tasks are reniced
# here every 60 s (this watcher runs at normal priority, else it would itself wait behind everything): PENDING jobs whose work dir is under q109_v1canon/runs with nice 0. Exits when no q109 head remains.
set -uo pipefail
R=/beegfs/scratch/ieo6129/scmseq/q109_v1canon/runs
while squeue -u "$USER" -h -o "%j" | grep -q '^q109_.*_full$'; do
  ids=$(squeue -u "$USER" -h -t PENDING -o "%i|%y|%Z" | awk -F'|' -v r="$R" 'index($3, r) == 1 && $2 == 0 {print $1}' | paste -sd, -)
  if [ -n "$ids" ]; then
    scontrol update JobId="$ids" Nice=1000000 && echo "$(date +%F_%T) reniced $(echo "$ids" | tr , '\n' | wc -l)"
  fi
  sleep 60
done
echo "$(date +%F_%T) no q109 head left, exiting"
