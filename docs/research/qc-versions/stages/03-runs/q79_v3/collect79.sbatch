#!/bin/bash
#SBATCH -J q79_collect
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
# Ticket 79: aggregate run stats of the 16 full runs + implementation check (aggregate output only).
set -uo pipefail
umask 027
Q=/beegfs/scratch/ieo6129/scmseq/q79_full
IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
SX="singularity exec -B /hpcnfs -B /beegfs $IMG"
SAMPLES="PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1"
echo "=== trace aggregates (process n not_ok_or_retry max_rss_MB max_wall_s sum_wall_h)"
for S in $SAMPLES; do for A in v3 proto; do
  r=$Q/runs/${A}_$S
  echo "--- ${A}_$S  $(tail -n 1 $Q/logs/head_full_${A}_${S}_*.log)"
  $SX python3 - "$r/trace.txt" <<'PY'
import csv, re, sys
U={"B":1/2**20,"KB":1/1024,"MB":1,"GB":1024}
mb=lambda s:(lambda m: float(m.group(1))*U[m.group(2)] if m else 0)(re.match(r"([\d.]+)\s*([KMG]?B)",s or ""))
def sec(s):
    return sum(float(v)*{"ms":1e-3,"s":1,"m":60,"h":3600,"d":86400}[u] for v,u in re.findall(r"([\d.]+)\s*(ms|d|h|m|s)",s or ""))
by={}
for r in csv.DictReader(open(sys.argv[1]),delimiter="\t"):
    by.setdefault(r["process"].split(":")[-1],[]).append(r)
for p,rs in by.items():
    bad=sum(r["status"]!="COMPLETED" or int(r["attempt"] or 1)>1 for r in rs)
    print(p,len(rs),bad,round(max(mb(r["peak_rss"]) for r in rs)),round(max(sec(r["realtime"]) for r in rs)),round(sum(sec(r["realtime"]) for r in rs)/3600,1),sep="\t")
PY
  ls -la $r/results/$S/ | awk 'NR>1 && $NF ~ /csv$/ {print "   ", $5, $NF}'
done; done
echo "=== head jobs"
sacct -X -n -j $(seq -s, 9077964 9077979),9169625 --format=JobID,JobName%20,State,Start,End,Elapsed
echo "=== implementation check + coverage"
for S in $SAMPLES; do $SX python3 -B $Q/scripts/check79.py $Q/runs $S || echo "=== $S check79 crashed"; done
