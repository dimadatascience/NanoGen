#!/usr/bin/env python3
"""Ticket 82 pilot: outcome-blind coverage per target, aggregate only (T1..Tn, no barcodes).

Usage: cov82.py <BED> <arm>=<run dir> [<arm>=<run dir> ...]

Scored cells = the PALM14E QC list. Groups: neg = T/B/NK CSV; tum = ct == "Leukemic"; amb = Ambiguous.
Covered = WT + MUT >= 1 UMI. Only the WT + MUT sum is read: no MUT count, MUT fraction or call is
read or printed (the power check must stay blind). Targets are numbered in BED order.
"""
import csv
import sys
from collections import defaultdict

S = "PALM14_E"
O = "/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis"
ANNOT = "/beegfs/scratch/ieo6129/scmseq/q74_intake/out/annot_PALM14_E.csv"

bed, arms = sys.argv[1], [a.split("=", 1) for a in sys.argv[2:]]
key = {}
for line in open(bed):
    f = line.split("\t")
    if len(f) >= 2 and f[1].strip().isdigit():
        key.setdefault((f[0], f[1].strip()), f"T{len(key) + 1}")
targets = list(dict.fromkeys(key.values()))

qc = {l.strip() for l in open(f"{O}/seu_objects/{S}_qc_10x_barcodes.txt") if l.strip()}
neg = {r["cell"] for r in csv.DictReader(open(f"{O}/seu_objects/{S}_T_B_barcodes.csv")) if r["sample"] == S}
ct = {r["cell16"]: r["ct"] for r in csv.DictReader(open(ANNOT))}


def group(cell):
    if cell in neg:
        return "neg"
    return {"Leukemic": "tum", "Ambiguous": "amb"}.get(ct.get(cell), "other")


res = {}
for arm, run in arms:
    agg = defaultdict(lambda: defaultdict(int))
    seen, unmapped = set(), 0
    with open(f"{run}/results/{S}/{S}.csv") as fh:
        for r in csv.DictReader(fh):
            chrom, start = r["target_id"].split(":")[:2]
            t = key.get((chrom, start))
            if t is None:
                unmapped += 1
                continue
            cell = r["cell"]
            seen.add(cell)
            if cell not in qc:
                continue
            n = int(float(r["WT"] or 0)) + int(float(r["MUT"] or 0))
            if n > 0:
                g = group(cell)
                agg[t][g] += 1
                agg[t]["umi"] += n
    res[arm] = agg
    print(f"# {arm}: cells in output {len(seen)}, of which QC {len(seen & qc)} / {len(qc)}; "
          f"neg in QC {len(neg & qc)}; rows off-BED {unmapped}")

names = [a for a, _ in arms]
print("target\t" + "\t".join(f"{m}_{a}" for m in ("neg", "tum", "amb", "umi") for a in names))
tot = {a: defaultdict(int) for a in names}
for t in targets:
    row = []
    for m in ("neg", "tum", "amb", "umi"):
        for a in names:
            v = res[a][t][m]
            tot[a][m] += v
            row.append(v)
    print(t, *row, sep="\t")
print("pooled", *[tot[a][m] for m in ("neg", "tum", "amb", "umi") for a in names], sep="\t")

if "default" in names:
    print("\n# ratios vs default (per target and pooled)")
    for a in names:
        if a == "default":
            continue
        print(f"target\tneg_{a}/default\ttum_{a}/default\tumi_{a}/default")
        for t in targets + ["pooled"]:
            src = (lambda m, x: tot[x][m]) if t == "pooled" else (lambda m, x, t=t: res[x][t][m])
            out = [f"{src(m, a) / src(m, 'default'):.3f}" if src(m, "default") else "NA" for m in ("neg", "tum", "umi")]
            print(t, *out, sep="\t")
