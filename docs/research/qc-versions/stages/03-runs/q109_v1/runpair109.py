#!/usr/bin/env python3
"""Ticket 109 (map 106): call difference between two identical v1 (main @ 9fe147a) runs on the PALM14_E canonical BAM.

The frozen QC catalogue (f10195c, section 1) takes the call-layer noise floor delta_noise for comparisons involving v1
from this run pair. Same code, image, inputs and resources; separate work dirs (runs/main_PALM14_E vs runs/main_PALM14_E_rep2).
Join key = (cell, chr, start, end, ref, alt). Aggregate output only (targets as T1..Tn).
Writes q109_v1canon/out/runpair_PALM14_E.tsv (per target) and prints the totals.
"""
import collections
import csv

import pandas as pd

import common89 as C

W = "/beegfs/scratch/ieo6129/scmseq"
Q = f"{W}/q109_v1canon"
S = "PALM14_E"
inp = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample").loc[S]
tm = {}
for i, (c, s, e, r, a) in enumerate(C.bed_keys(inp["bed"])):
    for p in (s, s + 1, e):
        tm.setdefault((c, p), f"T{i + 1}")


def load(run):
    out = {}
    for r in csv.DictReader(open(f"{Q}/runs/{run}/results/{S}/{S}.csv")):
        k = (r["cell"], r["chr"], r["start"], r["end"], r["ref"], r["alt"])
        assert k not in out, "duplicate key"
        out[k] = (r["WT"], r["MUT"], r["MIS"], r["genotype"] or "NA")
    return out


a, b = load(f"main_{S}"), load(f"main_{S}_rep2")
keys = set(a) | set(b)
tot = collections.Counter()
per = collections.defaultdict(collections.Counter)
for k in keys:
    T = tm.get((k[1], int(k[2])), "off")
    pt = per[T]
    if k not in a or k not in b:
        tot["only_one_run"] += 1; pt["only_one_run"] += 1
        continue
    x, y = a[k], b[k]
    tot["rows"] += 1; pt["rows"] += 1
    if x[:3] != y[:3]:
        tot["count_diff"] += 1; pt["count_diff"] += 1
    if x[3] != y[3]:
        tot["call_diff"] += 1; pt["call_diff"] += 1
        pair = "->".join(sorted((x[3], y[3])))
        tot[pair] += 1; pt[pair] += 1
    for g, n in (("MUT", 1), ("WT", 1)):
        pt[f"{g}_run1"] += x[3] == g
        pt[f"{g}_run2"] += y[3] == g
    tot["MUT_run1"] += x[3] == "MUT"; tot["MUT_run2"] += y[3] == "MUT"
    tot["WT_run1"] += x[3] == "WT"; tot["WT_run2"] += y[3] == "WT"

print("== run pair totals", S)
for k in sorted(tot):
    print(f"{k}\t{tot[k]}")
called = max(tot["MUT_run1"] + tot["WT_run1"], 1)
print(f"call_diff / called rows (run 1)\t{tot['call_diff'] / called:.4f}")
rows = [dict(target=t, **per[t]) for t in sorted(per, key=lambda x: int(x[1:]) if x[1:].isdigit() else 999)]
df = pd.DataFrame(rows).fillna(0)
df.to_csv(f"{Q}/out/runpair_{S}.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(df.to_string(index=False))
