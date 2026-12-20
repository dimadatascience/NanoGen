#!/usr/bin/env python3
"""Ticket 109 (map 106): v1 = main @ 9fe147a on the CANONICAL BAMs of the 8 pool patients.

Per patient, aggregate only (targets as T1..Tn):
  - run health from trace.txt (tasks per process, failed/retried, peak RSS, max wall);
  - call totals of the new run (rows, MUT / WT / NA rows, off-BED rows);
  - genotyped / MUT cells with the q97g grid definitions (genotyped = MUT or WT at >= 1 target; QC = in the
    run's short-read QC list; 2-UMI = MUT with >= 2 MUT UMIs), side by side with the OLD-BAM v1 run
    (q97g mainold_*) and with v3 / v3-ub on the canonical BAM (q97g out/grid.tsv).
Writes q109_v1canon/out/{health,totals,grid_v1canon,targets}.tsv.
"""
import collections
import csv
import sys

import pandas as pd

import common89 as C

W = "/beegfs/scratch/ieo6129/scmseq"
Q = f"{W}/q109_v1canon"
G = f"{W}/q97g_grid"
SAMPLES = ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E", "AML4", "AML5", "sAML1"]
new_inp = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample")
old_inp = pd.read_csv(f"{G}/sheets/inputs.tsv", sep="\t").set_index("sample")
suffix = sys.argv[1] if len(sys.argv) > 1 else ""   # "_mock" for the mocks


def tmap(bed):
    by = {}
    for i, (c, s, e, r, a) in enumerate(C.bed_keys(bed)):
        for p in (s, s + 1, e):
            by.setdefault((c, p), f"T{i + 1}")
    return by


def to_mb(x):
    x = (x or "").strip()
    if not x or x == "-":
        return 0.0
    v, u = x.split()
    return float(v) * {"B": 1 / 2**20, "KB": 1 / 1024, "MB": 1, "GB": 1024, "TB": 2**20}[u]


def to_s(x):
    x = (x or "").strip()
    if not x or x == "-":
        return 0.0
    t = 0.0
    for part in x.split():
        for u, f in (("ms", 1e-3), ("h", 3600), ("m", 60), ("s", 1), ("d", 86400)):
            if part.endswith(u):
                t += float(part[: -len(u)]) * f
                break
    return t


def health(run, S):
    rows = list(csv.DictReader(open(f"{run}/trace.txt"), delimiter="\t"))
    out = []
    for p in ("SPLIT_BAM", "CONSENSUS", "COLLAPSE", "GENOTYPING"):
        rs = [r for r in rows if r["process"].split(" ")[0] == p]
        done = [r for r in rs if r["status"] in ("COMPLETED", "CACHED")]
        out.append(dict(sample=S, run=run.split("/")[-1], process=p, tasks=len(rs), completed=len(done),
                        failed_or_retried=sum(1 for r in rs if r["status"] not in ("COMPLETED", "CACHED") or int(r["attempt"]) > 1),
                        max_rss_MB=round(max([to_mb(r["peak_rss"]) for r in rs] or [0])),
                        max_wall_s=round(max([to_s(r["realtime"]) for r in rs] or [0])),
                        sum_wall_h=round(sum(to_s(r["realtime"]) for r in rs) / 3600, 2)))
    return out


def calls(base, irow):
    qc, tm = C.read_list(irow["qc"]), tmap(irow["bed"])
    tot = collections.Counter()
    g, gq, m, mq, m2 = set(), set(), set(), set(), set()
    pt = collections.defaultdict(collections.Counter)
    for r in csv.DictReader(open(f"{base}.csv")):
        cb, gt = C.bare(r["cell"]), r["genotype"] or "NA"
        T = tm.get((r["chr"], int(r["start"])), "off")
        tot["rows"] += 1
        tot[gt] += 1
        tot["off_bed"] += T == "off"
        pt[T][gt] += 1
        if gt in ("MUT", "WT"):
            g.add(cb)
            if cb in qc:
                gq.add(cb)
        if gt == "MUT":
            m.add(cb)
            if cb in qc:
                mq.add(cb)
            if float(r["MUT"] or 0) >= 2:
                m2.add(cb)
                tot["mut_calls_2umi"] += 1
    return dict(rows=tot["rows"], MUT=tot["MUT"], WT=tot["WT"], NA=tot["NA"], off_bed=tot["off_bed"],
                genotyped=len(g), genotyped_qc=len(gq), mut_cells=len(m), mut_cells_qc=len(mq), mut_cells_2umi=len(m2),
                mut_calls=tot["MUT"], mut_calls_2umi=tot["mut_calls_2umi"]), pt


H, T, R, PT = [], [], [], []
for S in SAMPLES:
    new = f"{Q}/runs/main_{S}{suffix}"
    H += health(new, S)
    d_new, pt_new = calls(f"{new}/results/{S}/{S}", new_inp.loc[S])
    T.append(dict(sample=S, bam="canonical" + suffix, **d_new))
    if suffix:
        continue
    d_old, pt_old = calls(f"{G}/runs/mainold_{S}/results/{S}/{S}", old_inp.loc[S])
    T.append(dict(sample=S, bam="old", **d_old))
    for t in sorted(set(pt_new) | set(pt_old), key=lambda x: int(x[1:]) if x[1:].isdigit() else 999):
        PT.append(dict(sample=S, target=t, **{f"{k}_{lab}": p[t][k] for lab, p in (("canonical", pt_new), ("old", pt_old))
                                              for k in ("MUT", "WT", "NA")}))

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
h, t = pd.DataFrame(H), pd.DataFrame(T)
h.to_csv(f"{Q}/out/health{suffix}.tsv", sep="\t", index=False)
t.to_csv(f"{Q}/out/totals{suffix}.tsv", sep="\t", index=False)
print("== run health\n", h.to_string(index=False))
print("== call totals\n", t.to_string(index=False))
if not suffix:
    pd.DataFrame(PT).to_csv(f"{Q}/out/targets.tsv", sep="\t", index=False)
    print("== per target\n", pd.DataFrame(PT).to_string(index=False))
    grid = pd.read_csv(f"{G}/out/grid.tsv", sep="\t")
    grid = grid[grid["sample"].isin(SAMPLES)]
    cols = ["genotyped", "genotyped_qc", "mut_cells", "mut_cells_qc", "mut_cells_2umi", "mut_calls", "mut_calls_2umi"]
    v1c = t[t.bam == "canonical"].assign(callset="v1 original (main 9fe147a)", bam="new BAM")[["sample", "callset", "bam"] + cols]
    out = pd.concat([grid[["sample", "callset", "bam"] + cols], v1c]).sort_values(["sample", "bam", "callset"])
    out.to_csv(f"{Q}/out/grid_v1canon.tsv", sep="\t", index=False)
    print("== grid with v1 on the canonical BAM\n", out.to_string(index=False))
