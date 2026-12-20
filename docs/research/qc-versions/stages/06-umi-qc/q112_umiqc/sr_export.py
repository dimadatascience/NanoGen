#!/usr/bin/env python3
"""Ticket #112 (U2): export the Cell Ranger short-read UMIs per QC cell x target from molecule_info.h5.
Decoding as q108_anchor/scripts/anchor.py (2-bit, 12-mer). Runs in the scanpy-1.7.2 image (h5py).

usage: sr_export.py SAMPLE H5 QC_LIST BED OUT_TSV_GZ
Output (HPC only, patient data): T, cell (bare barcode), umi, reads (short-read reads of that UMI).
"""
import gzip
import sys
from collections import defaultdict

import h5py
import numpy as np

S, h5, qc, bed, out = sys.argv[1:6]
BASES = "ACGT"
L = 12


def dec(u):
    return "".join(BASES[(int(u) >> (2 * (L - 1 - k))) & 3] for k in range(L))


qset = {l.strip().split("-")[0] for l in open(qc) if l.strip()}
tg = {}
for i, l in enumerate(x for x in open(bed) if x.strip()):
    tg[f"T{i + 1}"] = l.rstrip("\n").split("\t")[5]
f = h5py.File(h5, "r")
bcs = [b.decode().split("-")[0] for b in f["barcodes"][:]]
keep_b = np.array([b in qset for b in bcs])
names = [n.decode() for n in f["features/name"][:]]
fid2g = {i: n for i, n in enumerate(names) if n in set(tg.values())}
tf = np.array(sorted(fid2g), dtype=np.int64)
N = f["feature_idx"].shape[0]
sr = defaultdict(int)  # (gene, barcode idx, umi int) -> reads
CH = 20_000_000
for s in range(0, N, CH):
    e = min(N, s + CH)
    fi = f["feature_idx"][s:e]
    m = np.isin(fi, tf)
    if not m.any():
        continue
    bi = f["barcode_idx"][s:e][m].astype(np.int64)
    k = keep_b[bi]
    bi, fi2 = bi[k], fi[m][k]
    um = f["umi"][s:e][m][k]
    cnt = f["count"][s:e][m][k]
    for b, fe, u, c in zip(bi, fi2, um, cnt):
        sr[(fid2g[int(fe)], int(b), int(u))] += int(c)
by_gene = defaultdict(list)
for (g, b, u), c in sr.items():
    by_gene[g].append((b, u, c))
n = 0
with gzip.open(out, "wt") as o:
    o.write("T\tcell\tumi\treads\n")
    for t, g in tg.items():
        for b, u, c in by_gene.get(g, ()):
            o.write(f"{t}\t{bcs[b]}\t{dec(u)}\t{c}\n")
            n += 1
print(S, "targets", len(tg), "rows", n, flush=True)
