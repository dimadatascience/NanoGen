"""PALM11E T1 re-called with v3 and v3-ub on the MAPQ 20 / 15 / 10 counts of ticket 165 (post hoc, ticket 159).

v3 = genotype-v3 @ 61d8809 call_targets() on each limit's counts, with the canonical negative-control list.
v3-ub = call() with P_null_ub = min(1, P_s + CPU(n_neg_mut, n_neg_umis)), as in docs/versions.md section 10.
Compartments (tumour / negative control / ambiguous) as in report (A) (common89.load).
Checks: MAPQ 20 reproduces report (A)'s T1 calls for v3 and v3-ub in every compartment.
Output: one aggregate TSV (T1 only, no barcodes, no gene or coordinates).
"""
import sys

import numpy as np
import pandas as pd
from scipy.stats import beta

W = "/beegfs/scratch/ieo6129/scmseq"
sys.path.insert(0, f"{W}/q65_probe/code/NanoGen-v3/bin/long_reads")
sys.path.insert(0, f"{W}/q89_score/code")
import common89 as C  # noqa: E402
import genotyping as G  # noqa: E402

S = "PALM11_E"
OUT = sys.argv[1]


def cpu(x, n):
    return 1.0 if n == 0 or x == n else float(beta.ppf(0.95, x + 1, n - x))


d, tg, _, _ = C.load(S)
tid = tg.loc["T1", "target_id"]
comp = d.drop_duplicates("bc").set_index("bc")["set"].map({"leuk": "tum", "neg": "neg", "amb": "amb"})
inputs = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample")
neg_cells = G.read_negative_cells(inputs.loc[S, "negatives"], S)

ref = {  # report (A) T1 calls at MAPQ 20 (q113 c1 matrix, tumour): v3 and v3-ub
    "v3": {"MUT": 938, "WT": 2412, "NA": 1314},
    "v3-ub": {"MUT": 931, "WT": 2412, "NA": 1321},
}
rows = []
for m in (20, 15, 10):
    counts = pd.read_csv(f"{W}/q165_mapq/out/{S}/counts_m{m}.csv.gz")
    calls, targets = G.call_targets(counts, error_floor=1e-4, min_mut_umis=1, snv_min_base_quality=20,
                                    negative_cells=neg_cells)
    t = targets.set_index("target_id").loc[tid]
    x = calls[calls["target_id"] == tid].copy()
    x["bc"] = x["cell"].map(C.bare)
    x["comp"] = x["bc"].map(comp)
    x = x[x["comp"].notna()]
    # cells of the canonical v3 run with no row in this limit's counts: must have 0 molecules there, so NA
    d1 = d[(d["T"] == "T1") & d["set"].isin(["leuk", "neg", "amb"])]
    gone = d1[~d1["bc"].isin(set(x["bc"]))]
    assert (gone["n"] == 0).all(), (m, int((gone["n"] > 0).sum()))
    extra = gone["set"].map({"leuk": "tum", "neg": "neg", "amb": "amb"}).value_counts()
    c_ub = cpu(int(t.n_neg_mut), int(t.n_neg_umis))
    p_ub = min(1.0, float(t.P_s) + c_ub)
    _, g_ub = G.call(x["MUT"].values.astype(int), x["WT"].values.astype(int), np.full(len(x), p_ub), 1)
    x["g_v3"] = x["genotype"].fillna("NA")
    x["g_ub"] = pd.Series(g_ub, index=x.index).fillna("NA")
    for ver, col in (("v3", "g_v3"), ("v3-ub", "g_ub")):
        for cp in ("tum", "neg", "amb"):
            vc = x.loc[x["comp"] == cp, col].value_counts()
            rows.append(dict(mapq=m, version=ver, comp=cp, MUT=int(vc.get("MUT", 0)), WT=int(vc.get("WT", 0)),
                             NA=int(vc.get("NA", 0)) + int(extra.get(cp, 0)), absent_zero_rows=int(extra.get(cp, 0)), P_s=float(t.P_s), n_neg_umis=int(t.n_neg_umis),
                             n_neg_mut=int(t.n_neg_mut), c=float(t.c_s), c_ub=c_ub,
                             P_null=float(t.P_null) if ver == "v3" else p_ub))
res = pd.DataFrame(rows)
for ver, r in ref.items():
    got = res[(res.mapq == 20) & (res.version == ver) & (res.comp == "tum")].iloc[0]
    assert (got.MUT, got.WT) == (r["MUT"], r["WT"]), (ver, got.MUT, got.WT, r)
    assert got.MUT + got.WT + got.NA == sum(r.values()), (ver, got.MUT + got.WT + got.NA, sum(r.values()))
res.insert(0, "target", "T1")
res.insert(0, "sample", "PALM11E")
res.to_csv(OUT, sep="\t", index=False)
print(res.to_string(index=False))
print("checks: MAPQ 20 reproduces report (A) T1 for v3 and v3-ub (tumour MUT, WT, total)")
