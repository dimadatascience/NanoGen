"""Wayfinder ticket 79 (map 72): implementation check and aggregate stats of the full runs.

Usage: python3 check79.py <run root> <SAMPLE> [<arm> ...]   (arms default: v3 proto)

For each arm's <run root>/<arm>_<S>/results/<S>/<S>.csv:
  1. re-call: call() imported from genotype-v3 @ 61d8809 (bin/long_reads/genotyping.py) on the run's own
     MUT, WT and P_null columns must reproduce its genotype column exactly;
  2. independent P_null: c_s recomputed from the run's counts over the negatives CSV (rows with
     sample == S, as v3 reads it) and P_null = min(1, P_s + c_s) must match the columns, and re-calling
     with it must reproduce genotype.
Prints aggregate numbers only (no barcodes): rows_s, cells, QC overlap, per-target coverage by
compartment, call totals, and v3 vs proto call differences at SNV and indel targets.
"""
import csv
import os
import sys

import numpy as np
import pandas as pd

W = "/beegfs/scratch/ieo6129/scmseq"
sys.path.insert(0, f"{W}/q65_probe/code/NanoGen-v3/bin/long_reads")
from genotyping import call, read_negative_cells, target_id  # noqa: E402  (v3 @ 61d8809, md5-checked)

LABELS = {
    "PALM07_E": f"{W}/q88_lib2/derived/PALM07_E_lib2_ct.csv",
    **{s: f"{W}/q74_intake/out/annot_{s}.csv" for s in ["PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E"]},
    **{s: f"{W}/q84_restart/derived/{s}_ct.csv" for s in ["AML4", "AML5", "sAML1"]},
}


def read_labels(path):
    with open(path) as fh:
        rows = list(csv.reader(fh))
    if len(rows[0][0]) == 16 and set(rows[0][0]) <= set("ACGT"):
        return {r[0]: r[1] for r in rows}
    head = rows[0]
    ci, ki = head.index("cell16"), head.index("ct")
    return {r[ci]: r[ki] for r in rows[1:]}


def inputs(sample):
    df = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t")
    return df.set_index("sample").loc[sample]


def target_key(bed):
    key = {}
    for i, line in enumerate(l for l in open(bed) if l.strip()):
        f = line.rstrip("\r\n").split("\t")
        key[target_id(f[0], int(f[1]), f[3], f[4])] = f"T{i + 1}"
    return key


def same(a, b):
    a = pd.Series(a, dtype=object).where(pd.notna(a), "NA").astype(str).values
    b = pd.Series(b, dtype=object).where(pd.notna(b), "NA").astype(str).values
    return int((a != b).sum())


def check(path, sample, negs):
    t = pd.read_csv(path)
    mut, wt = t["MUT"].values.astype(int), t["WT"].values.astype(int)
    _, calls = call(mut, wt, t["P_null"].values, 1)
    d1 = same(calls, t["genotype"].values)
    neg = t[t["cell"].isin(negs)]
    agg = neg.groupby("target_id")[["MUT", "WT"]].sum()
    n = agg["MUT"] + agg["WT"]
    cs = (agg["MUT"] / n.where(n > 0)).fillna(0.0)
    c_s = t["target_id"].map(cs).fillna(0.0).values
    p_null = np.clip(t["P_s"].values + c_s, None, 1.0)
    dc = float(np.max(np.abs(c_s - t["c_s"].values))) if len(t) else 0.0
    dp = float(np.max(np.abs(p_null - t["P_null"].values))) if len(t) else 0.0
    _, calls2 = call(mut, wt, p_null, 1)
    d2 = same(calls2, t["genotype"].values)
    ok = d1 == 0 and d2 == 0 and dc < 1e-12 and dp < 1e-12
    print(f"implementation check: recall_diff={d1} indep_recall_diff={d2} max|dc_s|={dc:.2e} "
          f"max|dP_null|={dp:.2e} -> {'PASS' if ok else 'FAIL'}")
    return t, ok


def main():
    root, sample = sys.argv[1], sys.argv[2]
    arms = sys.argv[3:] or ["v3", "proto"]
    inp = inputs(sample)
    key = target_key(inp["bed"])
    negs = read_negative_cells(inp["negatives"], sample)
    qc = set(l.strip() for l in open(inp["qc"]) if l.strip())
    lab = read_labels(LABELS[sample])
    print(f"=== {sample}: BED targets {len(key)}, QC cells {len(qc)}, negatives {len(negs)} "
          f"(not in QC {len(negs - qc)}), labelled Leukemic {sum(v == 'Leukemic' for v in lab.values())}")
    tabs, all_ok = {}, True
    for arm in arms:
        print(f"--- {arm}")
        suffix = os.environ.get("RUN_SUFFIX", "")
        t, ok = check(f"{root}/{arm}_{sample}{suffix}/results/{sample}/{sample}.csv", sample, negs)
        all_ok &= ok
        t["T"] = t["target_id"].map(key)
        if t["T"].isna().any():
            print(f"WARNING: {t['T'].isna().sum()} rows with a target outside the BED key")
        cells = set(t["cell"])
        print(f"rows_s={len(t)} cells={len(cells)} QC_cells_in_output={len(cells & qc)} of {len(qc)} "
              f"non_QC_cells_in_output={len(cells - qc)} targets_in_output={t['T'].nunique()} of {len(key)}")
        g = t["genotype"].fillna("undet")
        print("calls:", dict(g.value_counts()))
        tq = t[t["cell"].isin(qc)].copy()
        tq["cov"] = (tq["WT"] + tq["MUT"]) > 0
        tq["comp"] = np.where(tq["cell"].isin(negs), "Neg",
                              tq["cell"].map(lab).map({"Leukemic": "Leuk", "Ambiguous": "Amb"}).fillna("other"))
        rows = []
        for T, s in tq.groupby("T", sort=False):
            r = {"T": T, "type": s["type"].iloc[0], "rows": len(s)}
            for c in ["Neg", "Leuk", "Amb"]:
                sc = s[(s["comp"] == c) & s["cov"]]
                r[f"{c}_cov"] = len(sc)
                r[f"{c}_umis"] = int((sc["WT"] + sc["MUT"]).sum())
                r[f"{c}_MUT"] = int((sc["genotype"] == "MUT").sum())
            r["c_s"] = round(float(s["c_s"].iloc[0]), 5)
            r["P_s"] = float(f"{s['P_s'].iloc[0]:.3g}")
            r["MUT_all"] = int((s["genotype"] == "MUT").sum())
            rows.append(r)
        out = pd.DataFrame(rows)
        out["k"] = out["T"].str[1:].astype(int)
        print(out.sort_values("k").drop(columns="k").to_string(index=False))
        tabs[arm] = t
    if {"v3", "proto"} <= set(tabs):
        a = tabs["v3"].set_index(["cell", "target_id"])
        b = tabs["proto"].set_index(["cell", "target_id"])
        common = a.index.intersection(b.index)
        print(f"--- v3 vs proto: rows v3 {len(a)} proto {len(b)} common {len(common)}")
        ga = a.loc[common, "genotype"].fillna("undet")
        gb = b.loc[common, "genotype"].fillna("undet")
        typ = a.loc[common, "type"]
        for ty in ["SNV", "INDEL"]:
            m = typ == ty
            print(f"{ty}: rows {int(m.sum())}, call differences {int((ga[m] != gb[m]).sum())}, "
                  f"count differences {int(((a.loc[common, ['WT', 'MUT']] != b.loc[common, ['WT', 'MUT']]).any(axis=1) & m).sum())}")
        dm = pd.DataFrame({"T": common.get_level_values(1).map(key), "type": typ.values,
                           "v3": (ga == "MUT").values, "proto": (gb == "MUT").values})
        per = dm[dm["type"] == "INDEL"].groupby("T")[["v3", "proto"]].sum()
        if len(per):
            print("indel targets, MUT calls v3 / proto (all cells):")
            print(per.to_string())
    print(f"=== {sample} implementation check overall: {'PASS' if all_ok else 'FAIL'}")


if __name__ == "__main__":
    main()
