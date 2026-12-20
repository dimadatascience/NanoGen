"""Validate the read-level dump (ticket #110) against the real pipeline outputs.

v2: per cell x target, the number of distinct v2 clusters labelled WT / MUT / OTH in the
    dump must equal the genotype-v3 run's WT / MUT / OTH (q79, same canonical BAM). v2
    grouping is deterministic, so the bar is exact identity.
v1: per cell x target, distinct v1 units (n >= min_reads) labelled WT / MUT / MIS must
    match main's run (q109). main is not deterministic run to run on a fixed BAM (#109:
    979 count-differing rows between two PALM14E runs), so the agreement is reported next
    to the run-pair agreement on the same cells (PALM14E rep2), not against zero.
Writes aggregate tables only (targets as T1..Tn) to <out>.
"""
import argparse
import json
import os
import sys

import pandas as pd


def bed_keys(bed):
    out = []
    for line in open(bed):
        f = line.rstrip("\r\n").split("\t")
        if len(f) < 5 or not f[0] or f[0].startswith(("#", "track")):
            continue
        out.append((f[0], int(f[1]), int(f[2]), f[3], f[4]))
    return out


def compare(a, b, cols, tag):
    """a, b: (cell, T)-indexed count tables; rows covered in either; identity per T."""
    j = a.join(b, how="outer", lsuffix="_a", rsuffix="_b").fillna(0)
    ca, cb = [c + "_a" for c in cols], [c + "_b" for c in cols]
    cov = (j[ca].sum(axis=1) > 0) | (j[cb].sum(axis=1) > 0)
    j = j[cov]
    same = (j[ca].values == j[cb].values).all(axis=1)
    rows = []
    for T, s in j.assign(same=same).groupby(level="T"):
        rows.append({"check": tag, "T": T, "covered_rows": len(s), "identical": int(s.same.sum()),
                     **{f"{c}_a": int(s[c + "_a"].sum()) for c in cols},
                     **{f"{c}_b": int(s[c + "_b"].sum()) for c in cols}})
    rows.append({"check": tag, "T": "all", "covered_rows": len(j), "identical": int(same.sum()),
                 **{f"{c}_a": int(j[c + "_a"].sum()) for c in cols},
                 **{f"{c}_b": int(j[c + "_b"].sum()) for c in cols}})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--dump", required=True, help="reads.parquet directory")
    ap.add_argument("--bed", required=True)
    ap.add_argument("--v3", required=True, help="q79 v3 <S>.csv")
    ap.add_argument("--main", nargs="+", required=True, help="q109 main <S>.csv (run 1 first, rep2 optional)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    keys = bed_keys(a.bed)
    t_by_id = {f"{c}:{s}:{r}>{x}": f"T{i + 1}" for i, (c, s, e, r, x) in enumerate(keys)}
    t_by_csa = {(c, s, x): f"T{i + 1}" for i, (c, s, e, r, x) in enumerate(keys)}

    D = pd.read_parquet(a.dump)
    cells = set(D.cell.unique())

    # dump re-aggregated
    v2 = D[D.v2_in & D.v2_class.isin(["WT", "MUT", "OTH"])].drop_duplicates(["cell", "T", "v2_cluster"])
    v2 = v2.groupby(["cell", "T", "v2_class"]).size().unstack(fill_value=0).reindex(
        columns=["WT", "MUT", "OTH"], fill_value=0)
    v1 = D[D.v1_in & D.v1_class.isin(["WT", "MUT", "MIS"])].drop_duplicates(["cell", "T", "v1_unit"])
    v1 = v1.groupby(["cell", "T", "v1_class"]).size().unstack(fill_value=0).reindex(
        columns=["WT", "MUT", "MIS"], fill_value=0)

    r3 = pd.read_csv(a.v3)
    r3["T"] = r3.target_id.map(t_by_id)
    r3 = r3[r3.cell.isin(cells)].set_index(["cell", "T"])[["WT", "MUT", "OTH"]]
    rows = compare(v2, r3, ["WT", "MUT", "OTH"], "v2 dump vs q79 v3 run")

    mains = []
    for p in a.main:
        m = pd.read_csv(p)
        m["T"] = [t_by_csa.get((c, s, x)) for c, s, x in zip(m.chr, m.start, m.alt)]
        mains.append(m[m.cell.isin(cells)].set_index(["cell", "T"])[["WT", "MUT", "MIS"]])
    rows += compare(v1, mains[0], ["WT", "MUT", "MIS"], "v1 dump vs q109 main run 1")
    if len(mains) > 1:
        rows += compare(v1, mains[1], ["WT", "MUT", "MIS"], "v1 dump vs q109 main rep2")
        rows += compare(mains[0], mains[1], ["WT", "MUT", "MIS"], "q109 main run 1 vs rep2 (noise floor)")
    pd.DataFrame(rows).to_csv(os.path.join(a.out, f"{a.sample}_validation.tsv"), sep="\t", index=False)

    # row counts and field health (aggregate)
    rec = D.drop_duplicates(["cell", "qname_hash", "flag", "ref_start"])
    summ = {"sample": a.sample, "rows": len(D), "records": len(rec), "cells": len(cells),
            "rows_by_T": D["T"].value_counts().sort_index().to_dict(),
            "rows_by_kind": D.kind.value_counts().to_dict(),
            "rows_v1_in": int(D.v1_in.sum()), "rows_v2_in": int(D.v2_in.sum()),
            "v1_units": int(D[D.v1_in].drop_duplicates(["cell", "v1_unit"]).shape[0]),
            "v1_units_below_min": int(D[D.v1_in & D.v1_below_min].drop_duplicates(["cell", "v1_unit"]).shape[0]),
            "v2_clusters": int(D[D.v2_in].drop_duplicates(["cell", "T", "v2_cluster"]).shape[0]),
            "v1_class_units": D[D.v1_in].drop_duplicates(["cell", "T", "v1_unit"]).v1_class.value_counts().to_dict(),
            "v2_class_clusters": D[D.v2_in].drop_duplicates(["cell", "T", "v2_cluster"]).v2_class.value_counts().to_dict(),
            "v2_mixed_discarded": int(D[D.v2_in & D.v2_mixed].drop_duplicates(["cell", "T", "v2_cluster"]).shape[0]),
            "usable_rows": int(D.usable.sum()),
            "strict_vs_tolerant_differ_rows": int((D.allele_tol.fillna("") != D.allele_strict.fillna("")).sum()),
            "compartment_cells": D.drop_duplicates("cell").compartment.value_counts().to_dict()}
    val = pd.DataFrame(rows)
    summ["validation_all"] = val[val["T"] == "all"][["check", "covered_rows", "identical"]].to_dict("records")
    with open(os.path.join(a.out, f"{a.sample}_summary.json"), "w") as f:
        json.dump(summ, f, indent=1, default=int)
    print(json.dumps(summ, default=int))
    print(val[val["T"] == "all"].to_string(index=False))


if __name__ == "__main__":
    main()
