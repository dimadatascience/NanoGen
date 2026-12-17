"""Is v1 grouping deterministic on a fixed BAM? (ticket #110; catalogue section 1, UMI-layer delta_noise)

Compares two dumps of the same patient that differ only in PYTHONHASHSEED for umi_tools
group: per-record BX, v1 unit size, v1 class, and per cell x target v1 WT / MUT / MIS
counts; v2 must be identical. Aggregate output only.
"""
import argparse
import json

import pandas as pd

K = ["cell", "T", "qname_hash", "flag", "ref_start"]


def counts(D):
    v = D[D.v1_in & D.v1_class.isin(["WT", "MUT", "MIS"])].drop_duplicates(["cell", "T", "v1_unit"])
    return v.groupby(["cell", "T", "v1_class"]).size().unstack(fill_value=0).reindex(
        columns=["WT", "MUT", "MIS"], fill_value=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--out", required=True)
    x = ap.parse_args()
    A, B = pd.read_parquet(x.a), pd.read_parquet(x.b)
    cols = ["bx", "v1_unit_n", "v1_class", "v2_cluster", "v2_class"]
    j = A[K + cols].merge(B[K + cols], on=K, how="outer", suffixes=("_a", "_b"), indicator=True)
    both = j[j._merge == "both"]
    res = {"rows_a": len(A), "rows_b": len(B), "rows_only_one": int((j._merge != "both").sum())}
    for c in cols:
        res[f"{c}_differ"] = int((both[c + "_a"].fillna(-9).astype(str) != both[c + "_b"].fillna(-9).astype(str)).sum())
    ca, cb = counts(A), counts(B)
    m = ca.join(cb, how="outer", lsuffix="_a", rsuffix="_b").fillna(0)
    diff = (m[["WT_a", "MUT_a", "MIS_a"]].values != m[["WT_b", "MUT_b", "MIS_b"]].values).any(axis=1)
    res["v1_covered_rows"] = len(m)
    res["v1_count_differ_rows"] = int(diff.sum())
    res["v1_count_differ_by_T"] = m[diff].reset_index()["T"].value_counts().sort_index().to_dict()
    with open(x.out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
