"""Validate the MAPQ-20 arm of #165 against the q79 genotype-v3 run (same grouping and counts code).

Per cell x target: WT, MUT, OTH must be identical for every processed cell; q79 rows of cells
outside the superset must be all zero. Full runs (no mock) also compare the pooled target columns
v2 and v3 share (N, w, q_hat, P_s, diagnostics). Aggregate output only.
usage: check165.py <out dir> <tag> <sample>
"""
import json
import sys

import numpy as np
import pandas as pd

W = "/beegfs/scratch/ieo6129/scmseq"
out, tag, S = sys.argv[1:4]
mock = tag != S
d2 = pd.read_csv(f"{out}/{tag}/{S}_m20.csv")
d3 = pd.read_csv(f"{W}/q79_full/runs/v3_{S}/results/{S}/{S}.csv")
k = ["cell", "target_id"]
assert not d2.duplicated(k).any() and not d3.duplicated(k).any()
j = d3.merge(d2, on=k, how="left", suffixes=("_v3", "_v2"), indicator=True)
res = dict(sample=S, tag=tag, rows_v2=len(d2), rows_v3=len(d3),
           rows_v2_not_in_v3=int(len(d2.merge(d3[k], on=k, how="left", indicator=True).query("_merge=='left_only'"))))
both = j[j["_merge"] == "both"]
res["rows_matched"] = len(both)
res["count_mismatch"] = int(sum(((both[f"{c}_v3"] != both[f"{c}_v2"]).sum() for c in ("WT", "MUT", "OTH"))))
only3 = j[j["_merge"] == "left_only"]
if not mock:
    res["v3_rows_outside_superset"] = len(only3)
    res["v3_rows_outside_superset_nonzero"] = int((only3[["WT_v3", "MUT_v3", "OTH_v3"]].sum(axis=1) > 0).sum())
    t2 = pd.read_csv(f"{out}/{tag}/{S}_m20_targets.csv").set_index("target_id")
    t3 = pd.read_csv(f"{W}/q79_full/runs/v3_{S}/results/{S}/{S}_targets.csv").set_index("target_id")
    cols = ["N", "w", "q_hat", "P_s", "wt_reads", "wt_altlike_reads", "mixed_discarded", "subnmin_umis", "subnmin_reads"]
    a, b = t2.loc[t3.index, cols], t3[cols]
    res["target_col_mismatch"] = int((~np.isclose(a.astype(float), b.astype(float), equal_nan=True)).sum())
    res["targets"] = len(t3)
summ = json.load(open(f"{out}/{tag}/summary.json"))
res["emulation_check"] = summ["emulation_check"]
res["ok"] = (res["count_mismatch"] == 0 and res["rows_v2_not_in_v3"] == 0
             and (mock or (res["v3_rows_outside_superset_nonzero"] == 0 and res["target_col_mismatch"] == 0)))
print(json.dumps(res))
with open(f"{out}/{tag}/check_m20.json", "w") as f:
    json.dump(res, f, indent=1)
