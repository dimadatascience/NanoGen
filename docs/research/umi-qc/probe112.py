#!/usr/bin/env python3
"""Ticket #112: size probe. Per patient, the number of representatives (v1 units, v2 clusters) and distinct raw UBs
per cell x target, and per target, so the cross-cell null can be sized. Aggregates only."""
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.dataset as ds

D = "/beegfs/scratch/ieo6129/scmseq/q110_readdump/out"
for S in sys.argv[1:]:
    t0 = time.time()
    d = ds.dataset(f"{D}/{S}/reads.parquet").to_table(
        columns=["cell", "T", "compartment", "ub", "bx", "v1_in", "v1_unit", "v2_in", "v2_cluster", "v2_seed_ub"]).to_pandas()
    d = d[d["compartment"].isin(["tumour", "negative-control", "ambiguous"])]
    out = {"S": S, "rows": len(d), "load_s": round(time.time() - t0), "mem_gb": round(d.memory_usage(deep=True).sum() / 1e9, 2)}
    v1 = d[d["v1_in"]].drop_duplicates(["cell", "T", "v1_unit"])
    v2 = d[d["v2_in"]].drop_duplicates(["cell", "T", "v2_cluster"])
    ubs = d[d["ub"].notna()].drop_duplicates(["cell", "T", "ub"])
    for nm, x in (("v1", v1), ("v2", v2), ("ub", ubs)):
        n = x.groupby(["cell", "T"]).size()
        out[f"{nm}_groups"] = len(n)
        out[f"{nm}_sum_n"] = int(n.sum())
        out[f"{nm}_sum_n2"] = int((n.astype(np.int64) ** 2).sum())
        out[f"{nm}_p50_p99_max"] = [int(n.quantile(.5)), int(n.quantile(.99)), int(n.max())]
        out[f"{nm}_groups_ge5"] = int((n >= 5).sum())
        pert = x.groupby("T").size()
        out[f"{nm}_max_per_target"] = int(pert.max())
        key = {"v1": "bx", "v2": "v2_seed_ub", "ub": "ub"}[nm]
        out[f"{nm}_max_distinct_per_target"] = int(x.groupby("T")[key].nunique().max())
    print(out, flush=True)
