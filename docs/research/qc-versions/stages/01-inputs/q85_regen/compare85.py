#!/usr/bin/env python3
"""Ticket 85 gate: regenerated vs canonical coverage per sample (aggregate only, T1..Tn, no barcodes).
usage: compare85.py <regen out dir> <canonical out dir> SAMPLE...
Gate (pre-registered): pooled over well-covered targets, regen neg_covered >= canonical and
regen leuk_covered >= canonical."""
import sys
import pandas as pd

EXCLUDE = {"PALM08_E": {"T8", "T9", "T10", "T11"}, "PALM11_E": {"T2"}, "PALM21_E": {"T6"}}
rd, cd, samples = sys.argv[1], sys.argv[2], sys.argv[3:]
summary = []
for s in samples:
    r = pd.read_csv(f"{rd}/raw_{s}.tsv", sep="\t").set_index("target")
    c = pd.read_csv(f"{cd}/raw_{s}.tsv", sep="\t").set_index("target")
    t = pd.DataFrame({"neg_canon": c["neg_covered"], "neg_regen": r["neg_covered"],
                      "tum_canon": c["leuk_covered"], "tum_regen": r["leuk_covered"],
                      "umis_neg_canon": c["neg_umis"], "umis_neg_regen": r["neg_umis"],
                      "umis_tum_canon": c["leuk_umis"], "umis_tum_regen": r["leuk_umis"]})
    t["well_covered"] = [x not in EXCLUDE.get(s, set()) for x in t.index]
    print(f"## {s} (neg in QC {int(r['neg_qc'].iloc[0])}, Leukemic in QC {int(r['leuk_qc'].iloc[0])})")
    print(t.to_string())
    w = t[t["well_covered"]].sum(numeric_only=True)
    a = t.sum(numeric_only=True)
    ok = w["neg_regen"] >= w["neg_canon"] and w["tum_regen"] >= w["tum_canon"]
    summary.append((s, int(w.neg_canon), int(w.neg_regen), int(w.tum_canon), int(w.tum_regen),
                    int(a.neg_canon), int(a.neg_regen), int(a.tum_canon), int(a.tum_regen),
                    "regenerated" if ok else "canonical"))
    print()
cols = ["sample", "neg_canon_wc", "neg_regen_wc", "tum_canon_wc", "tum_regen_wc",
        "neg_canon_all", "neg_regen_all", "tum_canon_all", "tum_regen_all", "gate"]
print(pd.DataFrame(summary, columns=cols).to_string(index=False))
