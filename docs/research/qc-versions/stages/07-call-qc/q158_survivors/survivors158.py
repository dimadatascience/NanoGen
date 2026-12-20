#!/usr/bin/env python3
"""Ticket 158 (map 106): het-exclusion survivors of the replaced WT clause.

Input set (D5): calls with genotype WT and m >= 1 at clonal targets, v3 (q79) and v3-ub (q94),
loaded with the ticket-113 loader (callqc113.load: common89 QC cells, q116 class key, v3-ub re-call
asserted against the frozen q94 totals). Compartments: tumour (headline) and negative-control (support).

Test (docs/versions.md section 17, spec fixed on ticket 149): a D5 call stays WT iff
    p >= 0.9,  k >= k_min = 3,  P(X <= m) <= alpha = 0.10,  X ~ Bin(m + k, a_ref);
otherwise it becomes NA. p = P(Y >= m), Y ~ Bin(m + k, P_null) of the version (v3: P_null, v3-ub: P_null_ub),
recomputed here. a_ref: SNV 0.347; indel both 0.102 and 0.347. Reported only: no threshold.

Usage: survivors158.py one <outdir> <SAMPLE>   (dry run, no denominator assertion)
       survivors158.py all <outdir>            (8 patients, asserts D5 == q113 kmin_D5.tsv and 148/171, 1/7)
Outputs carry no barcodes: rows.tsv (sample, comp, vc, T, ver, m, k, P_null, p, tails), survivors.tsv,
mk.tsv, summary.md.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import binom

Q113 = "/beegfs/scratch/ieo6129/scmseq/q113_callqc"
sys.path.insert(0, f"{Q113}/code")
import callqc113 as Q  # noqa: E402
import score_lib as L  # noqa: E402

PATIENTS = ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E", "AML4", "AML5", "sAML1"]
VERS = {"v3": "v3", "ub": "v3-ub"}
COMPS = ["tum", "neg"]
P_MIN, K_MIN, ALPHA = 0.9, 3, 0.10
A_REF = {"SNV": [0.347], "indel": [0.102, 0.347]}
DENOM = {("v3", "SNV"): 148, ("ub", "SNV"): 171, ("v3", "indel"): 1, ("ub", "indel"): 7}  # tumour, from 149/114


def d5_rows(S):
    F, _, _, _ = Q.load(S)
    F = F[F["clonal"] & F["comp"].isin(COMPS)]
    out = []
    for v in VERS:
        m, k = F[f"m_{v}"].values, F[f"k_{v}"].values
        pn, g = F[f"Pn_{v}"].values.astype(float), F[f"g_{v}"].values
        sel = (g == "WT") & (m >= 1)
        p, calls = L.call(m[sel], k[sel], pn[sel], 1)
        assert (pd.Series(calls).fillna("NA").values == "WT").all(), f"{S} {v}: D5 row not re-called WT"
        out.append(pd.DataFrame(dict(sample=S, comp=F["comp"].values[sel], vc=F["vc"].values[sel],
                                     T=F["T"].values[sel], ver=v, m=m[sel], k=k[sel], P_null=pn[sel], p=p)))
    return pd.concat(out, ignore_index=True)


def test(R):
    """One row per D5 call x a_ref it is tested at, with each condition and the survivor flag."""
    parts = []
    for vc, arefs in A_REF.items():
        for a in arefs:
            X = R[R["vc"] == vc].copy()
            X["a_ref"] = a
            X["tail"] = binom.cdf(X["m"], X["m"] + X["k"], a)
            X["ok_p"], X["ok_k"], X["ok_tail"] = X["p"] >= P_MIN, X["k"] >= K_MIN, X["tail"] <= ALPHA
            X["survives"] = X["ok_p"] & X["ok_k"] & X["ok_tail"]
            fails = ("p", "k", "tail")
            X["fails"] = ["_".join(f for f, ok in zip(fails, r) if not ok) or "-"
                          for r in X[["ok_p", "ok_k", "ok_tail"]].itertuples(index=False)]
            parts.append(X)
    return pd.concat(parts, ignore_index=True)


def tabulate(T, by):
    g = T.groupby(by, sort=True)
    s = g.agg(d5=("survives", "size"), survivors=("survives", "sum"),
              fail_p=("ok_p", lambda x: int((~x).sum())), fail_k=("ok_k", lambda x: int((~x).sum())),
              fail_tail=("ok_tail", lambda x: int((~x).sum())))
    pat = T.pivot_table(index=by, columns="fails", values="m", aggfunc="size", fill_value=0)
    pat.columns = ["pass" if c == "-" else (f"only_{c}" if c in ("p", "k", "tail") else f"both_{c}")
                   for c in pat.columns]
    s = s.join(pat.drop(columns=["pass"], errors="ignore")).fillna(0)
    s["survivor_frac"] = s["survivors"] / s["d5"]
    return s.reset_index()


def check_q113(R):
    """D5 counts per sample x comp x vc x ver must equal q113's per-patient metrics.tsv (clonal, ALL targets).
    The collected kmin_D5.tsv keeps the tumour compartment only, so the per-patient files are the reference."""
    ref = pd.concat([pd.read_csv(f"{Q113}/out/full/{S}/metrics.tsv", sep="\t", low_memory=False) for S in PATIENTS])
    ref = ref[(ref["metric"] == "D5") & (ref["cl"] == "clonal") & (ref["target"] == "ALL") & ref["ver"].isin(VERS)
              & ref["comp"].isin(COMPS) & ref["vc"].isin(A_REF)]
    got = R.groupby(["sample", "comp", "vc", "ver"]).size()
    exp = ref.set_index(["sample", "comp", "vc", "ver"])["est"].astype(int)
    exp = exp[exp > 0]
    assert got.sort_index().equals(exp.sort_index()), pd.concat([got, exp], axis=1, keys=["got", "q113"])
    for (v, vc), n in DENOM.items():
        k = int(((R["comp"] == "tum") & (R["ver"] == v) & (R["vc"] == vc)).sum())
        assert k == n, f"tumour D5 {v} {vc}: {k} != {n}"
    return int(len(exp))


def summary(S, out):
    agg = S[S["sample"] == "ALL"]
    lines = ["# Het-exclusion survivors of the replaced WT clause (ticket 158, map 106)", "",
             f"Test: p >= {P_MIN}, k >= {K_MIN}, P(X <= m) <= {ALPHA}, X ~ Bin(m + k, a_ref). "
             "Input: D5 (WT, m >= 1) at clonal targets. Reported only.", "",
             "| comp | class | a_ref | version | D5 | survivors | fail p | fail k | fail tail | only k | only tail | k+tail |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in agg.sort_values(["comp", "vc", "a_ref", "ver"], ascending=[False, True, True, True]).itertuples():
        lines.append(f"| {r.comp} | {r.vc} | {r.a_ref} | {VERS[r.ver]} | {r.d5} | {r.survivors} | {r.fail_p} | "
                     f"{r.fail_k} | {r.fail_tail} | {int(getattr(r, 'only_k', 0))} | {int(getattr(r, 'only_tail', 0))} | "
                     f"{int(getattr(r, 'both_k_tail', 0))} |")
    open(f"{out}/summary.md", "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


def main():
    mode, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    pats = [sys.argv[3]] if mode == "one" else PATIENTS
    R = pd.concat([d5_rows(S) for S in pats], ignore_index=True)
    meta = dict(mode=mode, patients=pats, P_MIN=P_MIN, K_MIN=K_MIN, ALPHA=ALPHA, A_REF=A_REF,
                min_p=float(R["p"].min()) if len(R) else None)
    if mode == "all":
        meta["q113_cells_matched"] = check_q113(R)
    T = test(R)
    by = ["comp", "vc", "a_ref", "ver"]
    S = pd.concat([tabulate(T, ["sample"] + by),
                   tabulate(T, by).assign(sample="ALL")], ignore_index=True)
    R.to_csv(f"{out}/rows.tsv", sep="\t", index=False)
    S.to_csv(f"{out}/survivors.tsv", sep="\t", index=False)
    T.groupby(by + ["m", "k", "survives"]).size().rename("n").reset_index().to_csv(f"{out}/mk.tsv", sep="\t", index=False)
    json.dump(meta, open(f"{out}/meta.json", "w"), indent=1)
    print(json.dumps(meta))
    summary(S, out)


if __name__ == "__main__":
    main()
