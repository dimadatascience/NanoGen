"""HPC data access for #170. Reads the v3 run through common89.load (q89_score/code on PYTHONPATH), the
aggregated_ct labels from q96_pheno, WES from q95_wes and the rho referent from q113. Per-cell tables are
written only under the private folder (mode 750). Nothing here prints barcodes or gene symbols."""
import hashlib
import os

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

import cf_const as K
import cf_lib as L

BASE = os.environ.get("GP_BASE", "/beegfs/scratch/ieo6129/scmseq")
Q = f"{BASE}/qgp_nonclonal/cf"
OUT, PRIV = f"{Q}/out", f"{Q}/private"


def cells(S):
    """Covered rows (n >= 1) of tumour (set leuk) and negative-control cells, with aggregated_ct state.
    Columns: bc, T, m, n, set, state."""
    import common89 as C
    d, tg, neg, meta = C.load(S)
    ph = pd.read_csv(f"{BASE}/q96_pheno/out/{S}_pheno.tsv", sep="\t", dtype=str)
    st = dict(zip(ph["cell16"], ph["aggregated_ct"]))
    d = d[(d["n"] >= 1) & d["set"].isin(["leuk", "neg"])].copy()
    d["state"] = d["bc"].map(st).fillna("")
    d["m"] = d["MUT"].astype(int)
    return d[["bc", "T", "m", "n", "set", "state"]].reset_index(drop=True), tg


def state_counts(c, T):
    t = c[(c["T"] == T) & (c["set"] == "leuk")]
    return {s: int((t["state"] == s).sum()) for s in K.STATES}


def qualifying(counts):
    return [s for s in K.STATES if counts[s] >= K.MIN_STATE_CELLS]


def target_tab(c, T, states, neg_mask=None):
    """Tab for target T: tumour cells in `states` (index = position in the list) plus negatives.
    neg_mask: optional boolean over this target's negative rows (held-out split)."""
    t = c[(c["T"] == T) & (c["set"] == "leuk") & c["state"].isin(states)]
    ng = c[(c["T"] == T) & (c["set"] == "neg")]
    if neg_mask is not None:
        ng = ng[neg_mask]
    si = t["state"].map({s: i for i, s in enumerate(states)}).values
    return L.Tab(m=np.r_[t["m"].values, ng["m"].values], n=np.r_[t["n"].values, ng["n"].values],
                 s=np.r_[si, np.full(len(ng), L.NEG)])


def wes(S):
    w = pd.read_csv(f"{BASE}/q95_wes/out/{S}_wes.tsv", sep="\t", dtype={"clonal_frozen": str})
    w["clonal_frozen"] = w["clonal_frozen"].str.upper() == "TRUE"
    return w.set_index("target_id")


def ccf_interval(r):
    """(ccf, lo, hi, source). The WES table's interval where present (PALM07E), else a 95 % Clopper-Pearson
    interval on the WES VAF scaled by ccf / vaf (the 'binomial' source of #113 C7)."""
    ccf = pd.to_numeric(r.get("copy_aware_ccf"), errors="coerce")
    if pd.isna(ccf):
        return np.nan, np.nan, np.nan, "none"
    lo, hi = pd.to_numeric(r.get("ccf_lo"), errors="coerce"), pd.to_numeric(r.get("ccf_hi"), errors="coerce")
    if pd.notna(lo) and pd.notna(hi):
        return float(ccf), float(lo), float(hi), "wes_interval"
    alt, ref = pd.to_numeric(r.get("t_alt_count"), errors="coerce"), pd.to_numeric(r.get("t_ref_count"), errors="coerce")
    vaf = pd.to_numeric(r.get("vaf"), errors="coerce")
    if pd.isna(alt) or pd.isna(ref) or pd.isna(vaf) or vaf <= 0:
        return float(ccf), np.nan, np.nan, "point_only"
    n = alt + ref
    vlo = beta_dist.ppf(0.025, alt, n - alt + 1) if alt > 0 else 0.0
    vhi = beta_dist.ppf(0.975, alt + 1, n - alt) if alt < n else 1.0
    return float(ccf), float(ccf * vlo / vaf), float(ccf * vhi / vaf), "binomial_vaf"


def rho_table():
    """rho per patient, held out by patient: median (and IQR) of the q113 C7 v3 rho over the #114 SNV
    referent targets of the other patients."""
    ref = pd.read_csv(f"{BASE}/q113_callqc/out/full/collect/kmin_alpha_referent.tsv", sep="\t").set_index("vc")
    c7 = pd.read_csv(f"{BASE}/q113_callqc/out/full/collect/c7_table.tsv", sep="\t")
    c7 = c7[c7["count_set"] == "v3"]
    tg = [t.split(":") for t in ref.loc["SNV", "targets"].split(",")]
    vals = pd.DataFrame([dict(sample=s, T=t, rho=float(c7[(c7["sample"] == s) & (c7["target"] == t)]["rho"].iloc[0]))
                         for s, t in tg])
    rows = []
    for S in K.PATIENTS:
        v = vals.loc[vals["sample"] != S, "rho"]
        rows.append(dict(sample=S, n_ref=len(v), held_out=",".join(sorted(set(vals.loc[vals["sample"] == S, "T"]))),
                         rho=float(v.median()), rho_q25=float(v.quantile(0.25)), rho_q75=float(v.quantile(0.75))))
    return pd.DataFrame(rows).set_index("sample"), vals


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()
