#!/usr/bin/env python3
"""Ticket #113 (map #106): apply the frozen catalogue's rules (qc-catalogue.md @ f10195c, amendment 70a71bd) to the
per-patient outputs of callqc113.py: delta_noise from the PALM14E v1 run pair, evaluability minimums, alarms, the flag
rule, and the k_min decision-input tables D1-D5 (+ the frozen tolerance referent for a).

  collect113.py <outdir>   -> <outdir>/collect/*.tsv + summary.md (aggregate only, targets as T1..Tn)
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.special import betaln
from scipy.stats import beta as betad

W = "/beegfs/scratch/ieo6129/scmseq"
PATIENTS = ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E", "AML4", "AML5", "sAML1"]
C1U = ["PALM07_E", "PALM21_E", "AML4"]
DEEP = "PALM14_E"


def rd(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""])  # "NA" is a call label, not missing


def load(outdir):
    M = pd.concat([rd(f"{outdir}/{S}/metrics.tsv") for S in PATIENTS], ignore_index=True)
    K = pd.concat([rd(f"{outdir}/{S}/c7_fits.tsv") for S in PATIENTS
                   if os.path.getsize(f"{outdir}/{S}/c7_fits.tsv") > 1], ignore_index=True)  # no clonal target -> empty
    X = pd.concat([rd(f"{outdir}/{S}/c1_matrix.tsv") for S in PATIENTS], ignore_index=True)
    meta = {S: json.load(open(f"{outdir}/{S}/meta.json")) for S in PATIENTS}
    return M, K, X, meta


def sel(M, **kw):
    m = np.ones(len(M), bool)
    for k, v in kw.items():
        m &= (M[k].isin(v) if isinstance(v, (list, tuple, set)) else (M[k] == v)).values
    return M[m]


# ------------------------------------------------------------------------------------------ noise floor
def noise_table(M):
    """delta_noise: 97.5 % bound (largest |CI end|) of each quantity on the PALM14E v1 run pair, per compartment x class."""
    P = sel(M, sample=DEEP, target="ALL")
    rows = []
    for metric, arms, ver in (("C1", ["removal", "mut_wt", "mut_na"], "v1>v1b"),
                              ("C5", ["NA"], "v1b-v1"), ("C8", ["umis_per_covered", "frac_covered"], "v1b-v1"),
                              ("C7s", ["clone_frac"], "v1b-v1"), ("C11", ["allT"], "v1b-v1"), ("C12", ["allT"], "v1b-v1")):
        for _, r in sel(P, metric=metric, arm=arms, ver=ver, cl="all").iterrows():
            rows.append(dict(metric=metric, arm=r["arm"], comp=r["comp"], vc=r["vc"], est=r["est"], lo=r["lo"], hi=r["hi"],
                             delta_noise=float(np.nanmax(np.abs([r["lo"], r["hi"]])))))
    return pd.DataFrame(rows)


def dnoise(N, metric, arm, comp, vc):
    arm = {"MR": "allT"}.get(arm, arm)  # PALM14E has no MR target: the C11/C12 floor comes from all its targets
    for v in (vc, "all"):
        x = N[(N.metric == metric) & (N.arm == arm) & (N.comp == comp) & (N.vc == v)]
        if len(x) and np.isfinite(x["delta_noise"].iloc[0]):
            return float(x["delta_noise"].iloc[0])
    return np.nan


# ------------------------------------------------------------------------------------------------- CCF
def ccf_table():
    rows = []
    for S in PATIENTS:
        p = f"{W}/q95_wes/out/{S}_wes.tsv"
        if not os.path.exists(p):
            continue
        t = pd.read_csv(p, sep="\t")
        for _, r in t.iterrows():
            ccf = pd.to_numeric(r.get("copy_aware_ccf"), errors="coerce")
            sd = pd.to_numeric(r.get("ccf_std"), errors="coerce")
            a, rf = pd.to_numeric(r.get("t_alt_count"), errors="coerce"), pd.to_numeric(r.get("t_ref_count"), errors="coerce")
            vaf = pd.to_numeric(r.get("vaf"), errors="coerce")
            d = dict(sample=S, target=r["target_id"], ccf=ccf, ccf_std=sd)
            # primary: copy-aware CCF +- 1.96 PyClone CCF std; sensitivity: per-mutation binomial VAF CI scaled to CCF
            d["ccf_lo"], d["ccf_hi"] = ccf - 1.96 * sd, ccf + 1.96 * sd
            if np.isfinite(ccf) and np.isfinite(vaf) and vaf > 0 and np.isfinite(a) and np.isfinite(rf):
                a, rf = int(a), int(rf)
                f = ccf / vaf
                d["ccf_lo_binom"] = (betad.ppf(0.025, a, rf + 1) if a > 0 else 0.0) * f
                d["ccf_hi_binom"] = (betad.ppf(0.975, a + 1, rf) if rf > 0 else 1.0) * f
            d["ccf_ci_source"] = "pyclone_std" if np.isfinite(d["ccf_lo"]) else "binomial"
            if not np.isfinite(d["ccf_lo"]):  # no PyClone std for this target: fall back to the binomial CI
                d["ccf_lo"], d["ccf_hi"] = d.get("ccf_lo_binom", np.nan), d.get("ccf_hi_binom", np.nan)
            rows.append(d)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------- alarms
def alarms(M, K, N, CCF):
    A = []

    def add(r, tier, name, ev, ev_note, delta, fired, ref=None):
        A.append(dict(sample=r["sample"], metric=r["metric"], tier=tier, alarm=name, comp=r["comp"], vc=r["vc"],
                      cl=r["cl"], target=r["target"], ver=r["ver"], est=r["est"], lo=r["lo"], hi=r["hi"],
                      nat=r.get("nat", np.nan), evaluable=bool(ev), eval_basis=ev_note, delta=delta, reference=ref,
                      fired=(bool(fired) if ev else None)))

    T = sel(M, target="ALL")
    # C1 headline: tumour MUT->WT at clonal targets; selectivity
    for _, r in sel(T, metric="C1", arm="mut_wt", comp="tum", cl="clonal", vc=["SNV", "indel"], ver=["v1>v3", "v3>ub"]).iterrows():
        d = max(0.02, dnoise(N, "C1", "mut_wt", "tum", r["vc"])) if r["ver"].startswith("v1") else 0.02
        add(r, "headline", "C1 tumour MUT->WT", r["earlier_mut"] >= 100, f"earlier tumour MUT {r['earlier_mut']:.0f}",
            d, r["lo"] > d)
    for _, r in sel(T, metric="C1", arm="selectivity", cl="clonal", vc=["SNV", "indel"], ver=["v1>v3", "v3>ub"]).iterrows():
        ev = r["earlier_mut"] >= 100 and r["earlier_mut_neg"] >= 30
        add(r, "headline", "C1 selectivity", ev, f"tum {r['earlier_mut']:.0f} / neg {r['earlier_mut_neg']:.0f} MUT", 2.0,
            r["hi"] < 2)
    # C2
    for _, r in sel(T, metric="C2", arm=["mh_or", "mh_or_excl_phased"], ver=["v1>v3", "v3>ub"]).iterrows():
        ev = r["n_clonal_targets"] >= 2 and r["lost_calls"] >= 30
        add(r, "headline" if r["arm"] == "mh_or" else "sensitivity", "C2 cross-target OR", ev,
            f"{r['n_clonal_targets']:.0f} clonal targets, {r['lost_calls']:.0f} lost calls", 1.5, r["lo"] > 1.5)
    # C7 (per clonal target; a patient counts as fired when any of its evaluable targets fires) and C7s
    k = K.drop(columns=["ccf", "ccf_lo", "ccf_hi"], errors="ignore").merge(CCF, on=["sample", "target"], how="left")
    c7 = []
    for _, r in k.iterrows():
        hw = (r["ccf_hi"] - r["ccf_lo"]) / 2 if np.isfinite(r.get("ccf_hi", np.nan)) else np.nan
        hwb = (r["ccf_hi_binom"] - r["ccf_lo_binom"]) / 2 if np.isfinite(r.get("ccf_hi_binom", np.nan)) else np.nan
        ident = bool(r.get("identifiable")) if pd.notna(r.get("identifiable")) else False
        ev = np.isfinite(hw) and hw < 0.15 and r["covered"] >= 100 and ident
        ev_b = np.isfinite(hwb) and hwb < 0.15 and r["covered"] >= 100 and ident
        band = (r["ccf_lo"] - 0.15, r["ccf_hi"] + 0.15)
        fired = ev and (r["pi_hi"] < band[0] or r["pi_lo"] > band[1])
        c7.append(dict(sample=r["sample"], target=r["target"], count_set=r["count_set"], cls=r["cls"], vc=r["vc"],
                       covered=r["covered"], cells_n3=r["cells_n3"], eps=r["eps"], pi=r.get("pi"), pi_lo=r.get("pi_lo"),
                       pi_hi=r.get("pi_hi"), pi_prof_lo=r.get("pi_prof_lo"), pi_prof_hi=r.get("pi_prof_hi"),
                       identifiable=ident, pi_eps_neg=r.get("pi_eps_neg"), a=r.get("a"), a_lo=r.get("a_lo"),
                       a_hi=r.get("a_hi"), rho=r.get("rho"), ccf=r["ccf"], ccf_lo=r["ccf_lo"], ccf_hi=r["ccf_hi"],
                       ccf_halfwidth=hw, ccf_halfwidth_binom=hwb, ccf_ci_source=r.get("ccf_ci_source"), evaluable=ev, evaluable_binom_ccf=ev_b,
                       fired=(bool(fired) if ev else None), phased_unstable=r["phased_unstable"],
                       C3_v3=r.get("C3_v3"), C3_ub=r.get("C3_ub")))
        rr = dict(sample=r["sample"], metric="C7", comp="tum", vc=r["vc"], cl="clonal", target=r["target"],
                  ver=r["count_set"], est=r.get("pi"), lo=r.get("pi_lo"), hi=r.get("pi_hi"))
        add(rr, "headline", "C7 pi vs CCF", ev, f"cov {r['covered']:.0f}, CCF hw {hw:.3f}, identifiable {ident}", 0.15,
            fired, ref=f"[{band[0]:.3f}, {band[1]:.3f}]")
    c7 = pd.DataFrame(c7)
    for _, r in sel(M, metric="C7s", comp="tum", cl="clonal", ver=["v1", "v3", "ub"]).iterrows():
        if r["target"] == "ALL":
            continue
        cs = "v1" if r["ver"] == "v1" else "v3"
        q = c7[(c7["sample"] == r["sample"]) & (c7["target"] == r["target"]) & (c7["count_set"] == cs)]
        if not len(q):
            continue
        q = q.iloc[0]
        add(r, "supporting", "C7s call-based clone fraction vs CCF", q["evaluable"], "as C7", 0.0,
            r["lo"] > q["ccf_hi"], ref=f"CCF_hi {q['ccf_hi']:.3f}")
    # C4, C3 (per target)
    for _, r in sel(M, metric="C4").iterrows():
        add(r, "supporting", "C4 allele fraction", r["cells_n3"] >= 100, f"cells n>=3 {r['cells_n3']:.0f}", 0.0,
            r["hi"] < 0.25 or r["lo"] > 0.75, ref="[0.25, 0.75]")
    for _, r in sel(M, metric="C3", ver="v3-ub").iterrows():
        add(r, "supporting", "C3 v3 >= v3-ub sensitivity", r["covered"] >= 100, f"covered {r['covered']:.0f}", 0.0, r["hi"] < 0)
    # C10
    for _, r in sel(T, metric="C10", arm="class_ratio").iterrows():
        ev = all(r.get(f"neg_umis_{c}", 0) >= 200 and r.get(f"tum_mut_{c}", 0) >= 50 for c in ("LP", "MR"))
        add(r, "headline", "C10a class ratio", ev, "neg UMIs LP/MR {:.0f}/{:.0f}, tum MUT {:.0f}/{:.0f}".format(
            r["neg_umis_LP"], r["neg_umis_MR"], r["tum_mut_LP"], r["tum_mut_MR"]), 2.0, r["lo"] > 2)
    for _, r in sel(T, metric="C10", arm="removal_LP_minus_MR").iterrows():
        ev = all(r[f"neg_umis_{c}"] >= 200 and r[f"tum_mut_{c}"] >= 50 for c in ("LP", "MR"))
        add(r, "headline", "C10b removal LP-MR", ev, "neg UMIs LP/MR {:.0f}/{:.0f}, tum MUT {:.0f}/{:.0f}".format(
            r["neg_umis_LP"], r["neg_umis_MR"], r["tum_mut_LP"], r["tum_mut_MR"]), 0.05, r["lo"] > 0.05)
    # supporting comparisons (CI wholly on the reversed side; delta = delta_noise for comparisons with v1)
    for _, r in sel(T, metric="C5", arm="NA", ver="ub-v3").iterrows():
        add(r, "supporting", "C5 v3-ub NA >= v3 NA", r["pairs"] >= 500, f"pairs {r['pairs']:.0f}", 0.0, r["hi"] < 0)
    for _, r in sel(T, metric="C8", arm="umis_per_covered", ver="v3-v1").iterrows():
        d = dnoise(N, "C8", "umis_per_covered", r["comp"], r["vc"])
        add(r, "supporting", "C8 v3 UMIs/cell <= v1", True, "no minimum", d, r["lo"] > d)
    for _, r in sel(T, metric="C11", arm="MR", ver=["v3-v1", "ub-v3"]).iterrows():
        d = dnoise(N, "C11", "MR", "tum", r["vc"]) if "v1" in r["ver"] else 0.0
        add(r, "supporting", "C11 FDR order", r["neg_cov"] >= 200, f"neg covered {r['neg_cov']:.0f}", d, r["lo"] > d)
    for _, r in sel(T, metric="C12", arm=["MR", "allT"], ver=["v3-v1", "ub-v3"]).iterrows():
        d = dnoise(N, "C12", r["arm"], "neg", r["vc"]) if "v1" in r["ver"] else 0.0
        add(r, "supporting", f"C12 false-MUT order ({r['arm']})", True, "neg cells in B halves", d, r["lo"] > d)
    for _, r in sel(T, metric="C1", arm="mut_wt", comp="tum", cl="all", ver=["v1>v3", "v3>ub"], sample=C1U).iterrows():
        d = dnoise(N, "C1", "mut_wt", "tum", r["vc"]) if r["ver"].startswith("v1") else 0.0
        rr = dict(r)
        rr["metric"] = "C1u"
        add(rr, "supporting", "C1u all-target tumour MUT->WT", r["earlier_mut"] >= 100,
            f"earlier tumour MUT {r['earlier_mut']:.0f}", d, r["lo"] > d)
    return pd.DataFrame(A), c7


def flags(A):
    H = A[A["tier"] == "headline"]
    rows = []
    for (alarm, ver), g in H.groupby(["alarm", "ver"]):
        ev = g[g["evaluable"]]
        evp = sorted(ev["sample"].unique())
        fp = sorted(ev[ev["fired"] == True]["sample"].unique())  # noqa: E712
        flagged = "yes" if len(fp) >= 2 else ("PALM14E-only" if fp == [DEEP] else "no")
        rows.append(dict(alarm=alarm, ver=ver, evaluable_patients=len(evp), fired_patients=len(fp),
                         fired="/".join(fp), flag=flagged, shown=f"{len(fp)}/{len(evp)}"))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------- decision inputs
def plateau(n, r, w):
    ok = np.isfinite(r) & (w > 0)
    if ok.sum() < 4:
        return dict(plateau=np.nan, b=np.nan, lam=np.nan, n_plateau=np.nan)
    f = lambda x, c, b, lam: c + b * np.exp(-lam * (x - 2))  # noqa: E731
    try:
        p, _ = curve_fit(f, n[ok], r[ok], p0=[r[ok][-1], r[ok][0] - r[ok][-1], 0.5], sigma=1 / np.sqrt(w[ok]),
                         bounds=([0, -1, 0], [1, 1, 10]), maxfev=20000)
    except (RuntimeError, ValueError):
        return dict(plateau=np.nan, b=np.nan, lam=np.nan, n_plateau=np.nan)
    within = [x for x in range(2, 9) if abs(p[1] * np.exp(-p[2] * (x - 2))) < 0.02]
    return dict(plateau=p[0], b=p[1], lam=p[2], n_plateau=(within[0] if within else np.nan))


def decision_inputs(M, c7, od):
    keep = ["sample", "comp", "vc", "cl", "target", "ver", "est", "lo", "hi"]
    D1 = sel(M, metric="D1", comp="tum", cl="clonal")
    D1 = D1.assign(n=D1["arm"].str[1:].astype(int))[keep + ["n", "pairs"]]
    D1.to_csv(f"{od}/kmin_D1.tsv", sep="\t", index=False)
    pf = []
    for (S, vc, ver), g in D1[D1["target"] == "ALL"].groupby(["sample", "vc", "ver"]):
        g = g.sort_values("n")
        pf.append(dict(sample=S, vc=vc, ver=ver, pairs_n2_8=g["pairs"].sum(),
                       **plateau(g["n"].values.astype(float), g["est"].values, g["pairs"].values.astype(float))))
    pd.DataFrame(pf).to_csv(f"{od}/kmin_D1_plateau.tsv", sep="\t", index=False)
    D2 = sel(M, metric="D2")
    D2 = D2.assign(k=D2["arm"].str[1:].astype(int))[keep + ["k"]]
    D2.to_csv(f"{od}/kmin_D2.tsv", sep="\t", index=False)
    # frozen tolerance referent: 10th percentile (numpy linear) of v3 a over C4-evaluable clonal targets, phased locus once
    ref = []
    v = c7[(c7["count_set"] == "v3") & (c7["cells_n3"] >= 100) & c7["a"].notna()].copy()
    ph = v[v["phased_unstable"] == True]  # noqa: E712
    v = v[v["phased_unstable"] != True]  # noqa: E712
    if len(ph):
        one = ph.iloc[[0]].copy()
        one["a"] = ph["a"].mean()
        one["target"] = "+".join(ph["target"])
        v = pd.concat([v, one])
    for vc, g in v.groupby("vc"):
        a10 = float(np.percentile(g["a"].values, 10))
        rho = float(g["rho"].median())
        s_ = (1 - rho) / rho
        bb0 = {k: float(np.exp(betaln(a10 * s_, k + (1 - a10) * s_) - betaln(a10 * s_, (1 - a10) * s_))) for k in range(2, 9)}
        ref.append(dict(vc=vc, n_targets=len(g), targets=",".join(g["sample"] + ":" + g["target"]), a_p10=a10,
                        a_min=g["a"].min(), a_median=g["a"].median(), rho_median=rho,
                        **{f"P_het_reads_WT_k{k}_binom": (1 - a10) ** k for k in range(2, 9)},
                        **{f"P_het_reads_WT_k{k}_bb_rho_median": bb0[k] for k in range(2, 9)}))
    pd.DataFrame(ref).to_csv(f"{od}/kmin_alpha_referent.tsv", sep="\t", index=False)
    D3 = sel(M, metric="D3", cl=["clonal", "all"])
    D3.assign(k_min=D3["arm"].str[4:].astype(int))[keep + ["k_min", "wt_to_na", "called_k2", "wt_frac"]].to_csv(
        f"{od}/kmin_D3.tsv", sep="\t", index=False)
    D4 = sel(M, metric="D4", cl=["clonal", "all"])
    D4[keep + ["arm", "cf", "called"]].to_csv(f"{od}/kmin_D4.tsv", sep="\t", index=False)
    D5 = sel(M, metric="D5", comp="tum", cl="clonal")
    D5[keep + ["wt", "frac_of_wt"]].to_csv(f"{od}/kmin_D5.tsv", sep="\t", index=False)
    return pd.DataFrame(pf), pd.DataFrame(ref), D3, D4, D5


def main(outdir):
    od = f"{outdir}/collect"
    os.makedirs(od, exist_ok=True)
    M, K, X, meta = load(outdir)
    N = noise_table(M)
    N.to_csv(f"{od}/noise_floor.tsv", sep="\t", index=False)
    CCF = ccf_table()
    A, c7 = alarms(M, K, N, CCF)
    A.to_csv(f"{od}/alarms.tsv", sep="\t", index=False)
    c7.to_csv(f"{od}/c7_table.tsv", sep="\t", index=False)
    Fl = flags(A)
    Fl.to_csv(f"{od}/flags.tsv", sep="\t", index=False)
    M.to_csv(f"{od}/metrics_all.tsv", sep="\t", index=False)
    X.to_csv(f"{od}/c1_matrix_all.tsv", sep="\t", index=False)
    pf, ref, D3, D4, D5 = decision_inputs(M, c7, od)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 500)
    print("== B per patient", {S: meta[S]["B"] for S in PATIENTS})
    print("== noise floor (PALM14E v1 run pair)\n", N.to_string(index=False))
    print("== headline flags\n", Fl.to_string(index=False))
    print("== alpha referent\n", ref.drop(columns=["targets"]).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
