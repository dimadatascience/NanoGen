#!/usr/bin/env python3
"""Ticket #113 (map #106): call-layer QC metrics and the k_min decision inputs of the frozen QC catalogue
(docs/research/qc-catalogue.md @ f10195c, amendment 70a71bd), for v1 (main on the canonical BAMs, #109),
v3 (q79) and v3-ub (q94) on the 8 pool patients.

  callqc113.py prep  <outdir>                  pooled myeloid-restricted negative-cell rates per count set (C7 epsilon)
  callqc113.py one   <outdir> <S> <B> [seed]   per-patient estimates + paired cell-bootstrap CIs -> <outdir>/<S>/
  (collect113.py applies delta_noise, evaluability, alarms and the flag rule.)

Library: q89_score/code (common89 = fixed sets + loader, score_lib.call = genotype-v3@61d8809 call()).
Aggregate output only: targets as T1..Tn, no barcodes.
Metric C6 needs per-read site entries (read-level dump #110) and is not computed here.
"""
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import betaln, expit, gammaln
from scipy.stats import beta as betad
from scipy.stats import binom

import common89 as C
import score_lib as L

W = C.W
KEY = f"{W}/q116_classkey/target_class_key.tsv"
KEY_SHA = "1f55a033030afcc3641c108db88297f890a86dadc411212c46348b328bc934bf"
SETMAP = {"leuk": "tum", "neg": "neg", "amb": "amb"}
COMPS = ["tum", "neg", "amb"]
GS = ["MUT", "WT", "NA"]
KS = [2, 3, 4, 5]
D1N = list(range(2, 9))  # n = 2..7, 8 = ">= 8"
C11B = ["1", "2", "3-4", "5-9", ">=10"]
C2B = ["1", "2", "3-4", ">=5"]
PHASED = ("PALM14_E", {"T3", "T4", "T5"})
EPS_FLOOR = 1e-4  # genotype-v3 error floor


# ----------------------------------------------------------------------------------------------- loading
def tmap(S):
    inp = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample").loc[S]
    tm = {}
    for i, (c, s, e, r, a) in enumerate(C.bed_keys(inp["bed"])):
        for p in (s, s + 1, e):
            tm.setdefault((c, p), f"T{i + 1}")
    return tm


def load_v1(S, run, tm):
    v = pd.read_csv(f"{W}/q109_v1canon/runs/{run}/results/{S}/{S}.csv",
                    usecols=["chr", "start", "WT", "MUT", "MIS", "cell", "err", "genotype"], dtype={"chr": str})
    v["T"] = [tm.get((c, int(p))) for c, p in zip(v["chr"], v["start"])]
    assert v["T"].notna().all(), f"{S} {run}: v1 row off the BED"
    v["bc"] = v["cell"].map(C.bare)
    assert not v.duplicated(["bc", "T"]).any(), f"{S} {run}: duplicate cell x target"
    v = v.rename(columns={"MUT": "m", "WT": "k", "MIS": "o", "genotype": "g"})
    v["g"] = v["g"].fillna("NA")
    return v[["bc", "T", "m", "k", "o", "g", "err"]]


def check_ub(S):
    """v3-ub must reproduce the frozen q94 totals: re-call every row of the q94 table with call()."""
    ub = pd.read_csv(f"{W}/q94_v3ub/out/{S}_v3ub.csv", usecols=["cell", "target_id", "WT", "MUT", "P_null_ub", "genotype_ub"])
    _, g = L.call(ub["MUT"].values.astype(int), ub["WT"].values.astype(int), ub["P_null_ub"].values.astype(float), 1)
    g = pd.Series(g).fillna("NA").values
    frozen = json.load(open(f"{W}/q94_v3ub/out/checks.json"))["per_patient"][S]
    got = dict(rows=len(ub), recall_diff=int((g != ub["genotype_ub"].fillna("NA").values).sum()),
               MUT_ub=int((g == "MUT").sum()), WT_ub=int((g == "WT").sum()))
    assert got["recall_diff"] == 0 and got["rows"] == frozen["check1"]["rows"], (S, got)
    assert got["MUT_ub"] == frozen["MUT_ub"] and got["WT_ub"] == frozen["WT_ub"], (S, got, frozen)
    return got, ub[["cell", "target_id", "P_null_ub", "genotype_ub"]]


def load(S):
    d, tg, neg, meta = C.load(S)
    d = d[d["set"].isin(SETMAP)].copy()
    got, ub = check_ub(S)
    d = d.merge(ub, on=["cell", "target_id"], how="left", validate="1:1")
    assert d["genotype_ub"].notna().sum() + d["genotype_ub"].isna().sum() == len(d)
    F = pd.DataFrame(dict(bc=d["bc"].values, T=d["T"].values, comp=d["set"].map(SETMAP).values,
                          m_v3=d["MUT"].astype(int).values, k_v3=d["WT"].astype(int).values,
                          o_v3=d["OTH"].astype(int).values, g_v3=d["genotype"].fillna("NA").values,
                          g_ub=d["genotype_ub"].fillna("NA").values,
                          Pn_v3=d["P_null"].astype(float).values, Pn_ub=d["P_null_ub"].astype(float).values))
    for c in ("m", "k", "o"):
        F[f"{c}_ub"] = F[f"{c}_v3"]
    tm = tmap(S)
    runs = [("v1", f"main_{S}")] + ([("v1b", f"main_{S}_rep2")] if S == "PALM14_E" else [])
    for tag, run in runs:
        v = load_v1(S, run, tm).rename(columns={c: f"{c}_{tag}" for c in ("m", "k", "o", "g", "err")})
        F = F.merge(v, on=["bc", "T"], how="left", validate="1:1")
        assert F[f"m_{tag}"].notna().all(), f"{S} {tag}: v3 row without a v1 row"
        for c in ("m", "k", "o"):
            F[f"{c}_{tag}"] = F[f"{c}_{tag}"].astype(int)
    key = pd.read_csv(KEY, sep="\t")
    key = key[key["sample"] == S].set_index("target")
    F["cls"] = F["T"].map(key["target_class"].map({"lymphoid-plausible": "LP", "myeloid-restricted": "MR"}))
    F["vc"] = F["T"].map(key["variant_class"])
    assert F["cls"].notna().all() and F["vc"].notna().all()
    F["clonal"] = F["T"].isin(C.CLONAL.get(S, []))
    meta.update(ub_check=got, rows_qc_compartments=len(F))
    return F, tg, neg, meta


# ------------------------------------------------------------------------------------------- bootstrap
def boot_weights(cell_comp, B, seed):
    """Row 0 = full data; rows 1..B = cells resampled with replacement within patient x compartment."""
    rng = np.random.default_rng(seed)
    Wm = np.ones((B + 1, len(cell_comp)), dtype=np.float64)
    for comp in COMPS:
        idx = np.flatnonzero(cell_comp == comp)
        for b in range(1, B + 1):
            Wm[b, idx] = np.bincount(rng.integers(0, len(idx), len(idx)), minlength=len(idx))
    return Wm


def pct(x):
    x = np.asarray(x, float)
    if len(x) < 2:
        return np.nan, np.nan
    x = x[~np.isnan(x)]
    if not len(x):
        return np.nan, np.nan
    big = 1e300  # +-inf (zero conventions of ratios) kept as order statistics, not interpolated into nan
    lo, hi = np.percentile(np.clip(x, -big, big), [2.5, 97.5], method="inverted_cdf")
    return tuple(float(np.inf if v >= big else -np.inf if v <= -big else v) for v in (lo, hi))


def div(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > 0, a / np.where(b > 0, b, 1), np.nan)


# --------------------------------------------------------------------------------------- indicators
def indicators(F, versions, trans, inB):
    I = {}
    I["rows"] = np.ones(len(F))
    for v in versions:
        m, k, o, g = F[f"m_{v}"].values, F[f"k_{v}"].values, F[f"o_{v}"].values, F[f"g_{v}"].values
        n = m + k
        mut, wt, na = g == "MUT", g == "WT", g == "NA"
        I[f"{v}:MUT"], I[f"{v}:WT"], I[f"{v}:NA"] = mut, wt, na
        I[f"{v}:cov"], I[f"{v}:umis"], I[f"{v}:m"] = n >= 1, n, m
        I[f"{v}:oth"], I[f"{v}:nplus"] = o, n + o
        i3 = na & (m == 0) & (k == 1)
        I[f"{v}:NAi"], I[f"{v}:NAii"] = na & (n == 0) & (o == 0), na & (n == 0) & (o > 0)
        I[f"{v}:NAiii"], I[f"{v}:NAiv"] = i3, na & (n >= 1) & ~i3
        I[f"{v}:D5"] = wt & (m >= 1)
        for j in D1N:
            nj = (n >= j) if j == D1N[-1] else (n == j)
            I[f"{v}:D1n{j}"], I[f"{v}:D1w{j}"] = nj, wt & nj
        for km in KS:
            I[f"{v}:D3c{km}"] = wt & (m == 0) & (k < km)
            I[f"{v}:D4m{km}"], I[f"{v}:D4c{km}"] = mut & (n >= km), (mut | wt) & (n >= km)
            I[f"{v}:D4w{km}"] = wt & ((m > 0) | (k >= km))
        bins = np.select([n == 1, n == 2, (n >= 3) & (n <= 4), (n >= 5) & (n <= 9), n >= 10], C11B, "0")
        for b in C11B:
            I[f"{v}:C11cov{b}"], I[f"{v}:C11mut{b}"] = bins == b, mut & (bins == b)
        for s in range(inB.shape[1]):
            I[f"{v}:C12m{s}"], I[f"{v}:C12c{s}"] = mut & inB[:, s], (n >= 1) & inB[:, s]
    for A, Bv in trans:
        both = ((F[f"m_{A}"] + F[f"k_{A}"]).values >= 1) & ((F[f"m_{Bv}"] + F[f"k_{Bv}"]).values >= 1)
        for ga in GS:
            for gb in GS:
                x = (F[f"g_{A}"].values == ga) & (F[f"g_{Bv}"].values == gb)
                I[f"{A}>{Bv}:{ga}{gb}"], I[f"{A}>{Bv}:{ga}{gb}:both"] = x, x & both
    return {k: np.asarray(v, float) for k, v in I.items()}


class Sums:
    """Weighted sums of every indicator per target x compartment, for the full data and each resample."""

    def __init__(self, F, I, Wm, ci, targets):
        self.T = targets
        self.ti = {t: i for i, t in enumerate(targets)}
        nT = len(targets)
        G = nT * 3
        gid = F["T"].map(self.ti).values * 3 + F["comp"].map({c: i for i, c in enumerate(COMPS)}).values
        self.names = list(I)
        self.col = {nm: j for j, nm in enumerate(self.names)}
        rows, cols, vals = [], [], []
        for j, nm in enumerate(self.names):
            x = I[nm]
            nz = np.flatnonzero(x)
            rows.append(ci[nz]); cols.append(j * G + gid[nz]); vals.append(x[nz])
        A = sparse.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(Wm.shape[1], len(self.names) * G))
        self.R = np.asarray((A.T @ Wm.T).T).reshape(Wm.shape[0], len(self.names), nT, 3)

    def get(self, names, comp, ts):
        names = [names] if isinstance(names, str) else names
        c = COMPS.index(comp)
        idx = [self.ti[t] for t in ts]
        return sum(self.R[:, self.col[nm], :, c][:, idx] for nm in names)  # (B+1, |ts|)


# ------------------------------------------------------------------------------------------- records
class Out:
    def __init__(self, S):
        self.S, self.rows = S, []

    def add(self, metric, arm, comp, vc, cl, target, ver, arr, nat=None, **ev):
        arr = np.asarray(arr, float)
        lo, hi = pct(arr[1:])
        r = dict(sample=self.S, metric=metric, arm=arm, comp=comp, vc=vc, cl=cl, target=target, ver=ver,
                 est=float(arr[0]), lo=lo, hi=hi)
        if nat is not None:
            nat = np.asarray(nat, float)
            r["nat"] = float(nat[0])
            r["nat_lo"], r["nat_hi"] = pct(nat[1:])
        r.update({k: (float(v) if v is not None else np.nan) for k, v in ev.items()})
        self.rows.append(r)


def strata(F):
    """(vc, cl, targets) for vc in SNV/indel/all x cl in clonal/nonclonal/all, plus one per target."""
    tt = F.drop_duplicates("T").set_index("T")
    out = []
    for vc in ("SNV", "indel", "all"):
        for cl in ("clonal", "nonclonal", "all"):
            ts = [t for t in tt.index if (vc == "all" or tt.loc[t, "vc"] == vc)
                  and (cl == "all" or bool(tt.loc[t, "clonal"]) == (cl == "clonal"))]
            if ts:
                out.append((vc, cl, "ALL", sorted(ts, key=lambda x: int(x[1:]))))
    for t in sorted(tt.index, key=lambda x: int(x[1:])):
        out.append((tt.loc[t, "vc"], "clonal" if tt.loc[t, "clonal"] else "nonclonal", t, [t]))
    return out, tt


def fixed_rate(Sm, num, den, comp, ts, wfix):
    N, D = Sm.get(num, comp, ts), Sm.get(den, comp, ts)
    nat = div(N.sum(1), D.sum(1))
    r = div(N, D)
    w = np.where(D > 0, wfix[None, :], 0.0)
    fx = div(np.nansum(np.where(D > 0, r, 0.0) * w, 1), w.sum(1))
    return fx, nat, N[0].sum(), D[0].sum()


# ---------------------------------------------------------------------------------------- ML fits (C7)
def _lc(m, n):
    return gammaln(n + 1) - gammaln(m + 1) - gammaln(n - m + 1)


def _bb(m, n, a, rho, lc):
    s = (1 - rho) / rho
    al, be = a * s, (1 - a) * s
    return lc + betaln(m + al, n - m + be) - betaln(al, be)


def _par(th, eps):
    return expit(th[0]), eps + (1 - eps - 1e-6) * expit(th[1]), 1e-6 + 0.98 * expit(th[2])


def nll(th, m, n, w, eps, lc, l0, pi_fixed=None):
    if pi_fixed is None:
        pi, a, rho = _par(th, eps)
    else:
        pi = pi_fixed
        _, a, rho = _par(np.r_[0.0, th], eps)
    l1 = _bb(m, n, a, rho, lc)
    return -float(np.dot(w, np.logaddexp(np.log(pi) + l1, np.log1p(-pi) + l0)))


def fit(m, n, w, eps, x0=None):
    lc = _lc(m, n)
    l0 = lc + m * np.log(eps) + (n - m) * np.log1p(-eps)
    starts = [x0] if x0 is not None else [np.array([p, q, r]) for p in (0.0, 2.2) for q in (-1.0, 0.0, 1.0)
                                          for r in (-4.0, -2.0)]
    best = None
    for s in starts:
        o = minimize(nll, s, args=(m, n, w, eps, lc, l0), method="L-BFGS-B", bounds=[(-12, 12)] * 3)
        if best is None or o.fun < best.fun:
            best = o
    return best.x, best.fun, lc, l0


def profile_pi(m, n, w, eps, th_hat, f_hat, lc, l0):
    grid = np.linspace(0.005, 0.995, 100)
    prof, x = [], th_hat[1:].copy()
    for p in grid:
        o = minimize(nll, x, args=(m, n, w, eps, lc, l0, p), method="L-BFGS-B", bounds=[(-12, 12)] * 2)
        prof.append(o.fun)
        x = o.x
    keep = grid[2 * (np.array(prof) - f_hat) <= 3.841]
    pi_hat = expit(th_hat[0])
    if not len(keep):
        return pi_hat, pi_hat
    return float(min(keep.min(), pi_hat)), float(max(keep.max(), pi_hat))


def agg_mn(m, n, w):
    key = m.astype(np.int64) * 100000 + n.astype(np.int64)
    u, inv = np.unique(key, return_inverse=True)
    return u // 100000, u % 100000, inv


def wes_ccf(S):
    p = f"{W}/q95_wes/out/{S}_wes.tsv"
    if not os.path.exists(p):
        return {}
    t = pd.read_csv(p, sep="\t")
    out = {}
    for _, r in t.iterrows():
        try:
            a, rf, ccf, vaf = int(r["t_alt_count"]), int(r["t_ref_count"]), float(r["copy_aware_ccf"]), float(r["vaf"])
        except (ValueError, TypeError):
            continue
        if not (np.isfinite(ccf) and vaf > 0 and a + rf > 0):
            continue
        lo = betad.ppf(0.025, a, rf + 1) if a > 0 else 0.0
        hi = betad.ppf(0.975, a + 1, rf) if rf > 0 else 1.0
        f = ccf / vaf
        out[r["target_id"]] = dict(ccf=ccf, ccf_lo=lo * f, ccf_hi=hi * f)
    return out


def p_mut_het(nu, wn, a, rho, pn):
    """C3: P(MUT call | het cell, n) averaged over the observed n (weights wn), under the version's call rule."""
    tot, acc = 0.0, 0.0
    for nn, ww in zip(nu, wn):
        if ww <= 0:
            continue
        mm = np.arange(nn + 1)
        pm = np.exp(_bb(mm, nn, a, rho, _lc(mm, nn)))
        mut = (mm >= 1) & (binom.sf(mm - 1, nn, pn) < 0.1)  # genotype-v3 MUT rule (MUT_P_MAX 0.1, min_mut_umis 1)
        acc += ww * float(np.dot(pm, mut))
        tot += ww
    return acc / tot if tot else np.nan


def ml_section(S, F, tg, Wm, ci, out, epool, B):
    """C7 (+ C7 sensitivity epsilon), C4, C3, D2 per clonal target and count set (v1, v3)."""
    wes = wes_ccf(S)
    tt = F.drop_duplicates("T").set_index("T")
    rows = []
    for T in C.CLONAL.get(S, []):
        for cs in ("v1", "v3"):
            sub = F[(F["T"] == T) & (F["comp"] == "tum")]
            m, k = sub[f"m_{cs}"].values, sub[f"k_{cs}"].values
            n = m + k
            cov = n >= 1
            m, n, cells = m[cov], n[cov], ci[sub.index.values][cov]
            ng = F[(F["T"] == T) & (F["comp"] == "neg")]
            nneg = int((ng[f"m_{cs}"] + ng[f"k_{cs}"]).sum())
            eneg = max(EPS_FLOOR, int(ng[f"m_{cs}"].sum()) / nneg) if nneg else EPS_FLOOR
            Ps = float(tg.loc[T, "P_s"])
            eps = eneg if tt.loc[T, "cls"] == "MR" else min(0.5, Ps + epool[cs])
            r = dict(sample=S, target=T, count_set=cs, cls=tt.loc[T, "cls"], vc=tt.loc[T, "vc"],
                     covered=int(len(n)), cells_n3=int((n >= 3).sum()), eps=eps, eps_neg=eneg,
                     phased_unstable=bool(S == PHASED[0] and T in PHASED[1]))
            r.update(wes.get(T, dict(ccf=np.nan, ccf_lo=np.nan, ccf_hi=np.nan)))
            if len(n) < 5 or n.max() == 0:
                rows.append(r)
                continue
            mu, nu, inv = agg_mn(m, n, None)
            w0 = np.bincount(inv, minlength=len(mu)).astype(float)
            th, f, lc, l0 = fit(mu, nu, w0, eps)
            pi, a, rho = _par(th, eps)
            plo, phi = profile_pi(mu, nu, w0, eps, th, f, lc, l0)
            ths, _, _, _ = fit(mu, nu, w0, eneg)  # sensitivity epsilon (negatives at this target)
            r.update(pi=pi, a=a, rho=rho, pi_prof_lo=plo, pi_prof_hi=phi, identifiable=bool(phi - plo <= 0.3),
                     pi_eps_neg=float(expit(ths[0])))
            # C7s: own-rule call-based clone fraction (from the Sums tables; added in main)
            # bootstrap
            pis, As, Rs = [pi], [a], [rho]
            for b in range(1, B + 1):
                wb = np.bincount(inv, weights=Wm[b, cells], minlength=len(mu))
                if wb.sum() < 5:
                    pis.append(np.nan); As.append(np.nan); Rs.append(np.nan)
                    continue
                o = minimize(nll, th, args=(mu, nu, wb, eps, lc, l0), method="L-BFGS-B", bounds=[(-12, 12)] * 3)
                p_, a_, r_ = _par(o.x, eps)
                pis.append(p_); As.append(a_); Rs.append(r_)
            pis, As, Rs = map(np.array, (pis, As, Rs))
            r["pi_lo"], r["pi_hi"] = pct(pis[1:])
            r["a_lo"], r["a_hi"] = pct(As[1:])
            out.add("C7", "pi", "tum", r["vc"], "clonal", T, cs, pis, covered=len(n))
            out.add("C4", "a", "tum", r["vc"], "clonal", T, cs, As, cells_n3=r["cells_n3"])
            # D2: P(het cell reads WT | k) = BB(0 | k, a, rho)
            for kk in D1N:
                d2 = [np.exp(_bb(0, kk, aa, rr, _lc(0, kk))) if np.isfinite(aa) else np.nan for aa, rr in zip(As, Rs)]
                out.add("D2", f"k{kk}", "tum", r["vc"], "clonal", T, cs, d2)
            # C3 (v3 counts only: v3 vs v3-ub rules, same a)
            if cs == "v3":
                pn3 = float(sub["Pn_v3"].iloc[0]); pnu = float(sub["Pn_ub"].iloc[0])
                n_u, n_inv = np.unique(n, return_inverse=True)
                c3 = {"v3": [], "ub": []}
                for b in range(0, B + 1):
                    if not np.isfinite(As[b]):
                        c3["v3"].append(np.nan); c3["ub"].append(np.nan)
                        continue
                    wn = np.bincount(n_inv, weights=Wm[b, cells], minlength=len(n_u))
                    c3["v3"].append(p_mut_het(n_u, wn, As[b], Rs[b], pn3))
                    c3["ub"].append(p_mut_het(n_u, wn, As[b], Rs[b], pnu))
                c3v, c3u = np.array(c3["v3"]), np.array(c3["ub"])
                out.add("C3", "p_mut_het", "tum", r["vc"], "clonal", T, "v3", c3v, covered=len(n))
                out.add("C3", "p_mut_het", "tum", r["vc"], "clonal", T, "ub", c3u, covered=len(n))
                out.add("C3", "p_mut_het", "tum", r["vc"], "clonal", T, "v3-ub", c3v - c3u, covered=len(n))
                r["C3_v3"], r["C3_ub"] = float(c3v[0]), float(c3u[0])
            rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------- C2
def c2_features(F, cell_ix, trans, excl_phased):
    """Per tumour cell: counts of (lost/retained, other-target MUT/WT, n-bin at the other target), per transition."""
    X = F[(F["comp"] == "tum") & F["clonal"]].copy()
    X["ci"] = X["bc"].map(cell_ix)
    feats, names = [], []
    other = X[X["g_v1"] != "NA"][["ci", "T", "g_v1", "m_v1", "k_v1"]].rename(columns={"T": "T2"})
    n2 = other["m_v1"] + other["k_v1"]
    other["bin"] = np.select([n2 <= 1, n2 == 2, n2 <= 4], C2B[:3], C2B[3])
    other["y"] = (other["g_v1"] == "MUT").astype(int)
    for A, Bv in trans:
        mut = X[X[f"g_{A}"] == "MUT"][["ci", "T", f"g_{Bv}"]]
        P = mut.merge(other, on="ci")
        P = P[P["T"] != P["T2"]]
        if excl_phased and F.attrs.get("S") == PHASED[0]:
            P = P[~(P["T"].isin(PHASED[1]) & P["T2"].isin(PHASED[1]))]
        P["lost"] = (P[f"g_{Bv}"] != "MUT").astype(int)
        nlost = P[P["lost"] == 1].drop_duplicates(["ci", "T"]).shape[0]
        for lost in (1, 0):
            for y in (1, 0):
                for b in C2B:
                    sel = P[(P["lost"] == lost) & (P["y"] == y) & (P["bin"] == b)]
                    feats.append(np.bincount(sel["ci"].values, minlength=len(cell_ix)))
                    names.append((A, Bv, lost, y, b))
        names.append((A, Bv, "nlost"))
        feats.append(None)
        F.attrs[f"c2nlost_{A}>{Bv}_{int(excl_phased)}"] = nlost
    return names, feats


def mh_or(cnt):
    """cnt[(lost,y,bin)] -> (B+1,) arrays; Mantel-Haenszel OR of MUT at the other target, lost vs retained."""
    num, den = 0.0, 0.0
    for b in C2B:
        a, bb, c, d = cnt[(1, 1, b)], cnt[(1, 0, b)], cnt[(0, 1, b)], cnt[(0, 0, b)]
        N = a + bb + c + d
        with np.errstate(divide="ignore", invalid="ignore"):
            num = num + np.where(N > 0, a * d / np.where(N > 0, N, 1), 0)
            den = den + np.where(N > 0, bb * c / np.where(N > 0, N, 1), 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(den > 0, num / np.where(den > 0, den, 1), np.where(num > 0, np.inf, np.nan))


# ---------------------------------------------------------------------------------------------- prep
def prep(outdir):
    """Pooled myeloid-restricted negative-cell MUT/(WT+MUT) over all 8 patients, per count set (C7 epsilon at LP targets)."""
    acc = {"v1": [0, 0], "v3": [0, 0]}
    for S in C.PATIENTS:
        F, tg, neg, meta = load(S)
        x = F[(F["comp"] == "neg") & (F["cls"] == "MR")]
        for cs in acc:
            acc[cs][0] += int(x[f"m_{cs}"].sum())
            acc[cs][1] += int((x[f"m_{cs}"] + x[f"k_{cs}"]).sum())
        print(S, "rows", len(F), "ub check", meta["ub_check"], flush=True)
    res = {cs: dict(mut=v[0], umis=v[1], rate=v[0] / v[1] if v[1] else 0.0) for cs, v in acc.items()}
    os.makedirs(outdir, exist_ok=True)
    json.dump(res, open(f"{outdir}/epool.json", "w"), indent=1)
    print(json.dumps(res))


# ---------------------------------------------------------------------------------------------- main
def one(outdir, S, B, seed):
    assert hashlib.sha256(open(KEY, "rb").read()).hexdigest() == KEY_SHA, "class key SHA mismatch"
    C.check_fixed_sets()
    epool = {k: v["rate"] for k, v in json.load(open(f"{outdir}/epool.json")).items()}
    F, tg, neg, meta = load(S)
    F.attrs["S"] = S
    F = F.reset_index(drop=True)
    cells = np.array(sorted(F["bc"].unique()))
    cell_ix = {c: i for i, c in enumerate(cells)}
    ci = F["bc"].map(cell_ix).values
    cc = F.drop_duplicates("bc").set_index("bc").loc[cells, "comp"].values
    splits = [L.split(neg, s)[1] for s in C.SEEDS]
    inB = np.stack([F["bc"].isin(Bh).values for Bh in splits], axis=1)
    versions = ["v1", "v3", "ub"] + (["v1b"] if S == "PALM14_E" else [])
    trans = [("v1", "v3"), ("v3", "ub"), ("v1", "ub")] + ([("v1", "v1b")] if S == "PALM14_E" else [])
    Wm = boot_weights(cc, B, seed)
    targets = sorted(F["T"].unique(), key=lambda x: int(x[1:]))
    I = indicators(F, versions, trans, inB)
    Sm = Sums(F, I, Wm, ci, targets)
    out = Out(S)
    st, tt = strata(F)
    wfix = {comp: Sm.R[0, Sm.col["v1:cov"], :, COMPS.index(comp)] for comp in COMPS}
    W_of = lambda comp, ts: wfix[comp][[Sm.ti[t] for t in ts]]  # noqa: E731

    # C1 / C1u / transition matrix
    mat = []
    for vc, cl, tgt, ts in st:
        for A, Bv in trans:
            tr = f"{A}>{Bv}"
            rem = {}
            for comp in COMPS:
                w = W_of(comp, ts)
                den_b = [f"{tr}:MUT{g}:both" for g in GS]
                den_a = [f"{tr}:MUT{g}" for g in GS]
                for arm, nb, na in (("removal", [f"{tr}:MUTWT:both", f"{tr}:MUTNA:both"], [f"{tr}:MUTWT", f"{tr}:MUTNA"]),
                                    ("mut_wt", [f"{tr}:MUTWT:both"], [f"{tr}:MUTWT"]),
                                    ("mut_na", [f"{tr}:MUTNA:both"], [f"{tr}:MUTNA"])):
                    fx, _, numc, denc = fixed_rate(Sm, nb, den_b, comp, ts, w)
                    _, nat, _, _ = fixed_rate(Sm, na, den_a, comp, ts, w)
                    out.add("C1", arm, comp, vc, cl, tgt, tr, fx, nat, earlier_mut=Sm.get(f"{A}:MUT", comp, ts)[0].sum(),
                            num=numc, den=denc)
                    if arm == "removal":
                        rem[comp] = fx
                for ga in GS:
                    for gb in GS:
                        mat.append(dict(sample=S, comp=comp, vc=vc, cl=cl, target=tgt, trans=tr, frm=ga, to=gb,
                                       n=float(Sm.get(f"{tr}:{ga}{gb}", comp, ts)[0].sum())))
            with np.errstate(divide="ignore", invalid="ignore"):
                sel = np.where(rem["tum"] > 0, rem["neg"] / np.where(rem["tum"] > 0, rem["tum"], 1),
                               np.where(rem["neg"] > 0, np.inf, np.nan))
            out.add("C1", "selectivity", "neg/tum", vc, cl, tgt, tr, sel,
                    earlier_mut=Sm.get(f"{A}:MUT", "tum", ts)[0].sum(),
                    earlier_mut_neg=Sm.get(f"{A}:MUT", "neg", ts)[0].sum())

    # C5, C7s, C8, C9, D1, D3, D4, D5 per version
    for vc, cl, tgt, ts in st:
        for comp in COMPS:
            w = W_of(comp, ts)
            est = {}
            for v in versions:
                for arm, num in (("NA", f"{v}:NA"), ("NAi", f"{v}:NAi"), ("NAii", f"{v}:NAii"),
                                 ("NAiii", f"{v}:NAiii"), ("NAiv", f"{v}:NAiv")):
                    fx, nat, nc, dc = fixed_rate(Sm, num, "rows", comp, ts, w)
                    out.add("C5", arm, comp, vc, cl, tgt, v, fx, nat, pairs=dc)
                    est[("C5", arm, v)] = (fx, nat, dc)
                fx, nat, nc, dc = fixed_rate(Sm, f"{v}:umis", f"{v}:cov", comp, ts, w)
                out.add("C8", "umis_per_covered", comp, vc, cl, tgt, v, fx, nat, covered=dc)
                est[("C8", "umis_per_covered", v)] = (fx, nat, dc)
                fx, nat, nc, dc = fixed_rate(Sm, f"{v}:cov", "rows", comp, ts, w)
                out.add("C8", "frac_covered", comp, vc, cl, tgt, v, fx, nat, pairs=dc)
                est[("C8", "frac_covered", v)] = (fx, nat, dc)
                fx, nat, nc, dc = fixed_rate(Sm, f"{v}:oth", f"{v}:nplus", comp, ts, w)
                out.add("C9", "oth_frac", comp, vc, cl, tgt, v, fx, nat, umis=dc)
                fx, nat, nc, dc = fixed_rate(Sm, f"{v}:MUT", [f"{v}:MUT", f"{v}:WT"], comp, ts, w)
                out.add("C7s", "clone_frac", comp, vc, cl, tgt, v, fx, nat, called=dc)
                est[("C7s", "clone_frac", v)] = (fx, nat, dc)
                # decision inputs (natural pooling, decision inputs carry no alarm)
                called = Sm.get([f"{v}:MUT", f"{v}:WT"], comp, ts).sum(1)
                wtc = Sm.get(f"{v}:WT", comp, ts).sum(1)
                mutc = Sm.get(f"{v}:MUT", comp, ts).sum(1)
                for j in D1N:
                    nj = Sm.get(f"{v}:D1n{j}", comp, ts).sum(1)
                    out.add("D1", f"n{j}", comp, vc, cl, tgt, v, div(Sm.get(f"{v}:D1w{j}", comp, ts).sum(1), nj),
                            pairs=nj[0])
                for km in KS:
                    lost = Sm.get(f"{v}:D3c{km}", comp, ts).sum(1)
                    out.add("D3", f"kmin{km}", comp, vc, cl, tgt, v, div(lost, called), wt_to_na=lost[0],
                            called_k2=called[0], wt_frac=float(div(lost[:1], wtc[:1])[0]))
                    cf = div(Sm.get(f"{v}:D4m{km}", comp, ts).sum(1), Sm.get(f"{v}:D4c{km}", comp, ts).sum(1))
                    cf2 = div(Sm.get(f"{v}:D4m2", comp, ts).sum(1), Sm.get(f"{v}:D4c2", comp, ts).sum(1))
                    out.add("D4", f"kmin{km}_n_ge_kmin", comp, vc, cl, tgt, v, cf - cf2, cf=float(cf[0]),
                            called=float(Sm.get(f"{v}:D4c{km}", comp, ts)[0].sum()))
                    cfr = div(mutc, mutc + Sm.get(f"{v}:D4w{km}", comp, ts).sum(1))
                    out.add("D4", f"kmin{km}_rule", comp, vc, cl, tgt, v, cfr - div(mutc, called), cf=float(cfr[0]))
                d5 = Sm.get(f"{v}:D5", comp, ts).sum(1)
                out.add("D5", "wt_p_clause", comp, vc, cl, tgt, v, d5, wt=wtc[0], frac_of_wt=float(div(d5[:1], wtc[:1])[0]))
            # version differences (paired on the same resample)
            for metric, arm in (("C5", "NA"), ("C8", "umis_per_covered"), ("C8", "frac_covered"), ("C7s", "clone_frac")):
                for a_, b_ in (("ub", "v3"), ("v3", "v1"), ("ub", "v1")) + ((("v1b", "v1"),) if "v1b" in versions else ()):
                    xa, xb = est[(metric, arm, a_)], est[(metric, arm, b_)]
                    out.add(metric, arm, comp, vc, cl, tgt, f"{a_}-{b_}", xa[0] - xb[0], xa[1] - xb[1],
                            pairs=min(xa[2], xb[2]))

    # C10 (a) per version, (b) v3 -> v3-ub removal LP minus MR
    clsT = {c: [t for t in targets if tt.loc[t, "cls"] == c] for c in ("LP", "MR")}
    for v in ("v1", "v3", "v1b") if "v1b" in versions else ("v1", "v3"):
        r = {}
        evd = {}
        for c, ts in clsT.items():
            if not ts:
                continue
            nr = div(Sm.get(f"{v}:m", "neg", ts).sum(1), Sm.get(f"{v}:umis", "neg", ts).sum(1))
            tr_ = div(Sm.get(f"{v}:m", "tum", ts).sum(1), Sm.get(f"{v}:umis", "tum", ts).sum(1))
            nr, tr_ = np.nan_to_num(nr), np.nan_to_num(tr_)
            with np.errstate(divide="ignore", invalid="ignore"):
                r[c] = np.where(tr_ > 0, nr / np.where(tr_ > 0, tr_, 1), np.where(nr > 0, np.inf, 1.0))
            evd[f"neg_umis_{c}"] = Sm.get(f"{v}:umis", "neg", ts)[0].sum()
            evd[f"tum_mut_{c}"] = Sm.get(f"{v}:MUT", "tum", ts)[0].sum()
            out.add("C10", f"ratio_{c}", "neg/tum", "all", "all", "ALL", v, r[c], **evd)
        if len(r) == 2:
            with np.errstate(divide="ignore", invalid="ignore"):
                cr = np.where(r["MR"] > 0, r["LP"] / np.where(r["MR"] > 0, r["MR"], 1),
                              np.where(r["LP"] > 0, np.inf, 1.0))
            out.add("C10", "class_ratio", "neg/tum", "all", "all", "ALL", v, cr, **evd)
    if all(clsT.values()):
        rr = {}
        for c, ts in clsT.items():
            fx, nat, _, _ = fixed_rate(Sm, ["v3>ub:MUTWT:both", "v3>ub:MUTNA:both"], [f"v3>ub:MUT{g}:both" for g in GS],
                                       "tum", ts, W_of("tum", ts))
            rr[c] = fx
        out.add("C10", "removal_LP_minus_MR", "tum", "all", "all", "ALL", "v3>ub", rr["LP"] - rr["MR"],
                tum_mut_LP=Sm.get("v3:MUT", "tum", clsT["LP"])[0].sum(), tum_mut_MR=Sm.get("v3:MUT", "tum", clsT["MR"])[0].sum(),
                neg_umis_LP=Sm.get("v3:umis", "neg", clsT["LP"])[0].sum(), neg_umis_MR=Sm.get("v3:umis", "neg", clsT["MR"])[0].sum())

    # C11 coverage-matched FDR and C12 seed-B-half false-MUT rate: MR targets (and all targets, for the noise floor)
    for subset in ("MR", "allT"):
        for vc in ("SNV", "indel", "all"):
            ts = [t for t in targets if (vc == "all" or tt.loc[t, "vc"] == vc) and (subset == "allT" or tt.loc[t, "cls"] == "MR")]
            if not ts:
                continue
            ncov1 = [Sm.get(f"v1:C11cov{b}", "neg", ts)[0].sum() for b in C11B]
            groups = [[i] for i in range(len(C11B))]
            for i in range(len(groups) - 1, 0, -1):  # merge a bin with < 50 negative pairs into its lower neighbour
                if sum(ncov1[j] for j in groups[i]) < 50:
                    groups[i - 1] += groups.pop(i)
            if len(groups) > 1 and sum(ncov1[j] for j in groups[0]) < 50:
                groups[1] = groups[0] + groups[1]
                groups.pop(0)
            fdr = {}
            for v in versions:
                acc = 0.0
                for g in groups:
                    nm = sum(Sm.get(f"{v}:C11mut{C11B[j]}", "neg", ts).sum(1) for j in g)
                    nc = sum(Sm.get(f"{v}:C11cov{C11B[j]}", "neg", ts).sum(1) for j in g)
                    tc = sum(Sm.get(f"{v}:C11cov{C11B[j]}", "tum", ts).sum(1) for j in g)
                    acc = acc + np.nan_to_num(div(nm, nc)) * tc
                fdr[v] = div(acc, Sm.get(f"{v}:MUT", "tum", ts).sum(1))
                out.add("C11", subset, "tum", vc, "all", "ALL", v, fdr[v], neg_cov=Sm.get(f"{v}:cov", "neg", ts)[0].sum(),
                        n_bins=len(groups))
            c12 = {}
            for v in versions:
                rates = np.stack([div(Sm.get(f"{v}:C12m{s}", "neg", ts).sum(1), Sm.get(f"{v}:C12c{s}", "neg", ts).sum(1))
                                  for s in range(len(C.SEEDS))], axis=1)
                c12[v] = np.nanmedian(rates, axis=1) if np.isfinite(rates).any() else np.full(rates.shape[0], np.nan)
                p5, p95 = (np.nanpercentile(rates[0], [5, 95]) if np.isfinite(rates[0]).any() else (np.nan, np.nan))
                out.add("C12", subset, "neg", vc, "all", "ALL", v, c12[v], seed_p5=p5, seed_p95=p95,
                        b_cov=float(np.nanmedian([Sm.get(f"{v}:C12c{s}", "neg", ts)[0].sum() for s in range(len(C.SEEDS))])))
            for a_, b_ in (("ub", "v3"), ("v3", "v1"), ("ub", "v1")) + ((("v1b", "v1"),) if "v1b" in versions else ()):
                out.add("C11", subset, "tum", vc, "all", "ALL", f"{a_}-{b_}", fdr[a_] - fdr[b_],
                        neg_cov=min(Sm.get(f"{a_}:cov", "neg", ts)[0].sum(), Sm.get(f"{b_}:cov", "neg", ts)[0].sum()))
                out.add("C12", subset, "neg", vc, "all", "ALL", f"{a_}-{b_}", c12[a_] - c12[b_])

    # C2 cross-target odds ratio (tumour, clonal targets; other-target call fixed at v1)
    c2_trans = [t for t in trans if t != ("v1", "ub")]
    for excl in (False, True):
        names, feats = c2_features(F, cell_ix, c2_trans, excl)
        Fm = np.stack([f for f in feats if f is not None], axis=1).astype(float)
        R2 = Wm @ Fm
        keys = [nm for nm in names if len(nm) == 5]
        for A, Bv in c2_trans:
            cnt = {(k[2], k[3], k[4]): R2[:, j] for j, k in enumerate(keys) if k[0] == A and k[1] == Bv}
            out.add("C2", "mh_or" + ("_excl_phased" if excl else ""), "tum", "all", "clonal", "ALL", f"{A}>{Bv}", mh_or(cnt),
                    n_clonal_targets=len(C.CLONAL.get(S, [])), lost_calls=F.attrs[f"c2nlost_{A}>{Bv}_{int(excl)}"])

    # ML section: C7, C4, C3, D2
    ml = ml_section(S, F, tg, Wm, ci, out, epool, B)

    od = f"{outdir}/{S}"
    os.makedirs(od, exist_ok=True)
    pd.DataFrame(out.rows).to_csv(f"{od}/metrics.tsv", sep="\t", index=False)
    pd.DataFrame(mat).to_csv(f"{od}/c1_matrix.tsv", sep="\t", index=False)
    ml.to_csv(f"{od}/c7_fits.tsv", sep="\t", index=False)
    meta.update(B=B, seed=seed, cells=len(cells), cells_by_comp={c: int((cc == c).sum()) for c in COMPS},
                versions=versions, epool=epool)
    json.dump(meta, open(f"{od}/meta.json", "w"), indent=1, default=str)
    print(S, json.dumps({k: meta[k] for k in ("rows_qc_compartments", "cells", "cells_by_comp", "ub_check", "B")}))


if __name__ == "__main__":
    if sys.argv[1] == "prep":
        prep(sys.argv[2])
    else:
        one(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 113)
