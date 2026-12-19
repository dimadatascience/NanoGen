"""#171: sAML1 negative-control contamination, checks 1-5 of prespec.md (11fa323).

Env: Q171 = working folder (code/, private/expr.tsv, out/); PYTHONPATH reaches common89.py and s171_lib.py.
Writes aggregate tables with T-ids only to Q171/out. Per-cell data and gene names stay in memory / private/.
"""
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import binom

import common89 as C
import s171_lib as L

S = "sAML1"
W = C.W
Q = os.environ["Q171"]
OUT = os.environ.get("OUT171", f"{Q}/out")
QUICK = os.environ.get("QUICK") == "1"  # smoke test: small B
B_BOOT, B_PERM, B_OD, SIMS, B_POW = (200, 500, 500, 50, 200) if QUICK else (4000, 10000, 10000, 1000, 1000)
TRUNK = ["T7", "T9", "T10", "T12"]
FOCUS = ["T8", "T1"]
EPS = 0.005
MIN_MOL, MIN_TUM = 20, 50
LYMPH = {"T_CD4": "T", "T_CD8": "T", "T_gd": "T", "NK_cells": "NK", "B_early": "B", "B_mature": "B", "Plasma": "B"}
M = ["LYZ", "S100A8", "S100A9", "CD14", "FCN1", "VCAN", "CST3", "MPO", "ELANE", "AZU1", "PRTN3", "CTSG",
     "CD34", "SPINK2", "CD33"]
STRICT = ["MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "LYZ", "S100A8", "S100A9"]
RULE = f"{W}/q97g_grid/derived"


def holm(ps):
    ps = pd.Series(ps, dtype=float)
    ok = ps.dropna().sort_values()
    adj, run = {}, 0.0
    for i, (k, p) in enumerate(ok.items()):
        run = max(run, min(1.0, (len(ok) - i) * p))
        adj[k] = run
    return ps.index.map(lambda k: adj.get(k, np.nan))


def load_cells():
    """All cells of the v3 run (no QC restriction), with T labels; production sets from common89.load."""
    _, tg, neg_prod, _ = C.load(S)
    d = pd.read_csv(f"{C.RUNS}/v3_{S}/results/{S}/{S}.csv")
    t_of = dict(zip(tg["target_id"], tg.index))
    d["T"] = d["target_id"].map(t_of)
    d["bc"] = d["cell"].map(C.bare)
    assert d["T"].notna().all()
    return d[["bc", "T", "MUT", "WT", "gene"]], tg, set(neg_prod)


def main():
    os.makedirs(OUT, exist_ok=True)
    d, tg, neg_prod = load_cells()
    gene_of = d.drop_duplicates("T").set_index("T")["gene"]
    cells = d[["bc", "T", "MUT", "WT"]]
    inputs = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample")
    qc_prod = C.read_list(inputs.loc[S, "qc"])
    ph = pd.read_csv(f"{W}/q96_pheno/out/{S}_pheno.tsv", sep="\t")
    ph = ph[ph["in_seurat"].astype(str).str.upper() == "TRUE"].set_index("cell16")
    rule = C.read_list(f"{RULE}/{S}_rule_T_B_barcodes.csv")
    lab = C.read_labels(f"{RULE}/{S}_rule_ct.csv")
    tum = {b for b, c in lab.items() if c == "Leukemic"}
    lab84 = C.read_labels(C.label_path(S))
    tum84 = {b for b, c in lab84.items() if c == "Leukemic"} & qc_prod - neg_prod
    assert rule == {b for b in ph.index if ph.loc[b, "aggregated_ct"] in LYMPH}, "rule list != PALM rule on pheno"
    assert not (rule & tum)

    # §3 myeloid flag and ambient level
    ex = pd.read_csv(f"{Q}/private/expr.tsv", sep="\t").set_index("cell16")
    assert not set(M) & set(gene_of), "marker set overlaps target genes"
    mk = [g for g in M if g in ex.columns]
    frac = ex[mk].sum(axis=1) / ex["nCount_RNA"]
    tum_med = float(frac.reindex(list(tum)).dropna().median())
    flag = {th: {b for b in rule if b in frac.index and frac[b] >= th * tum_med} for th in (0.05, 0.10, 0.20)}
    clean = rule - flag[0.10]

    sets = {
        "NEG_prod": neg_prod, "NEG_rule": rule, "NEG_clean": clean,
        "NEG_clean_0.05": rule - flag[0.05], "NEG_clean_0.20": rule - flag[0.20],
        "NEG_rule_tme": {b for b in rule if ph.loc[b, "ct"] == "TME"},
        "PROD_absent": {b for b in neg_prod if b not in ph.index},
        "PROD_myeloid": {b for b in neg_prod if b in ph.index and ph.loc[b, "aggregated_ct"] not in LYMPH},
        "PROD_only": neg_prod - rule, "RULE_only": rule - neg_prod,
        "TUM": tum, "TUM84": tum84,
    }
    for base in ("NEG_rule", "NEG_clean"):
        for lin in ("T", "B", "NK"):
            sets[f"{base}_{lin}"] = {b for b in sets[base] if LYMPH[ph.loc[b, "aggregated_ct"]] == lin}
    # X_: exploratory, added after the smoke run (not in prespec.md): rule negatives by aggregated_ct x compartment
    for act in LYMPH:
        for comp, test in (("tme", lambda c: c == "TME"), ("nontme", lambda c: c != "TME")):
            sets[f"X_{act}_{comp}"] = {b for b in rule if ph.loc[b, "aggregated_ct"] == act and test(ph.loc[b, "ct"])}
    sets["X_NEG_rule_nontme"] = {b for b in rule if ph.loc[b, "ct"] != "TME"}
    sets["X_flagged_0.10"] = flag[0.10]
    frames = {k: cells[cells["bc"].isin(v)] for k, v in sets.items()}
    summary = dict(n_cells={k: len(v) for k, v in sets.items()},
                   n_cells_in_run={k: int(f["bc"].nunique()) for k, f in frames.items()},
                   flagged={str(k): len(v) for k, v in flag.items()}, marker_genes_found=len(mk),
                   tum_median_fM=tum_med)

    # reproduce the frozen c_s
    d89, tg89 = C.load(S)[:2]
    frozen = {T: C.target_stats(d89, tg89, T)["c_s"] for T in tg.index}
    pp = L.pooled(frames["NEG_prod"][frames["NEG_prod"]["bc"].isin(qc_prod)])
    for T, c in frozen.items():
        assert abs(pp.loc[T, "c"] - c) < 1e-12, f"{T}: c(NEG_prod) {pp.loc[T, 'c']} != frozen {c}"
    summary["frozen_c_s_reproduced"] = True

    # §4 pooled c with bootstrap CIs, plus check-3 contrasts, one bootstrap per negative set (paired with TUM)
    Ts = sorted(tg.index, key=lambda t: int(t[1:]))
    rows, rho_rows = [], []
    for k in [s for s in sets if s != "TUM"]:
        def fn(s, k=k):
            neg, tp = L.pooled(s["neg"]).reindex(Ts), L.pooled(s["tum"]).reindex(Ts)
            out = {f"c|{T}": neg.loc[T, "c"] for T in Ts}
            out.update({f"q|{T}": tp.loc[T, "c"] for T in Ts})
            out["c|TRUNK"] = neg.loc[TRUNK, "m"].sum() / max(1, neg.loc[TRUNK, "n"].sum())
            kt = L.kappa(neg.fillna(0), tp, TRUNK)
            for T in FOCUS + ["T11"]:
                out[f"rho|{T}"] = (neg.loc[T, "c"] / tp.loc[T, "c"]) / kt if kt > 0 and tp.loc[T, "c"] > 0 else np.nan
            out["kappa_TRUNK"] = kt
            return out
        ci = L.boot_ci({"neg": frames[k], "tum": frames["TUM"]}, fn, B=B_BOOT, seed=171)
        negp = L.pooled(frames[k]).reindex(Ts).fillna(0)
        for T in Ts + ["TRUNK"]:
            n = int(negp.loc[TRUNK, "n"].sum()) if T == "TRUNK" else int(negp.loc[T, "n"])
            m = int(negp.loc[TRUNK, "m"].sum()) if T == "TRUNK" else int(negp.loc[T, "m"])
            r = ci.loc[f"c|{T}"]
            rows.append(dict(set=k, T=T, m=m, n=n, c=r["est"], lo=r["lo"], hi=r["hi"], too_few=n < MIN_MOL))
        for key in ["kappa_TRUNK"] + [f"rho|{T}" for T in FOCUS + ["T11"]]:
            r = ci.loc[key]
            rho_rows.append(dict(set=k, quantity=key, est=r["est"], lo=r["lo"], hi=r["hi"]))
    cby = pd.DataFrame(rows)
    tq = L.pooled(frames["TUM"]).reindex(Ts).fillna(0)
    cby = pd.concat([cby, pd.DataFrame([dict(set="TUM_q", T=T, m=int(tq.loc[T, "m"]), n=int(tq.loc[T, "n"]),
                                             c=tq.loc[T, "c"], too_few=tq.loc[T, "n"] < MIN_TUM) for T in Ts])])
    cby.to_csv(f"{OUT}/c_by_set.tsv", sep="\t", index=False)
    rho = pd.DataFrame(rho_rows)
    rho.to_csv(f"{OUT}/rho.tsv", sep="\t", index=False)

    # check 2: lineage homogeneity, list and misannotation criteria
    lin_rows = []
    for base in ("NEG_rule", "NEG_clean"):
        f = frames[base].assign(lin=lambda x: x["bc"].map(lambda b: LYMPH[ph.loc[b, "aggregated_ct"]]))
        for T in Ts:
            g = f[(f["T"] == T) & ((f["MUT"] + f["WT"]) > 0)]
            ok = int(((g["MUT"] + g["WT"]).groupby(g["lin"]).sum() >= MIN_MOL).sum())
            if ok < 2:
                continue
            x, p = L.lineage_perm(g, B=B_PERM, seed=1712)
            lin_rows.append(dict(set=base, T=T, chi2=x, p=p, lineages_ge20=int(ok)))
    lin = pd.DataFrame(lin_rows, columns=["set", "T", "chi2", "p", "lineages_ge20"])
    if len(lin):
        lin["p_holm"] = np.concatenate([holm(g["p"].values) for _, g in lin.groupby("set", sort=False)])
    lin.to_csv(f"{OUT}/lineage_tests.tsv", sep="\t", index=False)

    def ctr(k):
        r = cby[(cby["set"] == k) & (cby["T"] == "TRUNK")].iloc[0]
        return r["c"], r["hi"]
    cp, _ = ctr("NEG_prod"); cr, cr_hi = ctr("NEG_rule"); cc, cc_hi = ctr("NEG_clean")
    crit = dict(list_artefact=bool(cr <= 0.5 * cp and cr_hi < cp),
                misannotation=bool(cc <= 0.5 * cr and cc_hi < cr),
                c_TRUNK=dict(NEG_prod=cp, NEG_rule=cr, NEG_clean=cc))

    # check 3a: proportionality on NEG_clean vs TUM
    ncp = L.pooled(frames["NEG_clean"]).reindex(Ts).fillna(0)
    inc = [T for T in Ts if ncp.loc[T, "n"] >= MIN_MOL and tq.loc[T, "n"] >= MIN_TUM]
    prop = L.prop_test(frames["NEG_clean"], frames["TUM"], inc) if len(inc) >= 2 else {}
    prop["targets"] = inc
    prop["r_t"] = {T: (ncp.loc[T, "c"] / tq.loc[T, "c"]) if tq.loc[T, "c"] > 0 else None for T in inc}

    # check 3b: expression-aware ambient prediction
    def rel(g, a, b):
        x = ex[g] / ex["nCount_RNA"]
        return float(x.reindex(list(a)).dropna().mean() / x.reindex(list(b)).dropna().mean())
    e_strict = {g: rel(g, clean, tum) for g in STRICT if g in ex.columns}
    fin = [v for v in e_strict.values() if np.isfinite(v)]
    k0 = float(np.median(fin)) if fin else np.nan
    exp_rows = []
    for T in Ts:
        g = gene_of[T]
        e = rel(g, clean, tum) if g in ex.columns else np.nan
        pred = tq.loc[T, "c"] * min(1.0, k0 / e) if np.isfinite(k0) and np.isfinite(e) and e > 0 else np.nan
        exp_rows.append(dict(T=T, e_t=e, q_t=tq.loc[T, "c"], c_pred=pred, c_obs=ncp.loc[T, "c"], n_obs=int(ncp.loc[T, "n"]),
                             obs_over_pred=ncp.loc[T, "c"] / pred if pred and pred > 0 else np.nan))
    expt = pd.DataFrame(exp_rows)
    tr = expt.set_index("T").loc[TRUNK]
    expd = dict(kappa0=k0, kappa0_genes_finite=len(fin), kappa0_genes_n=len(e_strict),
                trunk_obs_over_pred=None)
    den = float((ncp.loc[TRUNK, "n"] * tr["c_pred"]).sum())
    if np.isfinite(den) and den > 0:
        expd["trunk_obs_over_pred"] = float(ncp.loc[TRUNK, "m"].sum()) / den
    expt.to_csv(f"{OUT}/expression_aware.tsv", sep="\t", index=False)

    # check 4: overdispersion in NEG_clean
    od_rows = []
    f = frames["NEG_clean"].assign(n=lambda x: x["MUT"] + x["WT"])
    for T in Ts:
        g = f[(f["T"] == T) & (f["n"] >= 2)]
        if len(g) < 10 or g["MUT"].sum() == 0:
            continue
        x, p = L.overdisp(g["MUT"].values, g["n"].values, B=B_OD, seed=1714)
        c = g["MUT"].sum() / g["n"].sum()
        pw = L.overdisp_power(g["n"].values, c, a=0.347, sims=SIMS, B=B_POW, seed=1715)
        od_rows.append(dict(T=T, cells_n_ge2=len(g), c=c, X=x, df=len(g) - 1, p=p, power_carrier=pw))
    od = pd.DataFrame(od_rows, columns=["T", "cells_n_ge2", "c", "X", "df", "p", "power_carrier"])
    od["p_holm"] = holm(od["p"].values) if len(od) else []
    od.to_csv(f"{OUT}/overdispersion.tsv", sep="\t", index=False)

    # check 5: co-occurrence in NEG_clean (exploratory)
    co = {T: L.cooc(frames["NEG_clean"], T, TRUNK) for T in FOCUS}

    # check 1: WES normal
    wes = json.load(open(f"{Q}/private/wes.json"))  # {"vcf": T/N VCF path, "normal": sample, "tumour": sample}
    vcf = wes["vcf"]
    recs = []
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f_ = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                ni = f_.index(wes["normal"]); ti = f_.index(wes["tumour"]); continue
            fmt = f_[8].split(":")
            ad_n = [int(x) for x in f_[ni].split(":")[fmt.index("AD")].split(",")]
            ad_t = [int(x) for x in f_[ti].split(":")[fmt.index("AD")].split(",")]
            recs.append((f_[0], int(f_[1]), f_[3], f_[4], f_[6], ad_n, ad_t))
    nrows = []
    for T in Ts:
        ch, pos, ref, alt = tg.loc[T, "target_id"].replace(">", ":").split(":")
        pos = int(pos)
        cand = [r for r in recs if r[0] == ch and abs(r[1] - pos) <= 2 and "," not in r[3]]
        exact = [r for r in cand if r[2] == ref and r[3] == alt]
        r = (exact or sorted(cand, key=lambda r: abs(r[1] - pos)) or [None])[0]
        if r is None:
            nrows.append(dict(T=T, found=False)); continue
        k, N = r[5][1], sum(r[5][:2])
        nrows.append(dict(T=T, found=True, exact=bool(exact), normal_alt=k, normal_depth=N,
                          normal_vaf=k / N if N else np.nan, tumour_alt=r[6][1], tumour_depth=sum(r[6][:2]),
                          tumour_vaf=r[6][1] / sum(r[6][:2]) if sum(r[6][:2]) else np.nan,
                          p_vs_eps=float(binom.sf(k - 1, N, EPS)) if N else np.nan))
    nor = pd.DataFrame(nrows)
    foc = nor["T"].isin(FOCUS)
    nor.loc[foc, "p_holm_focus"] = holm(nor.loc[foc, "p_vs_eps"].values)
    nor.to_csv(f"{OUT}/normal.tsv", sep="\t", index=False)

    res = dict(summary=summary, criteria=crit, prop=prop, expression=expd, cooc=co, eps=EPS, quick=QUICK,
               B=dict(boot=B_BOOT, perm=B_PERM, od=B_OD, sims=SIMS))
    with open(f"{OUT}/result.json", "w") as fh:
        # NaN / Infinity are not JSON: write them as null
        fh.write(json.dumps(res, indent=1, default=float).replace("-Infinity", "null")
                 .replace("Infinity", "null").replace("NaN", "null"))
    print(json.dumps(res, indent=1, default=float))
    with pd.option_context("display.width", 200, "display.max_rows", 400):
        for name, t in [("c_by_set", cby), ("rho", rho), ("lineage", lin), ("overdisp", od), ("expr", expt),
                        ("normal", nor)]:
            print(f"== {name}\n{t.to_string(index=False)}")
    print("RUN171_OK", file=sys.stderr)


if __name__ == "__main__":
    main()
