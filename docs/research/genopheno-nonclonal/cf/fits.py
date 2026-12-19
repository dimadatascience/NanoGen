"""#170 Stage C: carrier fraction by cell state at the frozen markers (decisions-166 §3-§5, §7).

  fits.py primary              per marker: permutation test (primary), f_s with CIs, delta f, equivalence; Holm
  fits.py boot <task>          parametric-bootstrap draws (secondary), array over marker x chunk
  fits.py boot_collect         secondary p per marker
  fits.py sens                 sensitivities (decisions-166 §4.5), each labelled robust / not robust
  fits.py louvain              descriptive: the same model over genotype-blind Louvain clusters (not in Holm)
A patient whose gate 2 or gate 3 failed is not fitted (decisions-166 §6); gate 1 must have passed.
"""
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

import cf_const as K
import cf_data as D
import cf_lib as L
import gates as G

BOOT_CHUNK = 100
SENS_PERMS = 2000


def markers():
    """Frozen markers with their gate status. Returns rows with fit_allowed and the reason."""
    a = G.stage_a()
    m = a[a["marker"] == True].reset_index(drop=True)  # noqa: E712
    g1 = {(v["sample"], v["T"]): v for v in json.load(open(f"{D.OUT}/gate1_verdict.json"))}
    g2 = pd.read_csv(f"{D.OUT}/gate2.tsv", sep="\t") if os.path.getsize(f"{D.OUT}/gate2.tsv") > 1 else pd.DataFrame()
    g3 = pd.read_csv(f"{D.OUT}/gate3.tsv", sep="\t")
    rows = []
    for _, r in m.iterrows():
        S, T = r["sample"], r["T"]
        reasons = []
        if not g1[(S, T)]["pass_"]:
            reasons.append("gate 1 failed (revision needed)")
        pc = g2[g2["sample"] == S] if len(g2) else g2
        if len(pc) and not pc["gate2_pass"].all():
            reasons.append("gate 2 failed")
        if not g3[(g3["sample"] == S) & (g3["T"] == T)]["gate3_pass"].all():
            reasons.append("gate 3 failed")
        rows.append(dict(r, fit_allowed=not reasons, stop_reason="; ".join(reasons),
                         positive_control="yes" if len(pc) else "none (labelled)",
                         not_robust_to_sim=",".join(g1[(S, T)]["not_robust_to"])))
    return pd.DataFrame(rows)


def delta_rows(f, boot, states):
    out = []
    for i, j in itertools.combinations(range(len(f)), 2):
        d = f[i] - f[j]
        bd = boot[:, i] - boot[:, j]
        q90 = np.nanpercentile(bd, [5, 95]); q95 = np.nanpercentile(bd, [2.5, 97.5])
        out.append(dict(pair=f"{states[i]}-{states[j]}", delta=d, lo90=q90[0], hi90=q90[1], lo95=q95[0], hi95=q95[1],
                        equivalent=bool(q90[0] >= -K.EQUIV_BOUND and q90[1] <= K.EQUIV_BOUND)))
    return out


def fit_one(tab, rho, states, seed_key, B_perm, ci=True, fix_e=None):
    null = L.fit(tab, rho, shared=True, fix_e=fix_e)
    pt = L.perm_test(tab, null["a"], null["e"], rho, B_perm,
                     np.random.default_rng(np.random.SeedSequence([K.SEEDS["perm"], *seed_key])), cap=K.DEPTH_CAP)
    full = L.fit(tab, rho, fix_e=fix_e)
    res = dict(p_perm=pt["p"], T_stat=pt["T"], a=full["a"], e=full["e"], pool_f=float(null["f"][0]),
               f=list(map(float, full["f"])))
    if ci:
        rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["ci_boot"], *seed_key]))
        res["cis"] = L.state_cis(tab, rho, rng, K.B_CI_BOOT, mle=full)
        boot = L.boot_f(tab, rho, rng, K.B_CI_BOOT, full)
        res["deltas"] = delta_rows(full["f"], boot, states)
    return res


def primary():
    mk = markers()
    rows, deltas = [], []
    for i, r in mk.iterrows():
        S, T = r["sample"], r["T"]
        base = dict(sample=S, T=T, driver=r["driver"], subclone=r["subclone"], fit_allowed=r["fit_allowed"],
                    stop_reason=r["stop_reason"], positive_control=r["positive_control"],
                    not_robust_to_sim=r["not_robust_to_sim"])
        if not r["fit_allowed"]:
            rows.append(base); continue
        tab, states = G.load_tab(S, T)
        res = fit_one(tab, r["rho"], states, (1, i), K.B_PERM)
        base.update(states=",".join(states), p_perm=res["p_perm"], T_stat=res["T_stat"], a=res["a"], e=res["e"],
                    pool_f=res["pool_f"])
        for k, ci in enumerate(res["cis"]):
            base.update({f"f_{states[k]}": ci["f"], f"lo_{states[k]}": ci["lo"], f"hi_{states[k]}": ci["hi"],
                         f"ci_{states[k]}": ci["method"]})
        rows.append(base)
        deltas += [dict(sample=S, T=T, **d) for d in res["deltas"]]
    out = pd.DataFrame(rows)
    fitted = out["fit_allowed"]
    if fitted.any():
        rej, padj = L.holm(out.loc[fitted, "p_perm"].values, K.HOLM_ALPHA)
        out.loc[fitted, "p_holm"] = padj
        out.loc[fitted, "reject_holm"] = rej
    out.to_csv(f"{D.OUT}/fits_primary.tsv", sep="\t", index=False)
    pd.DataFrame(deltas).to_csv(f"{D.OUT}/fits_delta.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        print(out.T.to_string(), file=sys.stderr)
        print(pd.DataFrame(deltas).to_string(index=False), file=sys.stderr)


def boot_jobs():
    mk = markers()
    mk = mk[mk["fit_allowed"]]
    return [(r["sample"], r["T"], r["rho"], ch) for _, r in mk.iterrows() for ch in range(K.B_BOOT // BOOT_CHUNK)]


def boot(task):
    S, T, rho, ch = boot_jobs()[task]
    tab, _ = G.load_tab(S, T)
    null = L.fit(tab, rho, shared=True)
    rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["boot"], task]))
    Tb = L.boot_draws(tab, rho, null, rng, BOOT_CHUNK)
    os.makedirs(f"{D.OUT}/boot", exist_ok=True)
    pd.DataFrame(dict(sample=S, T=T, chunk=ch, T_boot=Tb)).to_csv(f"{D.OUT}/boot/part_{task:05d}.tsv", sep="\t", index=False)


def boot_collect():
    jobs = boot_jobs()
    parts = sorted(os.listdir(f"{D.OUT}/boot"))
    assert len(parts) == len(jobs), f"boot parts {len(parts)} != jobs {len(jobs)}"
    d = pd.concat([pd.read_csv(f"{D.OUT}/boot/{p}", sep="\t") for p in parts])
    pr = pd.read_csv(f"{D.OUT}/fits_primary.tsv", sep="\t")
    rows = []
    for (S, T), g in d.groupby(["sample", "T"]):
        Tobs = float(pr[(pr["sample"] == S) & (pr["T"] == T)]["T_stat"].iloc[0])
        rows.append(dict(sample=S, T=T, B=len(g), T_stat=Tobs,
                         p_boot=float((1 + np.sum(g["T_boot"].values >= Tobs - 1e-9)) / (1 + len(g)))))
    pd.DataFrame(rows).to_csv(f"{D.OUT}/fits_boot.tsv", sep="\t", index=False)
    print(pd.DataFrame(rows).to_string(index=False), file=sys.stderr)


def _ambient_tab(S, T, states, rho):
    c, _ = D.cells(S)
    nc = pd.read_csv(f"{D.PRIV}/ncount_{S}.tsv", sep="\t")
    nmap = dict(zip(nc["cell16"], nc["nCount"]))
    t = c[(c["T"] == T) & (c["set"] == "leuk") & c["state"].isin(states)].copy()
    ng = c[(c["T"] == T) & (c["set"] == "neg")]
    t["nc"] = t["bc"].map(nmap)
    med = float(np.nanmedian(t["nc"]))
    dec = pd.qcut(t["nc"].fillna(med), 10, labels=False, duplicates="drop")
    mult = (med / t["nc"].fillna(med).groupby(dec).transform("median")).values   # ambient share ~ 1 / nCount
    si = t["state"].map({s: i for i, s in enumerate(states)}).values
    return L.aggregate(L.Tab(m=np.r_[t["m"].values, ng["m"].values], n=np.r_[t["n"].values, ng["n"].values],
                             s=np.r_[si, np.full(len(ng), L.NEG)], emult=np.r_[mult, np.ones(len(ng))]))


def sens():
    mk = markers()
    a = G.stage_a()
    rhos = pd.read_csv(f"{D.OUT}/rho.tsv", sep="\t").set_index("sample")
    pr = pd.read_csv(f"{D.OUT}/fits_primary.tsv", sep="\t")
    dl = pd.read_csv(f"{D.OUT}/fits_delta.tsv", sep="\t")
    rows = []
    for i, r in mk[mk["fit_allowed"]].iterrows():
        S, T = r["sample"], r["T"]
        tab, states = G.load_tab(S, T)
        rho = r["rho"]
        P_s, c_s = float(r["P_s"]), float(r["c_s"])
        x_s = int(round(c_s * r["neg_umis"]))
        c_ub = float(beta_dist.ppf(0.95, x_s + 1, r["neg_umis"] - x_s)) if r["neg_umis"] > 0 else 1.0
        p0 = pr[(pr["sample"] == S) & (pr["T"] == T)].iloc[0]
        d0 = dl[(dl["sample"] == S) & (dl["T"] == T)]["delta"].values
        prim_rej = bool(p0["p_perm"] <= K.ALPHA)
        variants = [("point c_s", dict(tab=tab, rho=rho, fix_e=min(0.499, P_s + c_s))),
                    ("c_ub", dict(tab=tab, rho=rho, fix_e=min(0.499, P_s + c_ub))),
                    ("c x 1.66", dict(tab=tab, rho=rho, fix_e=min(0.499, P_s + K.C_RELAXED_FACTOR * c_s))),
                    ("ambient c ~ 1/nCount", dict(tab=_ambient_tab(S, T, states, rho), rho=rho, fix_e=None)),
                    ("rho q25", dict(tab=tab, rho=float(rhos.loc[S, "rho_q25"]), fix_e=None)),
                    ("rho q75", dict(tab=tab, rho=float(rhos.loc[S, "rho_q75"]), fix_e=None))]
        for j, (name, v) in enumerate(variants):
            res = fit_one(v["tab"], v["rho"], states, (7, i, j), SENS_PERMS, ci=False, fix_e=v["fix_e"])
            f = np.array(res["f"])
            dd = [f[x] - f[y] for x, y in itertools.combinations(range(len(f)), 2)]
            robust = (res["p_perm"] <= K.ALPHA) == prim_rej and all(np.sign(x) == np.sign(y) for x, y in zip(dd, d0))
            rows.append(dict(sample=S, T=T, sensitivity=name, rho=v["rho"], e=res["e"], a=res["a"], p_perm=res["p_perm"],
                             **{f"f_{states[k]}": f[k] for k in range(len(f))}, delta=";".join(f"{x:.3f}" for x in dd),
                             robust=robust))
        # a free per state: each state fitted alone with the negatives (own a, e); estimates only
        fs = []
        for k, st in enumerate(states):
            sub = L.Tab(m=tab.m[(tab.s == k) | (tab.s == L.NEG)], n=tab.n[(tab.s == k) | (tab.s == L.NEG)],
                        s=np.where(tab.s[(tab.s == k) | (tab.s == L.NEG)] == L.NEG, L.NEG, 0),
                        w=tab.w[(tab.s == k) | (tab.s == L.NEG)])
            fr = L.fit(sub, rho)
            fs.append((st, float(fr["f"][0]), fr["a"]))
        dd = [fs[x][1] - fs[y][1] for x, y in itertools.combinations(range(len(fs)), 2)]
        rows.append(dict(sample=S, T=T, sensitivity="a free per state", rho=rho,
                         a=";".join(f"{x[2]:.3f}" for x in fs), **{f"f_{x[0]}": x[1] for x in fs},
                         delta=";".join(f"{x:.3f}" for x in dd),
                         robust=all(np.sign(x) == np.sign(y) for x, y in zip(dd, d0))))
        # dilution control: f_s relative to the clonal control's f_s in the same state
        pcs = a[(a["sample"] == S) & a["pos_control"]]
        for _, pc in pcs.iterrows():
            tc, stc = G.load_tab(S, pc["T"])
            if stc != states:
                continue
            fc = L.fit(tc, pc["rho"])["f"]
            rel = np.array(p0[[f"f_{s}" for s in states]].values, dtype=float) / np.maximum(fc, 1e-9)
            dd = [rel[x] - rel[y] for x, y in itertools.combinations(range(len(rel)), 2)]
            rows.append(dict(sample=S, T=T, sensitivity=f"relative to clonal control {pc['T']}", rho=rho,
                             **{f"f_{states[k]}": rel[k] for k in range(len(rel))},
                             **{f"fctl_{states[k]}": fc[k] for k in range(len(fc))},
                             delta=";".join(f"{x:.3f}" for x in dd),
                             robust=all(np.sign(x) == np.sign(y) for x, y in zip(dd, d0))))
    out = pd.DataFrame(rows)
    out.to_csv(f"{D.OUT}/fits_sens.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        print(out.to_string(index=False), file=sys.stderr)


def louvain():
    """Descriptive only: the same model with genotype-blind Louvain clusters (>= 50 covered tumour cells) as
    states. Its p-values never enter Holm."""
    mk = markers()
    rows = []
    for i, r in mk[mk["fit_allowed"]].iterrows():
        S, T = r["sample"], r["T"]
        c, _ = D.cells(S)
        cl = pd.read_csv(f"{D.BASE}/qgp_nonclonal/private/clusters_{S}.tsv", sep="\t", dtype=str)
        c["state"] = c["bc"].map(dict(zip(cl["cell16"], cl["cluster"]))).fillna("")
        t = c[(c["T"] == T) & (c["set"] == "leuk")]
        cnt = t["state"].value_counts()
        states = sorted([s for s, v in cnt.items() if s and v >= K.MIN_STATE_CELLS], key=lambda x: int(x[1:]))
        if len(states) < K.MIN_STATES:
            rows.append(dict(sample=S, T=T, note="< 2 clusters with >= 50 covered cells")); continue
        tab = L.aggregate(D.target_tab(c, T, states))
        res = fit_one(tab, r["rho"], states, (9, i), SENS_PERMS, ci=False)
        rows.append(dict(sample=S, T=T, clusters=",".join(f"{s}:{int(cnt[s])}" for s in states), p_perm=res["p_perm"],
                         a=res["a"], e=res["e"], **{f"f_{states[k]}": res["f"][k] for k in range(len(states))}))
    out = pd.DataFrame(rows)
    out.to_csv(f"{D.OUT}/fits_louvain.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        print(out.T.to_string(), file=sys.stderr)


if __name__ == "__main__":
    cmd = sys.argv[1]
    task = int(sys.argv[2]) if len(sys.argv) > 2 else int(os.environ.get("SLURM_ARRAY_TASK_ID", "0"))
    dict(primary=primary, boot_collect=boot_collect, sens=sens, louvain=louvain,
         boot=lambda: boot(task), boot_jobs=lambda: print(len(boot_jobs())))[cmd]()
