"""#170 Stage B: validation gates (decisions-166 §6), before any fit of an eligible target.

  gates.py gate1 <task>   simulation at the eligible target's real depths (array: target x scenario x delta x chunk)
  gates.py gate1_collect  type I, coverage and power per scenario
  gates.py gate2          clonal SNV positive control(s) of each patient with an eligible target
  gates.py gate3          negative-control pseudo-state on a held-out split, at each eligible target
Never reads genotype split by state at an eligible target.
"""
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

import cf_const as K
import cf_data as D
import cf_lib as L

CHUNK = 250
SCENARIOS = ["correct", "rho_x0.5", "rho_x2", "c_x1.66", "c_by_state", "a_drift_f0.5"]


def load_tab(S, T):
    z = np.load(f"{D.PRIV}/tabs/{S}_{T}.npz")
    return L.Tab(m=z["m"], n=z["n"], s=z["s"], w=z["w"]), [str(x) for x in z["states"]]


def stage_a():
    return pd.read_csv(f"{D.PRIV}/stageA_full.tsv", sep="\t")


def eligible():
    a = stage_a()
    return a[a["status"] == "eligible"].reset_index(drop=True)


def depths(tab):
    m, n, s = L._tumour_cells(tab)
    t = tab.s == L.NEG
    return n, s, np.repeat(tab.n[t], np.round(tab.w[t]).astype(np.int64))


def scenario_params(sc, delta, f0, a, e, rho, Kst):
    """True parameters of one simulation scenario. The fit always uses the nominal rho and the joint e."""
    f0 = 0.5 if sc == "a_drift_f0.5" else f0
    f = np.full(Kst, f0)
    f[0], f[1] = f0 + delta / 2, f0 - delta / 2          # states 0 and 1 = the two largest (stage A order)
    f = np.clip(f, 0, 1)
    p = dict(f=f, a=a, e=e, rho_sim=rho, e_tum=None, a_state=None)
    if sc == "rho_x0.5":
        p["rho_sim"] = rho * 0.5
    elif sc == "rho_x2":
        p["rho_sim"] = min(rho * 2, L.RHO_MAX)
    elif sc == "c_x1.66":
        p["e_tum"] = np.full(Kst, e * K.C_RELAXED_FACTOR)
    elif sc == "c_by_state":
        p["e_tum"] = np.array([e * (0.5 if k % 2 == 0 else 1.5) for k in range(Kst)])
    elif sc == "a_drift_f0.5":
        p["a_state"] = np.clip(np.array([a + (0.1 if k % 2 == 0 else -0.1) for k in range(Kst)]), 0.01, 0.999)
    return p


def one_sim(n, s, neg_n, p, rho_fit, rng, perms=K.SIM_PERMS):
    sim = L.aggregate(L.simulate(n, s, neg_n, f=p["f"], a=p["a"], e=p["e"], rho=p["rho_sim"], rng=rng,
                                 e_tum=p["e_tum"], a_state=p["a_state"]))
    st = (p["f"], p["a"], p["e"])
    null = L.fit(sim, rho_fit, shared=True, start=(np.full(len(p["f"]), p["f"].mean()), p["a"], p["e"]))
    pv = L.perm_test(sim, null["a"], null["e"], rho_fit, perms, rng, cap=K.DEPTH_CAP)["p"]
    full = L.fit(sim, rho_fit, start=st)
    cov = []
    for k in range(len(p["f"])):
        lo, hi, edge = L.profile_ci(sim, rho_fit, ("f", k), mle=full)
        cov.append((lo <= p["f"][k] <= hi, edge))
    return pv, full["f"], cov


def gate1_jobs():
    el = eligible()
    jobs = []
    for i, r in el.iterrows():
        Kst = len(r["qual_states"].split(","))
        for sc, dl in itertools.product(SCENARIOS, K.GATE1_DELTAS):
            for ch in range(K.GATE1_SIMS // CHUNK):
                jobs.append(dict(sample=r["sample"], T=r["T"], scenario=sc, delta=dl, chunk=ch, f0=r["f0"],
                                 a=r["a"], e=r["e"], rho=r["rho"], K=Kst))
    return pd.DataFrame(jobs)


def gate1(task):
    j = gate1_jobs().iloc[task]
    tab, states = load_tab(j["sample"], j["T"])
    n, s, neg_n = depths(tab)
    p = scenario_params(j["scenario"], j["delta"], j["f0"], j["a"], j["e"], j["rho"], int(j["K"]))
    rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["gate1"], task]))
    rows = []
    for i in range(CHUNK):
        pv, fh, cov = one_sim(n, s, neg_n, p, j["rho"], rng)
        rows.append(dict(sample=j["sample"], T=j["T"], scenario=j["scenario"], delta=j["delta"], chunk=int(j["chunk"]),
                         sim=i, p=pv, **{f"f_hat{k}": fh[k] for k in range(len(fh))},
                         **{f"f_true{k}": p["f"][k] for k in range(len(fh))},
                         **{f"cov{k}": c for k, (c, _) in enumerate(cov)},
                         **{f"edge{k}": e for k, (_, e) in enumerate(cov)}))
    os.makedirs(f"{D.OUT}/gate1", exist_ok=True)
    pd.DataFrame(rows).to_csv(f"{D.OUT}/gate1/part_{task:05d}.tsv", sep="\t", index=False)


def gate1_collect():
    jobs = gate1_jobs()
    parts = sorted(os.listdir(f"{D.OUT}/gate1"))
    assert len(parts) == len(jobs), f"gate1 parts {len(parts)} != jobs {len(jobs)}"
    d = pd.concat([pd.read_csv(f"{D.OUT}/gate1/{p}", sep="\t") for p in parts])
    covc = [c for c in d.columns if c.startswith("cov")]
    edgec = [c for c in d.columns if c.startswith("edge")]
    d["cov_all"] = d[covc].all(axis=1)
    g = d.groupby(["sample", "T", "scenario", "delta"])
    out = g.agg(nsim=("p", "size"), reject=("p", lambda x: float(np.mean(x <= K.ALPHA))),
                **{f"coverage_{c[3:]}": (c, "mean") for c in covc},
                coverage_joint=("cov_all", "mean"),
                **{f"boundary_{c[4:]}": (c, "mean") for c in edgec}).reset_index()
    out.to_csv(f"{D.OUT}/gate1_summary.tsv", sep="\t", index=False)
    verdict = []
    for (S, T), o in out.groupby(["sample", "T"]):
        corr = o[o["scenario"] == "correct"]
        t1 = float(corr.loc[corr["delta"] == 0, "reject"].iloc[0])
        covmin = float(corr[[c for c in corr.columns if c.startswith("coverage_") and c != "coverage_joint"]].min().min())
        mis_t1 = o[(o["delta"] == 0) & (o["scenario"] != "correct")].set_index("scenario")["reject"].to_dict()
        verdict.append(dict(sample=S, T=T, type1_correct=t1, coverage_min_correct=covmin,
                            pass_=bool(t1 <= K.GATE1_TYPE1_MAX and covmin >= K.GATE1_COVERAGE_MIN),
                            misspecified_type1=mis_t1,
                            not_robust_to=[k for k, v in mis_t1.items() if v > K.GATE1_TYPE1_MAX]))
    json.dump(verdict, open(f"{D.OUT}/gate1_verdict.json", "w"), indent=1)
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(out.to_string(index=False), file=sys.stderr)
    print(json.dumps(verdict, indent=1), file=sys.stderr)


def _tab_states(c, T, states):
    return L.aggregate(D.target_tab(c, T, states))


def gate2():
    """Positive control: clonal SNV, non-flagged null. Pass = permutation p > 0.05 and every per-state CI covers 1."""
    a = stage_a()
    pats = set(eligible()["sample"])
    rows = []
    for _, r in a[a["pos_control"] & a["sample"].isin(pats)].iterrows():
        tab, states = load_tab(r["sample"], r["T"])
        rho = r["rho"]
        null = L.fit(tab, rho, shared=True)
        rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["perm"], 2, int(r["T"][1:])]))
        pt = L.perm_test(tab, null["a"], null["e"], rho, K.B_PERM, rng, cap=K.DEPTH_CAP)
        full = L.fit(tab, rho)
        cis = L.state_cis(tab, rho, np.random.default_rng(np.random.SeedSequence([K.SEEDS["ci_boot"], 2, int(r["T"][1:])])),
                          K.B_CI_BOOT, mle=full)
        covers = all(ci["hi"] >= 0.999 for ci in cis)
        rows.append(dict(sample=r["sample"], T=r["T"], states=",".join(states), p_perm=pt["p"], T_stat=pt["T"],
                         a=full["a"], e=full["e"], pool_f=null["f"][0],
                         **{f"f_{states[k]}": ci["f"] for k, ci in enumerate(cis)},
                         **{f"lo_{states[k]}": ci["lo"] for k, ci in enumerate(cis)},
                         **{f"hi_{states[k]}": ci["hi"] for k, ci in enumerate(cis)},
                         **{f"ci_{states[k]}": ci["method"] for k, ci in enumerate(cis)},
                         gate2_pass=bool(pt["p"] > K.ALPHA and covers)))
    out = pd.DataFrame(rows)
    out.to_csv(f"{D.OUT}/gate2.tsv", sep="\t", index=False)
    print(out.T.to_string(), file=sys.stderr)


def gate3():
    """Negative-control pseudo-state: the target's negatives split 50/50 by cell (seeded); one half stays the
    f = 0 state, the other half is a pseudo-state with free f. Pass = upper 95 % bound of its f <= 0.10.
    The tumour cells enter pooled (one shared f), so no genotype-by-state split is read."""
    rows = []
    for _, r in eligible().iterrows():
        S, T = r["sample"], r["T"]
        c, _ = D.cells(S)
        ng = c[(c["T"] == T) & (c["set"] == "neg")].reset_index(drop=True)
        tu = c[(c["T"] == T) & (c["set"] == "leuk") & c["state"].isin(r["qual_states"].split(","))]
        rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["gate3_split"], int(T[1:])]))
        held = rng.permutation(len(ng)) < len(ng) // 2
        tab = L.aggregate(L.Tab(m=np.r_[tu["m"].values, ng["m"].values[held], ng["m"].values[~held]],
                                n=np.r_[tu["n"].values, ng["n"].values[held], ng["n"].values[~held]],
                                s=np.r_[np.zeros(len(tu), int), np.ones(held.sum(), int), np.full((~held).sum(), L.NEG)]))
        full = L.fit(tab, r["rho"])
        cis = L.state_cis(tab, r["rho"], np.random.default_rng(np.random.SeedSequence([K.SEEDS["ci_boot"], 3, int(T[1:])])),
                          K.B_CI_BOOT, mle=full)
        ps = cis[1]
        rows.append(dict(sample=S, T=T, neg_cells=len(ng), pseudo_cells=int(held.sum()), pseudo_umis=int(ng["n"].values[held].sum()),
                         pseudo_mut=int(ng["m"].values[held].sum()), ref_neg_umis=int(ng["n"].values[~held].sum()),
                         ref_neg_mut=int(ng["m"].values[~held].sum()), a=full["a"], e=full["e"],
                         f_pseudo=ps["f"], lo=ps["lo"], hi=ps["hi"], ci=ps["method"],
                         gate3_pass=bool(ps["hi"] <= K.GATE3_F_UB_MAX)))
    out = pd.DataFrame(rows)
    out.to_csv(f"{D.OUT}/gate3.tsv", sep="\t", index=False)
    print(out.T.to_string(), file=sys.stderr)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "gate1":
        gate1(int(sys.argv[2]) if len(sys.argv) > 2 else int(os.environ.get("SLURM_ARRAY_TASK_ID", "0")))
    elif cmd == "gate1_jobs":
        print(len(gate1_jobs()))
    elif cmd == "gate1_collect":
        gate1_collect()
    elif cmd == "gate2":
        gate2()
    elif cmd == "gate3":
        gate3()
