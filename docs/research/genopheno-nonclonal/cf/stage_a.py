"""#170 Stage A: pre-registration addendum inputs. Never splits genotype by state.

Reads depth and cell state per target (covered tumour cells per state), the negative controls, and genotype
counts POOLED over states (gate 4 and the a / e used for power). Usage:
  stage_a.py prep              rho, per-target filters, gate 4, positive-control list, checksums, power jobs
  stage_a.py power <task>      one chunk of the power simulation (array task)
  stage_a.py collect           power per target, eligible list, subclone grouping
Outputs: <Q>/out (aggregate, T-ids only) and <Q>/private (gene symbols, per-cell tabs).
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

CHUNK = 50


def _pc_flag(st):
    return bool(st["flag"])


def prep():
    import common89 as C
    os.makedirs(f"{D.OUT}", exist_ok=True)
    os.makedirs(f"{D.PRIV}/tabs", exist_ok=True)
    drivers = {g.strip() for g in open(f"{D.BASE}/qgp_nonclonal/private/drivers.txt") if g.strip()}
    rho, rho_ref = D.rho_table()
    rho.to_csv(f"{D.OUT}/rho.tsv", sep="\t")
    rho_ref.to_csv(f"{D.OUT}/rho_referent.tsv", sep="\t", index=False)
    rows, jobs = [], []
    for S in K.PATIENTS:
        c, tg = D.cells(S)
        dd, _, _, _ = C.load(S)
        w = D.wes(S)
        r_S = float(rho.loc[S, "rho"])
        for T in sorted(tg.index, key=lambda t: int(t[1:])):
            st = C.target_stats(dd, tg, T)
            vtype = "SNV" if tg.loc[T, "type"] == "SNV" else "indel"
            frozen = bool(w.loc[T, "clonal_frozen"]) if T in w.index else False
            ccf, lo, hi, src = D.ccf_interval(w.loc[T]) if T in w.index else (np.nan, np.nan, np.nan, "none")
            file_lo = pd.to_numeric(w.loc[T].get("ccf_lo"), errors="coerce") if T in w.index else np.nan
            clonal = frozen or (pd.notna(file_lo) and file_lo >= 0.8)   # design.md §2 rule
            cnt = D.state_counts(c, T)
            qual = D.qualifying(cnt)
            negc = c[(c["T"] == T) & (c["set"] == "neg")]
            r = dict(sample=S, T=T, gene=tg.loc[T, "gene"], type=vtype, driver=tg.loc[T, "gene"] in drivers,
                     clonal_frozen=frozen, clonal_rule=clonal, ccf=ccf, ccf_lo=lo, ccf_hi=hi, ccf_src=src,
                     copy_state=str(w.loc[T].get("copy_state")) if T in w.index else "",
                     c_s=st["c_s"], P_s=st["P_s"], null_flag=_pc_flag(st), neg_cells=len(negc),
                     neg_umis=int(negc["n"].sum()), **{f"cov_{s}": cnt[s] for s in K.STATES},
                     qual_states=",".join(qual), rho=r_S)
            # positive control (gate 2) candidates: clonal SNV, non-flagged null, >= 2 qualifying states
            r["pos_control"] = bool(vtype == "SNV" and clonal and not r["null_flag"] and len(qual) >= K.MIN_STATES)
            # eligibility chain
            if (S, T) in K.EXCLUDED_TARGETS:
                r["status"] = "excluded in advance"
            elif clonal:
                r["status"] = "clonal"
            elif pd.isna(ccf):
                r["status"] = "no WES CCF"
            elif len(qual) < K.MIN_STATES:
                r["status"] = f"< {K.MIN_STATES} states with >= {K.MIN_STATE_CELLS} covered tumour cells"
            else:
                r["status"] = "gate 4"
            if r["status"] == "gate 4" or r["pos_control"]:
                tab = L.aggregate(D.target_tab(c, T, qual))
                np.savez(f"{D.PRIV}/tabs/{S}_{T}.npz", m=tab.m, n=tab.n, s=tab.s, w=tab.w, states=np.array(qual))
            if r["status"] == "gate 4":
                mle = L.fit(tab, r_S, shared=True)
                dlo, dhi, _ = L.profile_ci(tab, r_S, "d", shared=True, mle=mle)
                flo, fhi, _ = L.profile_ci(tab, r_S, ("f", 0), shared=True, mle=mle)
                clo = max(0.0, lo if pd.notna(lo) else ccf)
                chi = min(1.0, hi if pd.notna(hi) else ccf)
                consistent = flo <= chi and fhi >= min(clo, chi)
                r.update(pool_f=mle["f"][0], pool_f_lo=flo, pool_f_hi=fhi, a=mle["a"], e=mle["e"],
                         d=mle["a"] - mle["e"], d_lo=dlo, d_hi=dhi, ccf_consistent=consistent,
                         gate4=bool(dlo >= K.MIN_D_LO and consistent))
                if not r["gate4"]:
                    r["status"] = "fails gate 4: " + ("a - e lower bound < 0.15" if dlo < K.MIN_D_LO else
                                                      "pooled f inconsistent with WES CCF")
                else:
                    r["status"] = "power"
                    f0 = float(np.clip(ccf, *K.F0_CLIP))
                    r["f0"] = f0
                    for pi, (s1, s2) in enumerate(itertools.combinations(range(len(qual)), 2)):
                        for ch in range(K.POWER_SIMS // CHUNK):
                            jobs.append(dict(sample=S, T=T, pair=pi, s1=s1, s2=s2, chunk=ch, f0=f0,
                                             a=mle["a"], e=mle["e"], rho=r_S, K=len(qual)))
            rows.append(r)
    full = pd.DataFrame(rows)
    full.to_csv(f"{D.PRIV}/stageA_full.tsv", sep="\t", index=False)
    full.drop(columns=["gene", "copy_state"]).to_csv(f"{D.OUT}/stageA_targets.tsv", sep="\t", index=False)
    pd.DataFrame(jobs).to_csv(f"{D.PRIV}/power_jobs.tsv", sep="\t", index=False)
    print(f"power jobs: {len(jobs)}", file=sys.stderr)
    show = ["sample", "T", "type", "driver", "ccf", "ccf_lo", "ccf_hi"] + [f"cov_{s}" for s in K.STATES] + \
           ["c_s", "status"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(full.loc[full["status"] != "clonal", show].to_string(index=False), file=sys.stderr)
        print(full.loc[full["pos_control"], ["sample", "T", "c_s"] + [f"cov_{s}" for s in K.STATES]].to_string(index=False),
              file=sys.stderr)


def power(task):
    jobs = pd.read_csv(f"{D.PRIV}/power_jobs.tsv", sep="\t")
    j = jobs.iloc[task]
    z = np.load(f"{D.PRIV}/tabs/{j['sample']}_{j['T']}.npz")
    tab = L.Tab(m=z["m"], n=z["n"], s=z["s"], w=z["w"])
    m, n, s = L._tumour_cells(tab)
    t = tab.s == L.NEG
    neg_n = np.repeat(tab.n[t], np.round(tab.w[t]).astype(np.int64))
    f = np.full(int(j["K"]), j["f0"])
    f[int(j["s1"])] = j["f0"] + K.DELTA_F / 2
    f[int(j["s2"])] = j["f0"] - K.DELTA_F / 2
    f = np.clip(f, 0, 1)
    rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["power"], task]))
    rej = 0
    for _ in range(CHUNK):
        sim = L.aggregate(L.simulate(n, s, neg_n, f=f, a=j["a"], e=j["e"], rho=j["rho"], rng=rng))
        nf = L.fit(sim, j["rho"], shared=True, start=(np.full(len(f), j["f0"]), j["a"], j["e"]))
        p = L.perm_test(sim, nf["a"], nf["e"], j["rho"], K.SIM_PERMS, rng, cap=K.DEPTH_CAP)["p"]
        rej += p <= K.ALPHA
    os.makedirs(f"{D.OUT}/power", exist_ok=True)
    pd.DataFrame([dict(sample=j["sample"], T=j["T"], pair=int(j["pair"]), s1=int(j["s1"]), s2=int(j["s2"]),
                       chunk=int(j["chunk"]), nsim=CHUNK, nrej=rej)]).to_csv(
        f"{D.OUT}/power/part_{task:05d}.tsv", sep="\t", index=False)


def collect():
    full = pd.read_csv(f"{D.PRIV}/stageA_full.tsv", sep="\t")
    parts = [pd.read_csv(f"{D.OUT}/power/{p}", sep="\t") for p in sorted(os.listdir(f"{D.OUT}/power"))] \
        if os.path.isdir(f"{D.OUT}/power") else []
    jobs = pd.read_csv(f"{D.PRIV}/power_jobs.tsv", sep="\t") if os.path.getsize(f"{D.PRIV}/power_jobs.tsv") > 1 else pd.DataFrame()
    pw = pd.concat(parts) if parts else pd.DataFrame(columns=["sample", "T", "pair", "s1", "s2", "nsim", "nrej"])
    assert len(pw) == len(jobs), f"power parts {len(pw)} != jobs {len(jobs)}"
    by_pair = pw.groupby(["sample", "T", "pair", "s1", "s2"], as_index=False)[["nsim", "nrej"]].sum()
    by_pair["power"] = by_pair["nrej"] / by_pair["nsim"]
    by_pair.to_csv(f"{D.OUT}/power_pairs.tsv", sep="\t", index=False)
    mp = by_pair.groupby(["sample", "T"])["power"].min()
    full["power_min_pair"] = [mp.get((s, t), np.nan) for s, t in zip(full["sample"], full["T"])]
    is_p = full["status"] == "power"
    full.loc[is_p, "status"] = np.where(full.loc[is_p, "power_min_pair"] >= K.POWER_MIN, "eligible",
                                        "power < 0.8 at delta f 0.2")
    # subclone grouping within a patient: overlapping WES CCF intervals -> one subclone; marker = best powered
    el = full[full["status"] == "eligible"].copy()
    sub = []
    for S, g in el.groupby("sample"):
        g = g.sort_values("power_min_pair", ascending=False)
        groups = []
        for _, r in g.iterrows():
            for grp in groups:
                if any(not (r["ccf_hi"] < o["ccf_lo"] or r["ccf_lo"] > o["ccf_hi"]) for o in grp):
                    grp.append(r); break
            else:
                groups.append([r])
        for i, grp in enumerate(groups):
            for j, r in enumerate(grp):
                sub.append(dict(sample=S, T=r["T"], subclone=f"{S}:S{i + 1}", marker=j == 0,
                                cnv_flag=any(k in str(r["copy_state"]).lower() for k in ("loh", "loss", "del"))))
    sub = pd.DataFrame(sub, columns=["sample", "T", "subclone", "marker", "cnv_flag"])
    full = full.merge(sub, on=["sample", "T"], how="left")
    full.to_csv(f"{D.PRIV}/stageA_full.tsv", sep="\t", index=False)
    full.drop(columns=["gene", "copy_state"]).to_csv(f"{D.OUT}/stageA_targets.tsv", sep="\t", index=False)
    summ = dict(eligible=full.loc[full["status"] == "eligible", ["sample", "T"]].values.tolist(),
                markers=full.loc[full["marker"] == True, ["sample", "T"]].values.tolist(),  # noqa: E712
                pos_controls=full.loc[full["pos_control"], ["sample", "T"]].values.tolist())
    json.dump(summ, open(f"{D.OUT}/stageA_summary.json", "w"), indent=1)
    print(json.dumps(summ), file=sys.stderr)
    show = ["sample", "T", "type", "driver", "ccf", "pool_f", "d_lo", "power_min_pair", "status"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(full.loc[full["status"] != "clonal", show].to_string(index=False), file=sys.stderr)


def checksums():
    """sha256 of every input the addendum freezes (decisions-166 §8). Paths relative to GP_BASE."""
    import common89 as C
    inputs = pd.read_csv(f"{D.BASE}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample")
    files = []
    for S in K.PATIENTS:
        run = f"{C.RUNS}/v3_{S}/results/{S}"
        files += [("v3 run", S, f"{run}/{S}.csv"), ("v3 run targets", S, f"{run}/{S}_targets.csv"),
                  ("negative-control list", S, inputs.loc[S, "negatives"]), ("QC list", S, inputs.loc[S, "qc"]),
                  ("scoring labels (Leukemic)", S, C.label_path(S)),
                  ("aggregated_ct labels", S, f"{D.BASE}/q96_pheno/out/{S}_pheno.tsv"),
                  ("WES", S, f"{D.BASE}/q95_wes/out/{S}_wes.tsv")]
        lv = f"{D.BASE}/qgp_nonclonal/private/clusters_{S}.tsv"
        if os.path.exists(lv):
            files.append(("Louvain labels", S, lv))
    files += [("rho source (C7 fits)", "all", f"{D.BASE}/q113_callqc/out/full/collect/c7_table.tsv"),
              ("rho referent targets", "all", f"{D.BASE}/q113_callqc/out/full/collect/kmin_alpha_referent.tsv"),
              ("driver list", "all", f"{D.BASE}/qgp_nonclonal/private/drivers.txt"),
              ("stage A per-target table", "all", f"{D.PRIV}/stageA_full.tsv"),
              ("inputs sheet", "all", f"{D.BASE}/q79_full/sheets/inputs.tsv")]
    for f in sorted(os.listdir(f"{D.PRIV}/tabs")):
        files.append(("per-target count table", f.split("_T")[0], f"{D.PRIV}/tabs/{f}"))
    rows = [dict(what=w, sample=S, path=os.path.relpath(p, D.BASE) if p.startswith(D.BASE) else p,
                 sha256=D.sha256(p)) for w, S, p in files]
    pd.DataFrame(rows).to_csv(f"{D.OUT}/checksums.tsv", sep="\t", index=False)
    print(f"{len(rows)} files hashed", file=sys.stderr)


def option2():
    """decisions-166 §3: option 2 (signature scores regressed on a soft genotype) runs only if this spike-in,
    computed before any look, gives power >= 0.8. Soft genotype = P(carrier | m, n) under the POOLED fit; true
    carrier status drawn from it; score = N(0, 1) + OPT2_D * carrier; OLS score ~ soft genotype + state;
    two-sided t at OPT2_ALPHA (Bonferroni over the 50 Hallmark sets). No expression is read."""
    full = pd.read_csv(f"{D.PRIV}/stageA_full.tsv", sep="\t")
    rows = []
    for _, r in full[full["marker"] == True].iterrows():  # noqa: E712
        z = np.load(f"{D.PRIV}/tabs/{r['sample']}_{r['T']}.npz")
        tab = L.Tab(m=z["m"], n=z["n"], s=z["s"], w=z["w"])
        m, n, s = L._tumour_cells(tab)
        post = L.posterior_carrier(m, n, r["pool_f"], r["a"], r["e"], r["rho"])
        X = np.column_stack([post] + [(s == k).astype(float) for k in range(int(s.max()) + 1)])
        rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["sens"], 2]))
        from scipy.stats import t as tdist
        hits = 0
        for _ in range(K.OPT2_SIMS):
            y = rng.normal(size=len(post)) + K.OPT2_D * (rng.random(len(post)) < post)
            beta, res, rank, _ = np.linalg.lstsq(X, y, rcond=None)
            df = len(y) - rank
            se = np.sqrt(res[0] / df * np.linalg.inv(X.T @ X)[0, 0])
            hits += 2 * tdist.sf(abs(beta[0] / se), df) <= K.OPT2_ALPHA
        rows.append(dict(sample=r["sample"], T=r["T"], cells=len(post), mean_post=float(post.mean()),
                         frac_post_gt_0_9=float((post > 0.9).mean()), frac_post_lt_0_1=float((post < 0.1).mean()),
                         d=K.OPT2_D, alpha=K.OPT2_ALPHA, power=hits / K.OPT2_SIMS,
                         option2_runs=bool(hits / K.OPT2_SIMS >= K.POWER_MIN)))
    out = pd.DataFrame(rows)
    out.to_csv(f"{D.OUT}/option2_spikein.tsv", sep="\t", index=False)
    print(out.to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "prep":
        prep()
    elif cmd == "power":
        power(int(sys.argv[2]) if len(sys.argv) > 2 else int(os.environ.get("SLURM_ARRAY_TASK_ID", "0")))
    elif cmd == "collect":
        collect()
    elif cmd == "checksums":
        checksums()
    elif cmd == "option2":
        option2()
