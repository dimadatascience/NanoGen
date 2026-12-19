"""End-to-end smoke test of gates.py and fits.py on a synthetic patient (no HPC data). Draw counts are cut
down; the point is that every stage runs and writes its tables in the expected shape."""
import json

import numpy as np
import pandas as pd

import cf_const as K
import cf_data as D
import cf_lib as L
import fits as F
import gates as G


def _synthetic(tmp_path, monkeypatch):
    priv, out = tmp_path / "private", tmp_path / "out"
    (priv / "tabs").mkdir(parents=True)
    out.mkdir()
    monkeypatch.setattr(D, "PRIV", str(priv)); monkeypatch.setattr(D, "OUT", str(out))
    monkeypatch.setattr(D, "BASE", str(tmp_path))
    for k, v in dict(GATE1_SIMS=4, GATE1_DELTAS=[0.0, 0.2], B_PERM=49, B_BOOT=4, B_CI_BOOT=8).items():
        monkeypatch.setattr(K, k, v)
    monkeypatch.setattr(G, "CHUNK", 2); monkeypatch.setattr(F, "BOOT_CHUNK", 2); monkeypatch.setattr(F, "SENS_PERMS", 19)
    rng = np.random.default_rng(0)
    states = ["HSC_MPP", "Early_myeloid"]
    n = rng.integers(1, 6, 400); s = np.repeat([0, 1], 200); neg_n = rng.integers(1, 4, 60)
    tab, car = L.simulate(n, s, neg_n, f=[0.2, 0.3], a=0.9, e=0.02, rho=0.7, rng=rng, return_carrier=True)
    cells = pd.DataFrame(dict(bc=[f"c{i}" for i in range(len(tab.m))], T="T1", m=tab.m, n=tab.n,
                              set=np.where(tab.s == L.NEG, "neg", "leuk"),
                              state=np.where(tab.s == L.NEG, "T_CD4", np.array(states)[np.clip(tab.s, 0, 1)])))
    cells = pd.concat([cells, cells.assign(T="T2")])           # T2 = a clonal positive control (same depths)
    monkeypatch.setattr(D, "cells", lambda S: (cells, None))
    for T in ("T1", "T2"):
        a = L.aggregate(D.target_tab(cells, T, states))
        np.savez(priv / "tabs" / f"SYN_{T}.npz", m=a.m, n=a.n, s=a.s, w=a.w, states=np.array(states))
    row = dict(sample="SYN", qual_states=",".join(states), rho=0.7, a=0.9, e=0.02, f0=0.25, pool_f=0.25,
               P_s=1e-4, c_s=0.02, neg_umis=int(neg_n.sum()), driver=False)
    pd.DataFrame([dict(row, T="T1", status="eligible", marker=True, subclone="SYN:S1", pos_control=False),
                  dict(row, T="T2", status="clonal", marker=False, subclone=None, pos_control=True)]).to_csv(
        priv / "stageA_full.tsv", sep="\t", index=False)
    pd.DataFrame([dict(sample="SYN", rho=0.7, rho_q25=0.5, rho_q75=0.8)]).to_csv(out / "rho.tsv", sep="\t", index=False)
    pd.DataFrame(dict(cell16=cells["bc"].unique(), nCount=rng.integers(2000, 20000, cells["bc"].nunique()))).to_csv(
        priv / "ncount_SYN.tsv", sep="\t", index=False)
    (tmp_path / "qgp_nonclonal" / "private").mkdir(parents=True)
    pd.DataFrame(dict(cell16=cells["bc"].unique(), cluster=rng.choice(["c0", "c1"], cells["bc"].nunique()))).to_csv(
        tmp_path / "qgp_nonclonal" / "private" / "clusters_SYN.tsv", sep="\t", index=False)
    return out


def test_gates_and_fits_run_end_to_end(tmp_path, monkeypatch):
    out = _synthetic(tmp_path, monkeypatch)
    nj = len(G.gate1_jobs())
    assert nj == len(G.SCENARIOS) * 2 * 2
    for t in range(nj):
        G.gate1(t)
    G.gate1_collect()
    v = json.load(open(out / "gate1_verdict.json"))
    assert v[0]["T"] == "T1" and "pass_" in v[0]
    G.gate2(); G.gate3()
    assert "gate2_pass" in pd.read_csv(out / "gate2.tsv", sep="\t")
    assert "gate3_pass" in pd.read_csv(out / "gate3.tsv", sep="\t")
    # force the gates open so the fit path is exercised
    json.dump([dict(v[0], pass_=True, not_robust_to=[])], open(out / "gate1_verdict.json", "w"))
    g2 = pd.read_csv(out / "gate2.tsv", sep="\t").assign(gate2_pass=True); g2.to_csv(out / "gate2.tsv", sep="\t", index=False)
    g3 = pd.read_csv(out / "gate3.tsv", sep="\t").assign(gate3_pass=True); g3.to_csv(out / "gate3.tsv", sep="\t", index=False)
    F.primary()
    pr = pd.read_csv(out / "fits_primary.tsv", sep="\t")
    assert pr["fit_allowed"].all() and 0 < pr["p_perm"].iloc[0] <= 1 and "p_holm" in pr
    for t in range(len(F.boot_jobs())):
        F.boot(t)
    F.boot_collect()
    assert 0 < pd.read_csv(out / "fits_boot.tsv", sep="\t")["p_boot"].iloc[0] <= 1
    F.sens()
    se = pd.read_csv(out / "fits_sens.tsv", sep="\t")
    assert {"point c_s", "c_ub", "c x 1.66", "ambient c ~ 1/nCount", "rho q25", "rho q75", "a free per state"} <= set(se["sensitivity"])
    assert se["sensitivity"].str.startswith("relative to clonal control").any()
    F.louvain()
    assert "p_perm" in pd.read_csv(out / "fits_louvain.tsv", sep="\t")


def test_failed_gate_stops_the_patient(tmp_path, monkeypatch):
    out = _synthetic(tmp_path, monkeypatch)
    json.dump([dict(sample="SYN", T="T1", pass_=True, not_robust_to=[])], open(out / "gate1_verdict.json", "w"))
    pd.DataFrame([dict(sample="SYN", T="T2", gate2_pass=False)]).to_csv(out / "gate2.tsv", sep="\t", index=False)
    pd.DataFrame([dict(sample="SYN", T="T1", gate3_pass=True)]).to_csv(out / "gate3.tsv", sep="\t", index=False)
    F.primary()
    pr = pd.read_csv(out / "fits_primary.tsv", sep="\t")
    assert not pr["fit_allowed"].iloc[0] and pr["stop_reason"].iloc[0] == "gate 2 failed"
    assert pr["p_perm"].isna().all() if "p_perm" in pr else True
