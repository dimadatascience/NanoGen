"""#170 lab-request planning (decisions-166 §10), run after Stages B/C. Pooled data only; no state split.

For each target that reached gate 4: (1) the gate-4 bound (lower 95 % profile bound of a - e) expected with k x
the covered cells, from the pooled count table with weights scaled by k; (2) simulated power of the primary test at
delta f 0.2 with k x the cells (each cell's depth and state resampled from the target's own). Output: aggregate table.
"""
import itertools
import os
import sys

import numpy as np
import pandas as pd

import cf_const as K
import cf_data as D
import cf_lib as L

SCALES = [1.0, 1.5, 2.0, 3.0]
MOL_SCALES = [2, 3]   # molecules per cell x k (deeper enrichment), cells at 1x
SIMS = 200


def main():
    a = pd.read_csv(f"{D.PRIV}/stageA_full.tsv", sep="\t")
    rows = []
    for _, r in a[a["d_lo"].notna()].iterrows():
        S, T = r["sample"], r["T"]
        z = np.load(f"{D.PRIV}/tabs/{S}_{T}.npz")
        tab = L.Tab(m=z["m"], n=z["n"], s=z["s"], w=z["w"])
        m, n, s = L._tumour_cells(tab)
        t = tab.s == L.NEG
        neg_n = np.repeat(tab.n[t], np.round(tab.w[t]).astype(np.int64))
        f0 = float(np.clip(r["ccf"], *K.F0_CLIP))
        Kst = int(s.max()) + 1
        for k in SCALES:
            tk = L.Tab(m=tab.m, n=tab.n, s=tab.s, w=tab.w * k)
            dlo, _, _ = L.profile_ci(tk, r["rho"], "d", shared=True)
            rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["power"], 99, int(T[1:]), int(k * 10)]))
            pw = np.nan
            if r["d"] > 0.01:
                pw_pairs = []
                for i, j in itertools.combinations(range(Kst), 2):
                    f = np.full(Kst, f0); f[i] += K.DELTA_F / 2; f[j] -= K.DELTA_F / 2; f = np.clip(f, 0, 1)
                    rej = 0
                    for _ in range(SIMS):
                        idx = rng.integers(0, len(n), int(round(len(n) * k)))
                        nidx = rng.integers(0, len(neg_n), int(round(len(neg_n) * k)))
                        sim = L.aggregate(L.simulate(n[idx], s[idx], neg_n[nidx], f=f, a=r["a"], e=r["e"], rho=r["rho"], rng=rng))
                        nf = L.fit(sim, r["rho"], shared=True, start=(np.full(Kst, f0), r["a"], r["e"]))
                        rej += L.perm_test(sim, nf["a"], nf["e"], r["rho"], K.SIM_PERMS, rng, cap=K.DEPTH_CAP)["p"] <= K.ALPHA
                    pw_pairs.append(rej / SIMS)
                pw = min(pw_pairs)
            rows.append(dict(sample=S, T=T, scale=k, mol_scale=1, covered=int(round(len(n) * k)), d_hat=r["d"], d_lo=dlo,
                             gate4_bound_ok=bool(dlo >= K.MIN_D_LO), power_delta0_2=pw))
            print(rows[-1], file=sys.stderr)
        if r["d"] <= 0.01:
            continue
        for km in MOL_SCALES:   # power only: the gate-4 bound at deeper molecules needs data, not a reweighting
            rng = np.random.default_rng(np.random.SeedSequence([K.SEEDS["power"], 98, int(T[1:]), km]))
            pw_pairs = []
            for i, j in itertools.combinations(range(Kst), 2):
                f = np.full(Kst, f0); f[i] += K.DELTA_F / 2; f[j] -= K.DELTA_F / 2; f = np.clip(f, 0, 1)
                rej = 0
                for _ in range(SIMS):
                    sim = L.aggregate(L.simulate(n * km, s, neg_n * km, f=f, a=r["a"], e=r["e"], rho=r["rho"], rng=rng))
                    nf = L.fit(sim, r["rho"], shared=True, start=(np.full(Kst, f0), r["a"], r["e"]))
                    rej += L.perm_test(sim, nf["a"], nf["e"], r["rho"], K.SIM_PERMS, rng, cap=K.DEPTH_CAP)["p"] <= K.ALPHA
                pw_pairs.append(rej / SIMS)
            rows.append(dict(sample=S, T=T, scale=1.0, mol_scale=km, covered=len(n), d_hat=r["d"], d_lo=np.nan,
                             gate4_bound_ok=np.nan, power_delta0_2=min(pw_pairs)))
            print(rows[-1], file=sys.stderr)
    pd.DataFrame(rows).to_csv(f"{D.OUT}/lab_depth.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
