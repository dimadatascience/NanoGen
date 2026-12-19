"""#170 Stage A check: gate-4 profile of a - e by a cold-start grid (no warm start), to rule out an
optimiser artefact in profile_ci. Pooled data only. Usage: verify_gate4.py S T"""
import sys

import numpy as np
from scipy.optimize import minimize

import cf_data as D
import cf_lib as L
import pandas as pd

S, T = sys.argv[1], sys.argv[2]
z = np.load(f"{D.PRIV}/tabs/{S}_{T}.npz")
tab = L.Tab(m=z["m"], n=z["n"], s=z["s"], w=z["w"])
rho = float(pd.read_csv(f"{D.OUT}/rho.tsv", sep="\t").set_index("sample").loc[S, "rho"])


def best(fix_d=None):
    out = -np.inf
    for f0 in np.linspace(0.05, 0.95, 10):
        for e0 in (0.01, 0.05, 0.1, 0.2):
            def nll(x):
                f, e = L._expit(x[0]), 1e-6 + (0.5 - 1e-6) * L._expit(x[1])
                if fix_d is None:
                    a = e + (1 - e - 1e-6) * L._expit(x[2])
                else:
                    a = e + fix_d
                if not 0 < a < 1:
                    return 1e12
                return -L.loglik(tab, np.full(tab.K, f), a, e, rho)
            for a0 in ((-2.0, -1.0, 0.0, 1.0, 2.0) if fix_d is None else (None,)):
                x0 = [L._logit(f0), L._logit(e0 / 0.5)] + ([] if a0 is None else [a0])
                o = minimize(nll, x0, method="L-BFGS-B", bounds=[(-15, 15)] * len(x0))
                out = max(out, -o.fun)
    return out


ll_hat = best()
mle = L.fit(tab, rho, shared=True)
print(f"{S} {T}: rho {rho:.4f}; ll_hat dense {ll_hat:.4f} vs fit {mle['ll']:.4f}; d_hat {mle['a'] - mle['e']:.4f}")
for d in np.arange(0.10, 0.215, 0.005):
    dev = 2 * (ll_hat - best(d))
    print(f"  d {d:.3f}  deviance {dev:.3f}  {'inside' if dev <= L.CHI2_95 else 'outside'}")
print("profile_ci:", L.profile_ci(tab, rho, "d", shared=True))
