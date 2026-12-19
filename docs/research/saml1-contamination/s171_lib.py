"""Statistics for the sAML1 contamination checks (#171), as fixed in prespec.md.

Inputs are long per-cell frames with columns bc, T, MUT, WT (one row per cell x target). No I/O here.
"""
import numpy as np
import pandas as pd


def pooled(d):
    """Per target: m = Σ MUT, n = Σ (MUT + WT), c = m / n (0 if n = 0), the pooled rate of c_s."""
    g = d.assign(n=d["MUT"] + d["WT"]).groupby("T")[["MUT", "n"]].sum().rename(columns={"MUT": "m"})
    g["c"] = np.where(g["n"] > 0, g["m"] / g["n"].where(g["n"] > 0, 1), 0.0)
    return g


def _disp_stat(m, n):
    c = m.sum(axis=-1, keepdims=True) / n.sum()
    v = n * c * (1 - c)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = np.where(v > 0, (m - n * c) ** 2 / v, 0.0)
    return x.sum(axis=-1)


def overdisp(m, n, B=10000, seed=1714):
    """Check 4: X = Σ (m - n ĉ)² / (n ĉ (1 - ĉ)); one-sided p from B parametric draws under Bin(n, ĉ), ĉ refitted
    on each draw. p = (1 + #{X* >= X}) / (1 + B). Returns (X, p); (nan, nan) if ĉ is 0 or 1."""
    m, n = np.asarray(m, float), np.asarray(n, float)
    c = m.sum() / n.sum()
    if c <= 0 or c >= 1:
        return np.nan, np.nan
    x = float(_disp_stat(m, n))
    rng = np.random.default_rng(seed)
    sims = _disp_stat(rng.binomial(n.astype(int), c, size=(B, len(n))).astype(float), n)
    return x, (1 + int((sims >= x).sum())) / (1 + B)


def overdisp_power(n, c, a=0.347, sims=1000, B=1000, seed=1715, alpha=0.05):
    """Power of overdisp at depths n against a carrier mixture: a fraction f = min(1, c / a) of cells carry the
    mutation (MUT ~ Bin(n, a)), the rest read MUT = 0."""
    n = np.asarray(n, int)
    f = min(1.0, c / a)
    rng = np.random.default_rng(seed)
    hits, done = 0, 0
    for _ in range(sims):
        m = np.where(rng.random(len(n)) < f, rng.binomial(n, a), 0)
        p = overdisp(m, n, B=B, seed=int(rng.integers(1 << 31)))[1]
        if np.isnan(p):
            continue
        done += 1
        hits += p <= alpha
    return hits / done if done else np.nan


def _ll(m, n, p):
    p = np.clip(p, 1e-12, 1 - 1e-12)
    return m * np.log(p) + (n - m) * np.log(1 - p)


def kappa(negp, tump, targets):
    """κ over a target set: Σ m_neg / Σ n_neg · q_t (the TRUNK denominator of check 3)."""
    return negp.loc[targets, "m"].sum() / (negp.loc[targets, "n"] * tump.loc[targets, "c"]).sum()


def rho(negp, tump, t, trunk):
    """Check 3 contrast: r_t / κ_TRUNK, with r_t = c_t / q_t (pooled frames from `pooled`)."""
    return (negp.loc[t, "c"] / tump.loc[t, "c"]) / kappa(negp, tump, trunk)


def prop_test(neg, tum, targets):
    """Check 3a: H0 c_t = κ q_t (one κ) vs κ_t free. Binomial LR in both sets with q_t profiled, divided by
    φ = max(1, Pearson χ²/df of the negative cells under the free model); referred to χ² on K - 1 df."""
    from scipy.optimize import minimize_scalar
    from scipy.stats import chi2
    negp, tump = pooled(neg).reindex(targets), pooled(tum).reindex(targets)
    mn, nn, mt, nt = (negp["m"].values, negp["n"].values, tump["m"].values, tump["n"].values)
    l1 = _ll(mn, nn, negp["c"].values).sum() + _ll(mt, nt, tump["c"].values).sum()

    def prof(k):
        tot = 0.0
        for i in range(len(targets)):
            hi = min(1 - 1e-9, 1 / k - 1e-9) if k > 1 else 1 - 1e-9
            r = minimize_scalar(lambda q: -(_ll(mt[i], nt[i], q) + _ll(mn[i], nn[i], k * q)),
                                bounds=(1e-9, hi), method="bounded")
            tot += -r.fun
        return tot

    k0 = mn.sum() / (nn * tump["c"].values).sum()
    r = minimize_scalar(lambda k: -prof(k), bounds=(max(1e-6, k0 / 20), max(k0 * 20, 1e-3)), method="bounded")
    lr = max(0.0, 2 * (l1 - (-r.fun)))
    sub = neg[neg["T"].isin(targets)].assign(n=lambda x: x["MUT"] + x["WT"])
    sub = sub[sub["n"] > 0]
    c = sub["T"].map(negp["c"])
    v = sub["n"] * c * (1 - c)
    pear = (((sub["MUT"] - sub["n"] * c) ** 2) / v.where(v > 0)).fillna(0).sum()
    phi = max(1.0, pear / max(1, len(sub) - len(targets)))
    df = len(targets) - 1
    return dict(lr=lr, phi=phi, df=df, kappa=r.x, p=float(chi2.sf(lr / phi, df)))


def boot_ci(sets, fn, B=4000, seed=171, level=0.95):
    """Cell-level bootstrap: each set's cells are resampled with replacement (all their targets together), fn(sets)
    -> dict of scalars is recomputed on each draw. Returns a frame est / lo / hi (percentile), index = fn's keys."""
    rng = np.random.default_rng(seed)
    est = fn(sets)
    codes = {k: pd.factorize(v["bc"])[0] for k, v in sets.items()}
    draws = []
    for _ in range(B):
        s = {}
        for k, v in sets.items():
            ncell = codes[k].max() + 1 if len(codes[k]) else 0
            w = rng.multinomial(ncell, np.full(ncell, 1 / ncell)) if ncell else np.zeros(0, int)
            s[k] = v.iloc[np.repeat(np.arange(len(v)), w[codes[k]])] if ncell else v
        draws.append(fn(s))
    D = pd.DataFrame(draws)
    a = (1 - level) / 2
    return pd.DataFrame({"est": pd.Series(est), "lo": D.quantile(a), "hi": D.quantile(1 - a)})


def lineage_perm(d, B=10000, seed=1712):
    """Check 2: Pearson χ² of the lineage x {MUT, WT} molecule table at one target (d: bc, MUT, WT, lin; one row per
    cell). p from B permutations of lineage labels across cells: (1 + #{χ²* >= χ²}) / (1 + B)."""
    from scipy.stats import chi2_contingency
    d = d[(d["MUT"] + d["WT"]) > 0]
    mut, wt = d["MUT"].to_numpy(), d["WT"].to_numpy()
    lab = pd.factorize(d["lin"])[0]
    L_ = lab.max() + 1

    def stat(l):
        t = np.stack([np.bincount(l, mut, L_), np.bincount(l, wt, L_)], axis=1)
        t = t[t.sum(axis=1) > 0]
        if t.shape[0] < 2 or (t.sum(axis=0) == 0).any():
            return 0.0
        return float(chi2_contingency(t, correction=False)[0])

    x = stat(lab)
    rng = np.random.default_rng(seed)
    sims = np.array([stat(rng.permutation(lab)) for _ in range(B)])
    return x, (1 + int((sims >= x).sum())) / (1 + B)


def cooc(neg, t, trunk):
    """Check 5: cells covered at t and at >= 1 TRUNK target; 2x2 of (>= 1 MUT at t) x (>= 1 MUT at any TRUNK target),
    rows t MUT yes/no, columns TRUNK MUT yes/no. One-sided Fisher (greater)."""
    from scipy.stats import fisher_exact
    d = neg.assign(n=neg["MUT"] + neg["WT"])
    d = d[d["n"] > 0]
    at = d[d["T"] == t].groupby("bc")["MUT"].sum()
    tr = d[d["T"].isin(trunk)].groupby("bc")["MUT"].sum()
    both = at.index.intersection(tr.index)
    a, b = at[both] > 0, tr[both] > 0
    tab = [[int((a & b).sum()), int((a & ~b).sum())], [int((~a & b).sum()), int((~a & ~b).sum())]]
    odds, p = fisher_exact(tab, alternative="greater")
    return dict(n_cells=int(len(both)), table=tab, odds=float(odds), p=float(p))
