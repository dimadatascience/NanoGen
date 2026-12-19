"""Carrier fraction by cell state (issue #170; design: decisions-166.md §4-§6).

Model, per target. Tumour cell i in state s carries the mutation with probability f_s.
  carrier:      m | n ~ BetaBinomial(n, a, rho)   (rho = intra-class correlation, s = (1 - rho) / rho, as #113 C7)
  non-carrier:  m | n ~ Binomial(n, e)            (e = P_s + c, the background MUT rate)
Negative-control cells are a state with f = 0, so e is shared and estimated in the joint likelihood.
rho is fixed (held out by patient). a is one value per target, shared across states.

Data are aggregated to unique (state, m, n) rows with weights; state -1 = negative control.
Pure numpy/scipy, no paths and no gene symbols.
"""
from dataclasses import dataclass

import numpy as np
from scipy.special import betaln, gammaln

NEG = -1
RHO_MAX = 0.98  # as #113 C7


@dataclass
class Tab:
    """Aggregated counts. m, n, s, w are 1-D arrays of equal length; s = state index (0..K-1) or NEG."""
    m: np.ndarray
    n: np.ndarray
    s: np.ndarray
    w: np.ndarray = None
    emult: np.ndarray = None  # per-row multiplier of the background e (ambient sensitivity); default 1

    def __post_init__(self):
        self.m = np.asarray(self.m, dtype=np.int64)
        self.n = np.asarray(self.n, dtype=np.int64)
        self.s = np.asarray(self.s, dtype=np.int64)
        self.w = np.ones(len(self.m)) if self.w is None else np.asarray(self.w, dtype=float)
        self.emult = np.ones(len(self.m)) if self.emult is None else np.asarray(self.emult, dtype=float)

    @property
    def K(self):
        st = self.s[self.s != NEG]
        return int(st.max()) + 1 if len(st) else 0


def _lchoose(m, n):
    return gammaln(n + 1) - gammaln(m + 1) - gammaln(n - m + 1)


def log_bb(m, n, a, rho):
    rho = min(max(rho, 1e-9), RHO_MAX)
    sc = (1 - rho) / rho
    al, be = a * sc, (1 - a) * sc
    return _lchoose(m, n) + betaln(m + al, n - m + be) - betaln(al, be)


def log_bin(m, n, e):
    e = np.minimum(e, 1 - 1e-9)
    return _lchoose(m, n) + m * np.log(e) + (n - m) * np.log1p(-e)


def cell_ll(tab, f, a, e, rho):
    """Per-row log-likelihood (unweighted). f: per-state carrier fractions (length K)."""
    f = np.asarray(f, dtype=float)
    l1 = log_bb(tab.m, tab.n, a, rho)
    l0 = log_bin(tab.m, tab.n, e * tab.emult)
    fr = np.where(tab.s == NEG, 0.0, f[np.clip(tab.s, 0, None)] if len(f) else 0.0)
    with np.errstate(divide="ignore"):
        return np.logaddexp(np.log(fr) + l1, np.log1p(-fr) + l0)


def loglik(tab, f, a, e, rho):
    return float(np.dot(tab.w, cell_ll(tab, f, a, e, rho)))


def simulate(n, s, neg_n, f, a, e, rho, rng, e_tum=None, a_state=None, return_carrier=False):
    """Draw m for fixed depths. Tumour cells (n, s) then negatives (neg_n), unaggregated.
    Misspecification hooks: e_tum = background of tumour non-carriers per state (default e, as negatives);
    a_state = allelic fraction per state (default a)."""
    n, s, neg_n = (np.asarray(x, dtype=np.int64) for x in (n, s, neg_n))
    f = np.asarray(f, dtype=float)
    K = len(f)
    et = np.full(K, e) if e_tum is None else np.broadcast_to(np.asarray(e_tum, dtype=float), (K,))
    av = np.full(K, a) if a_state is None else np.asarray(a_state, dtype=float)
    carrier = rng.random(len(n)) < f[s]
    rho_c = min(max(rho, 1e-9), RHO_MAX)
    sc = (1 - rho_c) / rho_c
    p_car = rng.beta(av[s] * sc, (1 - av[s]) * sc)
    p = np.where(carrier, p_car, et[s])
    m = rng.binomial(n, p)
    m_neg = rng.binomial(neg_n, e)
    tab = Tab(m=np.r_[m, m_neg], n=np.r_[n, neg_n], s=np.r_[s, np.full(len(neg_n), NEG)])
    return (tab, carrier) if return_carrier else tab


def aggregate(tab):
    """Collapse to unique (s, m, n) rows, summing weights."""
    key = np.stack([tab.s, tab.m, tab.n, tab.emult], 1)
    u, inv = np.unique(key, axis=0, return_inverse=True)
    w = np.bincount(inv.ravel(), weights=tab.w, minlength=len(u))
    return Tab(m=u[:, 1], n=u[:, 2], s=u[:, 0], w=w, emult=u[:, 3])


def resample(tab, rng):
    """Nonparametric bootstrap: cells resampled with replacement within each state (negatives included),
    keeping the number of cells per state."""
    w = np.zeros(len(tab.w))
    for st in np.unique(tab.s):
        i = np.flatnonzero(tab.s == st)
        w[i] = rng.multinomial(int(round(tab.w[i].sum())), tab.w[i] / tab.w[i].sum())
    keep = w > 0
    return Tab(m=tab.m[keep], n=tab.n[keep], s=tab.s[keep], w=w[keep], emult=tab.emult[keep])


def posterior_carrier(m, n, f, a, e, rho):
    """P(carrier | m, n) under one carrier fraction f (the soft genotype of decisions-166 §3, option 2)."""
    l1 = log_bb(m, n, a, rho) + np.log(f)
    l0 = log_bin(m, n, e) + np.log1p(-f)
    return np.exp(l1 - np.logaddexp(l1, l0))


def _expit(x):
    return 1.0 / (1.0 + np.exp(-x))


def _logit(p):
    p = min(max(p, 1e-6), 1 - 1e-6)
    return float(np.log(p / (1 - p)))


def fit(tab, rho, shared=False, fix_f=None, fix_a=None, fix_e=None, fix_d=None, K=None, start=None):
    """ML fit with rho fixed. Free: f_s (or one shared f), a in (e, 1), e in (0, 0.5).
    fix_f: {state: value} (with shared=True, key 0 fixes the shared f); fix_a / fix_e: fixed values;
    fix_d: a - e fixed (profile of detectability). start: (f array, a, e) warm start, used alone.
    Returns dict(f (length K), a, e, ll)."""
    from scipy.optimize import minimize
    K = tab.K if K is None else K
    fix_f = fix_f or {}
    fslots = [0] if shared else list(range(K))
    free_f = [k for k in fslots if k not in fix_f]
    free_e = fix_e is None
    free_a = fix_a is None and fix_d is None

    def unpack(x):
        x = list(x)
        fv = {k: fix_f[k] if k in fix_f else _expit(x.pop(0)) for k in fslots}
        f = np.full(K, fv[0]) if shared else np.array([fv[k] for k in range(K)])
        e = 1e-6 + (0.5 - 1e-6) * _expit(x.pop(0)) if free_e else fix_e
        if fix_a is not None:
            a = fix_a
        elif fix_d is not None:
            a = e + fix_d
        else:
            a = e + (1 - e - 1e-6) * _expit(x.pop(0))
        return f, a, e

    def nll(x):
        f, a, e = unpack(x)
        if not 0 < a < 1:
            return 1e12
        v = -loglik(tab, f, a, e, rho)
        return v if np.isfinite(v) else 1e12

    nx = len(free_f) + free_e + free_a
    if nx == 0:
        f, a, e = unpack([])
        return dict(f=f, a=float(a), e=float(e), ll=-nll([]))
    starts = [np.r_[np.full(len(free_f), _logit(f0)), [-3.0] * free_e, [a0] * free_a]
              for f0 in (0.2, 0.5, 0.8) for a0 in (-1.0, 0.0, 1.0)]
    if not free_a:
        starts = starts[::3]
    if start is not None:
        f_st, a_st, e_st = start
        f_st = np.broadcast_to(np.asarray(f_st, dtype=float), (K,))
        e_st = min(max(e_st, 2e-6), 0.499)
        starts = [np.r_[[_logit(f_st[k]) for k in free_f], [_logit((e_st - 1e-6) / (0.5 - 1e-6))] * free_e,
                        [_logit((a_st - e_st) / (1 - e_st - 1e-6))] * free_a]]
    best = None
    for x0 in starts:
        o = minimize(nll, x0, method="L-BFGS-B", bounds=[(-15, 15)] * nx)
        if best is None or o.fun < best.fun:
            best = o
    f, a, e = unpack(best.x)
    return dict(f=f, a=float(a), e=float(e), ll=-float(best.fun))


# ------------------------------------------------------------------ test statistic and permutation test
def _fhat_bisect(W, r, iters=60):
    """Per-row MLE of f in sum_u W[..., u] log(1 + f (r_u - 1)), concave in f. W: (..., U); returns (...)."""
    d = r - 1.0
    def g(f):
        return np.sum(W * d / (1.0 + f[..., None] * d), axis=-1)
    lo = np.zeros(W.shape[:-1]); hi = np.ones(W.shape[:-1])
    g0, g1 = g(lo), g(hi - 1e-12)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        pos = g(mid) > 0
        lo = np.where(pos, mid, lo); hi = np.where(pos, hi, mid)
    f = 0.5 * (lo + hi)
    f = np.where(g0 <= 0, 0.0, f)
    return np.where(g1 >= 0, 1.0, f)


def _ell(W, r, f):
    return np.sum(W * np.log1p(f[..., None] * (r - 1.0)), axis=-1)


def lrt_from_counts(W, r):
    """W: (B, K, U) state x unique-(m, n) counts; r = L1/L0 per unique row. LRT for equal f across states,
    a and e fixed (so equal f <=> equal theta). Returns (T (B,), f_hat (B, K))."""
    fs = _fhat_bisect(W, r)
    Wp = W.sum(axis=1)
    f0 = _fhat_bisect(Wp, r)
    T = 2.0 * (_ell(W, r, fs).sum(axis=1) - _ell(Wp, r, f0))
    return np.maximum(T, 0.0), fs


def depth_stratum(n, cap=5):
    return np.minimum(n, cap)


def _tumour_cells(tab):
    """Expand tumour rows of a (possibly aggregated) Tab to cells: (m, n, s)."""
    t = tab.s != NEG
    rep = np.round(tab.w[t]).astype(np.int64)
    return np.repeat(tab.m[t], rep), np.repeat(tab.n[t], rep), np.repeat(tab.s[t], rep)


def _unique_rows(tab, a, e, rho):
    """Tumour cells -> (state per cell, row index per cell, likelihood ratio r = L1/L0 per unique row)."""
    t = tab.s != NEG
    rep = np.round(tab.w[t]).astype(np.int64)
    m, n, s, em = (np.repeat(x[t], rep) for x in (tab.m, tab.n, tab.s, tab.emult))
    key = np.stack([m, n, em], 1)
    u, ui = np.unique(key, axis=0, return_inverse=True)
    um, un, uem = u[:, 0].astype(np.int64), u[:, 1].astype(np.int64), u[:, 2]
    r = np.exp(log_bb(um, un, a, rho) - log_bin(um, un, e * uem))
    return s, n, ui.ravel(), r


def perm_test(tab, a, e, rho, B, rng, cap=5, chunk=500):
    """Primary test (decisions-166 §5): state labels permuted within exact depth n (n >= cap pooled),
    each cell keeping its (m, n). Statistic: LRT with a, e fixed. p = (1 + #{T_b >= T}) / (1 + B)."""
    s, n, ui, r = _unique_rows(tab, a, e, rho)
    K = int(s.max()) + 1
    U = len(r)

    def counts(S):  # S: (b, cells) state labels -> (b, K, U)
        b = S.shape[0]
        idx = (np.arange(b)[:, None] * K + S) * U + ui[None, :]
        return np.bincount(idx.ravel(), minlength=b * K * U).reshape(b, K, U).astype(float)

    T, fh = lrt_from_counts(counts(s[None, :]), r)
    strata = depth_stratum(n, cap)
    groups = [np.flatnonzero(strata == v) for v in np.unique(strata)]
    Tp = []
    for c0 in range(0, B, chunk):
        b = min(chunk, B - c0)
        S = np.tile(s, (b, 1))
        for g in groups:
            S[:, g] = rng.permuted(S[:, g], axis=1)
        Tp.append(lrt_from_counts(counts(S), r)[0])
    Tp = np.concatenate(Tp) if Tp else np.array([])
    p = (1 + np.sum(Tp >= T[0] - 1e-9)) / (1 + B)
    return dict(T=float(T[0]), p=float(p), T_perm=Tp, f_hat=fh[0])


# ------------------------------------------------------------------ profile likelihood intervals
CHI2_95 = 3.841458820694124


def profile_ci(tab, rho, which, shared=False, level_chi2=CHI2_95, mle=None):
    """Profile-likelihood interval in the full model (all other parameters free, rho fixed).
    which = ("f", k) for a carrier fraction (k = 0 with shared=True for the pooled f) or "d" for a - e.
    Returns (lo, hi, at_boundary): at_boundary is True when a side reaches the parameter's bound, where
    decisions-166 §5 falls back to a bootstrap percentile."""
    from scipy.optimize import brentq
    mle = mle or fit(tab, rho, shared=shared)
    st = (mle["f"], mle["a"], mle["e"])
    if which == "d":
        v_hat, lo_b, hi_b = mle["a"] - mle["e"], 1e-6, 1 - 1e-6

        def prof(v):
            return fit(tab, rho, shared=shared, fix_d=v, start=st)["ll"]
    else:
        k = which[1]
        v_hat, lo_b, hi_b = float(mle["f"][k]), 0.0, 1.0

        def prof(v):
            return fit(tab, rho, shared=shared, fix_f={k: v}, start=st)["ll"]

    def dev(v):
        return 2.0 * (mle["ll"] - prof(v)) - level_chi2

    edge = False
    ends = []
    for b in (lo_b, hi_b):
        if abs(b - v_hat) < 1e-6 or dev(b) <= 0:
            ends.append(b); edge = True
        else:
            ends.append(brentq(dev, min(b, v_hat), max(b, v_hat), xtol=1e-4))
    return float(ends[0]), float(ends[1]), edge


# ------------------------------------------------------------------ observed statistic, bootstrap, Holm
def stat_fixed(tab, a, e, rho):
    """LRT for equal f across states with a, e fixed, on the observed labels. Returns (T, f_hat)."""
    s, n, ui, r = _unique_rows(tab, a, e, rho)
    K = int(s.max()) + 1
    W = np.zeros((1, K, len(r)))
    np.add.at(W, (0, s, ui), 1.0)
    T, fh = lrt_from_counts(W, r)
    return float(T[0]), fh[0]


def boot_draws(tab, rho, null, rng, B):
    """B parametric-bootstrap replicates of the statistic under the fitted null (decisions-166 §5):
    negatives and tumour cells redrawn at their own depths, then a and e refitted (pooled) each time."""
    m, n, s = _tumour_cells(tab)
    t = tab.s == NEG
    neg_n = np.repeat(tab.n[t], np.round(tab.w[t]).astype(np.int64))
    K = int(s.max()) + 1
    out = np.empty(B)
    for b in range(B):
        sim = simulate(n, s, neg_n, f=np.full(K, null["f"][0]), a=null["a"], e=null["e"], rho=rho, rng=rng)
        sim = aggregate(sim)
        nb = fit(sim, rho, shared=True, start=(null["f"], null["a"], null["e"]))
        out[b] = stat_fixed(sim, nb["a"], nb["e"], rho)[0]
    return out


def boot_test(tab, rho, B, rng, null=None):
    null = null or fit(tab, rho, shared=True)
    T, _ = stat_fixed(tab, null["a"], null["e"], rho)
    Tb = boot_draws(tab, rho, null, rng, B)
    return dict(T=T, p=float((1 + np.sum(Tb >= T - 1e-9)) / (1 + B)), T_boot=Tb, null=null)


def holm(p, alpha=0.05):
    """Holm step-down. Returns (reject, adjusted p), in input order."""
    p = np.asarray(p, dtype=float)
    k = len(p)
    o = np.argsort(p)
    adj = np.maximum.accumulate(np.minimum(1.0, (k - np.arange(k)) * p[o]))
    padj = np.empty(k); padj[o] = adj
    return padj <= alpha, padj


def state_cis(tab, rho, rng, B, mle=None, level=0.95):
    """Per-state 95 % intervals for f_s: profile likelihood; a state whose profile reaches 0 or 1 gets the
    nonparametric bootstrap percentile instead (decisions-166 §5)."""
    mle = mle or fit(tab, rho)
    K = len(mle["f"])
    out, boot = [], None
    for k in range(K):
        lo, hi, edge = profile_ci(tab, rho, ("f", k), mle=mle)
        out.append(dict(state=k, f=float(mle["f"][k]), lo=lo, hi=hi, method="profile"))
        if edge:
            if boot is None:
                boot = boot_f(tab, rho, rng, B, mle)
            q = np.nanpercentile(boot[:, k], [100 * (1 - level) / 2, 100 * (1 + level) / 2])
            out[k].update(lo=float(q[0]), hi=float(q[1]), method="bootstrap", profile_lo=lo, profile_hi=hi)
    return out


def boot_f(tab, rho, rng, B, mle):
    """B nonparametric-bootstrap refits; returns (B, K) carrier fractions."""
    st = (mle["f"], mle["a"], mle["e"])
    return np.array([fit(resample(tab, rng), rho, start=st, K=len(mle["f"]))["f"] for _ in range(B)])
