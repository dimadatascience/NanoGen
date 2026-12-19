"""Unit tests of the #171 statistics on synthetic data (no patient data). Run:
uv run --with numpy,scipy,pandas,pytest pytest -q docs/research/saml1-contamination
"""
import numpy as np
import pandas as pd

import s171_lib as L


def frame(rows):
    return pd.DataFrame(rows, columns=["bc", "T", "MUT", "WT"])


def test_pooled_is_sum_mut_over_sum_molecules_per_target():
    d = frame([("a", "T1", 1, 3), ("b", "T1", 0, 4), ("a", "T2", 2, 0), ("c", "T3", 0, 0)])
    p = L.pooled(d)
    assert p.loc["T1", "c"] == 1 / 8 and p.loc["T1", "n"] == 8
    assert p.loc["T2", "c"] == 1.0
    assert p.loc["T3", "c"] == 0.0 and p.loc["T3", "n"] == 0


def _cells(rng, ncell, nmol, mut_p):
    n = rng.integers(2, nmol + 1, ncell)
    return rng.binomial(n, mut_p), n


def test_overdisp_rejects_carrier_mixture():
    rng = np.random.default_rng(1)
    n = rng.integers(2, 5, 120)
    carrier = rng.random(120) < 0.5
    m = np.where(carrier, rng.binomial(n, 0.5), 0)
    x, p = L.overdisp(m, n, B=2000, seed=2)
    assert p < 0.001


def test_overdisp_holds_size_under_binomial():
    rng = np.random.default_rng(3)
    ps = []
    for _ in range(200):
        m, n = _cells(rng, 60, 4, 0.2)
        ps.append(L.overdisp(m, n, B=200, seed=int(rng.integers(1 << 30)))[1])
    assert 0.02 <= np.mean(np.array(ps) <= 0.05) <= 0.09


def test_overdisp_power_high_with_many_cells_low_with_few():
    n_many = np.tile([2, 3, 4], 60)
    assert L.overdisp_power(n_many, c=0.17, a=0.347, sims=200, B=200, seed=5) > 0.8
    assert L.overdisp_power(np.array([2] * 10), c=0.17, a=0.347, sims=200, B=200, seed=5) < 0.3


def _sets(rng, qs, cs, n_neg=400, n_tum=800):
    rows_n, rows_t = [], []
    for T, q in qs.items():
        for i in range(n_tum):
            k = rng.integers(1, 4); m = rng.binomial(k, q); rows_t.append((f"t{i}", T, m, k - m))
        for i in range(n_neg):
            k = rng.integers(1, 3); m = rng.binomial(k, cs[T]); rows_n.append((f"n{i}", T, m, k - m))
    return frame(rows_n), frame(rows_t)


QS = {"T1": 0.15, "T7": 0.35, "T8": 0.17, "T9": 0.35, "T10": 0.30}
TRUNK = ["T7", "T9", "T10"]


def test_prop_test_holds_size_when_c_proportional_to_q():
    rng = np.random.default_rng(7)
    cs = {T: 0.4 * q for T, q in QS.items()}
    ps = [L.prop_test(*_sets(rng, QS, cs, 150, 300), list(QS))["p"] for _ in range(100)]
    assert np.mean(np.array(ps) <= 0.05) <= 0.10


def test_rho_near_two_and_prop_rejects_when_t8_carried_at_trunk_level():
    rng = np.random.default_rng(8)
    cs = {T: 0.4 * q for T, q in QS.items()}
    cs["T8"] = 0.8 * QS["T8"]
    neg, tum = _sets(rng, QS, cs, 2000, 3000)
    assert abs(L.rho(L.pooled(neg), L.pooled(tum), "T8", TRUNK) - 2.0) < 0.3
    assert abs(L.rho(L.pooled(neg), L.pooled(tum), "T1", TRUNK) - 1.0) < 0.2
    assert L.prop_test(neg, tum, list(QS))["p"] < 1e-4


def test_boot_ci_covers_true_pooled_rate():
    rng = np.random.default_rng(11)
    hit = 0
    for _ in range(100):
        rows = []
        for i in range(150):
            k = rng.integers(1, 4); m = rng.binomial(k, 0.2); rows.append((f"c{i}", "T1", m, k - m))
        ci = L.boot_ci({"neg": frame(rows)}, lambda s: {"c": L.pooled(s["neg"]).loc["T1", "c"]},
                       B=300, seed=int(rng.integers(1 << 30)))
        hit += ci.loc["c", "lo"] <= 0.2 <= ci.loc["c", "hi"]
    assert 0.88 <= hit / 100 <= 0.99


def _lin_cells(rng, rates, ncell=80):
    rows = []
    for lin, r in rates.items():
        for i in range(ncell):
            k = rng.integers(1, 4); m = rng.binomial(k, r); rows.append((f"{lin}{i}", "T8", m, k - m, lin))
    return pd.DataFrame(rows, columns=["bc", "T", "MUT", "WT", "lin"])


def test_lineage_perm_rejects_when_one_lineage_differs():
    d = _lin_cells(np.random.default_rng(13), {"T": 0.02, "B": 0.3, "NK": 0.3})
    assert L.lineage_perm(d, B=1000, seed=1)[1] < 0.01


def test_lineage_perm_does_not_reject_equal_rates():
    rng = np.random.default_rng(14)
    ps = [L.lineage_perm(_lin_cells(rng, {"T": 0.2, "B": 0.2, "NK": 0.2}), B=200, seed=i)[1] for i in range(60)]
    assert np.mean(np.array(ps) <= 0.05) <= 0.12


def test_cooc_odds_ratio_above_one_when_mut_travels_together():
    rows = []
    for i in range(100):
        car = i < 30
        rows += [(f"c{i}", "T8", int(car), 1), (f"c{i}", "T9", int(car), 1)]
    for i in range(100, 160):
        rows += [(f"c{i}", "T8", 0, 2)]  # not covered at TRUNK: excluded
    r = L.cooc(frame(rows), "T8", ["T9"])
    assert r["n_cells"] == 100 and r["table"] == [[30, 0], [0, 70]] and r["p"] < 1e-10
