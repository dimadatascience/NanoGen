"""Unit tests for cf_lib (issue #170). Synthetic data only; expected values are worked by hand."""
import math

import numpy as np

import cf_lib as L


def test_loglik_matches_hand_worked_mixture():
    # Tumour cell, state 0, m=2 of n=2; f=0.5, a=0.4, rho=0.5 (s=1), e=0.1:
    #   BB(2|2) = a(a s + 1)/(s + 1) = 0.4*1.4/2 = 0.28;  Bin(2|2, 0.1) = 0.01;  mix = 0.145.
    # Negative cell (f = 0), m=0 of n=1: 0.9.
    tab = L.Tab(m=[2, 0], n=[2, 1], s=[0, -1])
    ll = L.loglik(tab, f=[0.5], a=0.4, e=0.1, rho=0.5)
    assert math.isclose(ll, math.log(0.145) + math.log(0.9), rel_tol=1e-9)


def test_simulate_keeps_depths_and_states_and_carrier_rate():
    rng = np.random.default_rng(1)
    n = np.tile([1, 2, 3, 8], 5000)
    s = np.repeat([0, 1], 10000)
    neg_n = np.full(3000, 2)
    tab, carrier = L.simulate(n, s, neg_n, f=[0.2, 0.6], a=1.0 - 1e-9, e=1e-9, rho=0.01, rng=rng,
                              return_carrier=True)
    tum = tab.s != L.NEG
    assert np.array_equal(tab.n[tum], n) and np.array_equal(tab.s[tum], s)
    assert np.array_equal(tab.n[~tum], neg_n)
    # a ~ 1, e ~ 0: carriers read all MUT, non-carriers none
    assert np.array_equal(tab.m[tum] == tab.n[tum], carrier)
    assert abs(carrier[s == 0].mean() - 0.2) < 0.02 and abs(carrier[s == 1].mean() - 0.6) < 0.02
    assert (tab.m[~tum] == 0).all()


def _big(f, seed=2, a=0.45, e=0.04, rho=0.5, per_state=6000, n_neg=4000):
    rng = np.random.default_rng(seed)
    K = len(f)
    n = rng.integers(1, 7, per_state * K)
    s = np.repeat(np.arange(K), per_state)
    return L.aggregate(L.simulate(n, s, rng.integers(1, 7, n_neg), f=f, a=a, e=e, rho=rho, rng=rng))


def test_fit_recovers_state_fractions_and_shared_parameters():
    tab = _big([0.3, 0.7])
    r = L.fit(tab, rho=0.5)
    assert np.allclose(r["f"], [0.3, 0.7], atol=0.05)
    assert abs(r["a"] - 0.45) < 0.05 and abs(r["e"] - 0.04) < 0.01
    r0 = L.fit(tab, rho=0.5, shared=True)
    assert len(set(np.round(r0["f"], 12))) == 1 and 0.4 < r0["f"][0] < 0.6
    assert r["ll"] > r0["ll"]


def _null_depth_confounded(seed, f=(0.4, 0.4)):
    # state 0 mostly n = 1, state 1 mostly n = 6: depth differs by state, f does not
    rng = np.random.default_rng(seed)
    n = np.r_[rng.choice([1, 2, 6], 300, p=[0.7, 0.2, 0.1]), rng.choice([1, 2, 6], 300, p=[0.1, 0.2, 0.7])]
    s = np.repeat([0, 1], 300)
    return L.simulate(n, s, np.full(400, 2), f=list(f), a=0.45, e=0.04, rho=0.5, rng=rng)


def test_perm_test_p_formula_and_large_effect():
    tab = _null_depth_confounded(3, f=(0.1, 0.9))
    r = L.perm_test(tab, a=0.45, e=0.04, rho=0.5, B=99, rng=np.random.default_rng(0))
    assert r["p"] == (1 + np.sum(r["T_perm"] >= r["T"])) / (1 + 99)
    assert r["p"] == 0.01 and r["f_hat"][1] - r["f_hat"][0] > 0.5


def test_perm_test_is_calibrated_under_depth_confounded_null():
    ps = [L.perm_test(_null_depth_confounded(100 + i), a=0.45, e=0.04, rho=0.5, B=99,
                      rng=np.random.default_rng(i))["p"] for i in range(300)]
    rate = np.mean(np.array(ps) <= 0.05)
    assert 0.02 <= rate <= 0.09


def test_profile_ci_brackets_truth_and_flags_boundary():
    tab = _big([0.3, 1.0], seed=5, per_state=3000, n_neg=2000)
    lo, hi, edge = L.profile_ci(tab, rho=0.5, which=("f", 0))
    assert lo < 0.3 < hi and hi - lo < 0.15 and not edge
    lo1, hi1, edge1 = L.profile_ci(tab, rho=0.5, which=("f", 1))
    assert hi1 == 1.0 and edge1 and lo1 > 0.85


def test_profile_ci_of_detectability_a_minus_e():
    tab = _big([0.5], seed=7, per_state=4000, n_neg=2000)  # a 95 % CI; seed 6 is a miss (f-a trade-off)
    lo, hi, _ = L.profile_ci(tab, rho=0.5, which="d", shared=True)
    assert lo < 0.45 - 0.04 < hi and lo > 0.3


def test_holm_worked_example():
    rej, padj = L.holm([0.01, 0.04, 0.03, 0.005], alpha=0.05)
    assert list(rej) == [True, False, False, True]
    assert np.allclose(padj, [0.03, 0.06, 0.06, 0.02])


def test_boot_test_rejects_large_effect_and_is_calibrated_under_null():
    big = L.aggregate(_null_depth_confounded(3, f=(0.1, 0.9)))
    r = L.boot_test(big, rho=0.5, B=19, rng=np.random.default_rng(1))
    assert r["p"] == 0.05 and r["T"] > 20
    ps = [L.boot_test(L.aggregate(_null_depth_confounded(500 + i)), rho=0.5, B=19,
                      rng=np.random.default_rng(i))["p"] for i in range(80)]
    assert np.mean(np.array(ps) <= 0.05) <= 0.15


def test_background_multiplier_scales_e_per_cell():
    # one negative cell m=1 of n=2 with e=0.1 and multiplier 2 -> Bin(1|2, 0.2) = 2*0.2*0.8 = 0.32
    tab = L.Tab(m=[1], n=[2], s=[-1], emult=[2.0])
    assert math.isclose(L.loglik(tab, f=[], a=0.5, e=0.1, rho=0.5), math.log(0.32), rel_tol=1e-9)


def test_resample_keeps_cells_per_state():
    tab = L.Tab(m=[0, 1, 2, 0], n=[1, 1, 2, 3], s=[0, 0, 1, -1], w=[5, 3, 4, 6])
    r = L.resample(tab, np.random.default_rng(0))
    for st in (0, 1, -1):
        assert r.w[r.s == st].sum() == tab.w[tab.s == st].sum()


def test_posterior_carrier_hand_worked():
    # m=1 of n=1, f=0.5, a=0.4, e=0.1: 0.5*0.4 / (0.5*0.4 + 0.5*0.1) = 0.8
    p = L.posterior_carrier(np.array([1]), np.array([1]), f=0.5, a=0.4, e=0.1, rho=0.5)
    assert math.isclose(p[0], 0.8, rel_tol=1e-9)


def test_state_cis_fall_back_to_bootstrap_at_boundary():
    tab = _big([0.4, 1.0], seed=11, per_state=600, n_neg=400)
    cis = L.state_cis(tab, rho=0.5, rng=np.random.default_rng(0), B=30)
    assert cis[0]["method"] == "profile" and cis[0]["lo"] < 0.4 < cis[0]["hi"]
    assert cis[1]["method"] == "bootstrap" and cis[1]["hi"] >= 0.999
