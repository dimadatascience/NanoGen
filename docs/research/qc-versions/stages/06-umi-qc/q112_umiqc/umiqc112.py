#!/usr/bin/env python3
"""Ticket #112 (map #106): UMI-layer metrics of the frozen QC catalogue (docs/research/qc-catalogue.md @ f10195c,
amendment 70a71bd) from the read-level dump (#110), v1 (ladder S0 units: BX x chr x 100 bp window) against v2
grouping (genotype-v3 @ 61d8809, shared by v2 / v3 / v3-ub), plus C6 (handed over by #113).

  umiqc112.py <outdir> <S> <B> [--dump NAME] [--noise NAME] [--nnull 200]

Per patient: estimates + paired cell-bootstrap CIs (B resamples, cells within patient x compartment) -> <outdir>/<S>/.
--noise NAME (PALM14E): recompute every v1 quantity on a second dump (umi_tools hash seed 1) on the same resamples
and write the paired differences (delta_noise for the UMI layer, catalogue section 1).
collect112.py applies evaluability, alarms and the flag rule. Aggregate output only: targets as T1..Tn.
"""
import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import pyarrow.dataset as pads
from rapidfuzz.distance import Hamming as HM
from rapidfuzz.distance import Levenshtein as LV
from rapidfuzz.process import cdist
from scipy import sparse

W = "/beegfs/scratch/ieo6129/scmseq"
DUMP = f"{W}/q110_readdump/out"
SRDIR = f"{W}/q112_umiqc/out/sr"
KEY = f"{W}/q116_classkey/target_class_key.tsv"
KEY_SHA = "1f55a033030afcc3641c108db88297f890a86dadc411212c46348b328bc934bf"
MAIN_BIN = f"{W}/q65_probe/code/NanoGen-main/bin/long_reads"
V3_BIN = f"{W}/q65_probe/code/NanoGen-v3/bin/long_reads"
COMPS = {"tumour": "tum", "negative-control": "neg", "ambiguous": "amb"}
PALM = {"PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E"}
MAX_LD, RATIO, SMALL = 2, 2, 3          # v2 hybrid merge (umi_grouping defaults used by v3)
NMIN, FMIN = 3, 0.6                      # v2 rule A
V1_FMIN, V1_MIN = 0.6, 2                 # main consensus_on_umi as run by main (min_fraction, min_reads)
BQ = 20
NDISP = 10                               # null draws used for the exploratory full LD distribution (display only)
COLS = ["cell", "compartment", "T", "variant_class", "target_class", "qname_hash", "kind", "strand", "end3", "ub", "bx",
        "entry_raw", "bq_site", "in_pileup", "allele_tol", "allele_strict", "usable", "v1_in", "v1_unit", "v1_unit_n",
        "v1_below_min", "v1_class", "v2_in", "v2_cluster", "v2_seed_ub", "v2_class", "v2_mixed"]


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def tkey(t):
    return int(t[1:])


# ------------------------------------------------------------------------------------------- modules
sys.path.insert(0, V3_BIN)
import count_consensus as cc3  # noqa: E402  genotype-v3 @ 61d8809
import umi_grouping as ug  # noqa: E402

_spec = importlib.util.spec_from_file_location("cc_main", os.path.join(MAIN_BIN, "count_consensus.py"))
ccm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ccm)  # main @ 9fe147a


def v1_consensus_strict(counts, ref, alt):
    """main's consensus_on_umi (9fe147a) on one unit block, with the ALT definition replaced by strict
    entry == alt (the substring match removed); the count shortcuts and the label rule are unchanged."""
    c = {ref: 0, alt: 0, "mis": 0}
    for base, n in counts.items():
        if base == ref:
            c[ref] = n
        elif base == alt:
            c[alt] = max(n, c[alt])
        elif base != "N":
            c["mis"] += n
    mx = max(c[ref], c[alt])
    vals = np.array(list(c.values()))
    key = np.array(list(c.keys()))[vals == vals.max()]
    if len(alt) == 2 and c[alt] > 2 and c[alt] / (c[ref] + c[alt]) > 0.25:
        return "MUT"
    if len(alt) > 3 and c[alt] > 3:
        return "MUT"
    if mx >= V1_MIN and mx / vals.sum() >= V1_FMIN:
        return "WT" if key == ref else ("MUT" if key == alt else "MIS")
    return "unlabelled"


def v1_consensus_own(counts, ref, alt, chrom="c", pos=1):
    block = " ".join(f"{e}:{n}" for e, n in counts.items())
    res = ccm.consensus_on_umi(f"{chrom}\t{pos}\t{ref}\t0\tlib\t{{{block}}}", ref, alt, V1_FMIN, V1_MIN)
    for k in ("WT", "MUT", "MIS"):
        if res[k]:
            return k
    return "unlabelled"


def cluster_fast(strs, cnts, L):
    """umi_grouping.cluster_umis (genotype-v3) given a precomputed LD matrix L: same seed order, same DFS,
    same absorb rule. Returns cluster index per input position. Checked against cluster_umis at run time."""
    n = len(strs)
    order = sorted(range(n), key=lambda i: (-cnts[i], strs[i]))
    rank = {o: r for r, o in enumerate(order)}
    nb = defaultdict(list)
    ii, jj = np.nonzero((L <= MAX_LD) & (L > 0))
    for i, j in zip(ii, jj):
        nb[rank[i]].append(rank[j])
    c = [int(cnts[o]) for o in order]
    cl, nc = {}, 0
    for seed in range(n):
        if seed in cl:
            continue
        cl[seed] = nc
        st = [seed]
        while st:
            a = st.pop()
            for b in sorted(nb[a]):
                if b not in cl and (c[a] >= RATIO * c[b] - 1 or (c[b] <= SMALL and c[a] >= c[b])):
                    cl[b] = nc
                    st.append(b)
        nc += 1
    out = np.empty(n, dtype=np.int64)
    for o in range(n):
        out[o] = cl[rank[o]]
    return out


# ------------------------------------------------------------------------------------------- loading
class Data:
    def __init__(self, S, name, cells=None):
        t0 = time.time()
        d = pads.dataset(f"{DUMP}/{name}/reads.parquet").to_table(columns=COLS).to_pandas()
        d = d[d["compartment"].isin(list(COMPS))].reset_index(drop=True)
        key = pd.read_csv(KEY, sep="\t")
        key = key[key["sample"] == S].set_index("target")
        self.targets = sorted(key.index, key=tkey)
        self.nT = len(self.targets)
        self.vc = {t: key.loc[t, "variant_class"] for t in self.targets}
        self.cls = {t: {"lymphoid-plausible": "LP", "myeloid-restricted": "MR"}[key.loc[t, "target_class"]] for t in self.targets}
        if cells is None:
            cc = d.drop_duplicates("cell")
            cells = pd.Series(cc["compartment"].map(COMPS).values, index=cc["cell"].values).sort_index()
        self.cells = cells
        self.ci = pd.Index(cells.index).get_indexer(d["cell"])
        assert (self.ci >= 0).all(), "cell outside the reference cell set"
        self.ti = pd.Index(self.targets).get_indexer(d["T"])
        assert (self.ti >= 0).all()
        # one string table for raw UB, BX and seed UB
        codes, uniq = pd.factorize(pd.concat([d["ub"], d["bx"], d["v2_seed_ub"]], ignore_index=True))
        n = len(d)
        self.ub, self.bx, self.seed = codes[:n], codes[n:2 * n], codes[2 * n:]
        self.STR = np.asarray(uniq, dtype=object)
        self.d = d
        self.qh = pd.factorize(d["qname_hash"])[0]
        log(f"{name}: {n} rows, {len(cells)} cells, load {time.time() - t0:.0f}s")


def unit_ids(ci, ti, u, nT):
    key = (ci.astype(np.int64) * nT + ti) * (1 << 22) + u.astype(np.int64)
    uk, first, inv = np.unique(key, return_index=True, return_inverse=True)
    return uk, first, inv


class Units:
    """One row per v1 unit or v2 cluster at a target (cell x target x unit)."""

    def __init__(self, D, ver):
        d = D.d
        m = (d["v2_in"] if ver == "v2" else d["v1_in"]).values.astype(bool)
        self.rows = np.flatnonzero(m)
        u = (d["v2_cluster"] if ver == "v2" else d["v1_unit"]).values[m]
        uk, first, inv = unit_ids(D.ci[m], D.ti[m], u, D.nT)
        self.n = len(uk)
        self.inv = inv
        fr = self.rows[first]
        self.ci, self.ti = D.ci[fr], D.ti[fr]
        self.rep = (D.seed if ver == "v2" else D.bx)[fr]
        cl = (d["v2_class"] if ver == "v2" else d["v1_class"]).values[fr]
        self.cls = np.asarray(cl, dtype=object)
        self.mixed = d["v2_mixed"].values[fr].astype(bool) if ver == "v2" else np.zeros(self.n, bool)
        self.below = d["v1_below_min"].values[fr].astype(bool) if ver == "v1" else np.zeros(self.n, bool)
        self.unit_n = d["v1_unit_n"].values[fr] if ver == "v1" else None
        bc = lambda x: np.bincount(inv, weights=np.asarray(x, float), minlength=self.n)  # noqa: E731
        self.nrows = bc(np.ones(len(inv)))
        us = d["usable"].values[m].astype(bool)
        bq = d["bq_site"].values[m]
        at, ast = d["allele_tol"].values[m], d["allele_strict"].values[m]
        self.usable = bc(us)
        sok = us & pd.notna(ast)
        for nm, arr, ok in (("s", ast, sok), ("t", at, us)):
            for a in ("REF", "ALT", "OTH"):
                setattr(self, f"{nm}{a[0].lower()}", bc(ok & (arr == a)))
        # v2's own counts (SNV -b 20, indel -b 0), to re-derive the v2 class as a check
        indel = np.array([D.vc[t] == "indel" for t in D.targets])[D.ti[m]]
        own = pd.notna(at) & (indel | (bq >= BQ))
        for a in ("REF", "ALT", "OTH"):
            setattr(self, f"w{a[0].lower()}", bc(own & (at == a)))
        self.inpile = bc(d["in_pileup"].values[m].astype(bool)) > 0
        st = d["strand"].values[m]
        self.plus, self.minus = bc(st == "+"), bc(st == "-")
        e3 = d["end3"].values[m].astype(float)
        s1, s2 = bc(e3), bc(e3 * e3)
        with np.errstate(invalid="ignore", divide="ignore"):
            var = (s2 - s1 * s1 / self.nrows) / np.maximum(self.nrows - 1, 1)
        self.sd3 = np.where(self.nrows >= 2, np.sqrt(np.maximum(var, 0)), np.nan)
        # members: distinct raw UB per unit with read counts
        ubm = D.ub[m]
        ok = ubm >= 0
        mk = inv[ok].astype(np.int64) * (len(D.STR) + 1) + ubm[ok]
        mu, mc = np.unique(mk, return_counts=True)
        self.mem_unit = (mu // (len(D.STR) + 1)).astype(np.int64)
        self.mem_str = (mu % (len(D.STR) + 1)).astype(np.int64)
        self.mem_cnt = mc
        self.mem_ptr = np.searchsorted(self.mem_unit, np.arange(self.n + 1))


# ------------------------------------------------------------------------------------------- bootstrap
class Boot:
    def __init__(self, comp, B, seed):
        rng = np.random.default_rng(seed)
        self.W = np.ones((B + 1, len(comp)))
        for c in ("tum", "neg", "amb"):
            idx = np.flatnonzero(comp == c)
            if not len(idx):
                continue
            for b in range(1, B + 1):
                self.W[b, idx] = np.bincount(rng.integers(0, len(idx), len(idx)), minlength=len(idx))
        self.WT = np.ascontiguousarray(self.W.T)

    def agg(self, vals, ci, ti, nT):
        """Sum of vals per target for the full data (row 0) and each resample -> (B+1, nT)."""
        vals = np.asarray(vals, float)
        nz = vals != 0
        M = sparse.csr_matrix((vals[nz], (ti[nz], ci[nz])), shape=(nT, self.W.shape[1]))
        return np.asarray(M @ self.WT).T


def div(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > 0, a / np.where(b > 0, b, 1), np.nan)


def pct(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan, np.nan
    lo, hi = np.percentile(x, [2.5, 97.5], method="inverted_cdf")
    return float(lo), float(hi)


def fixw(E, D_, idx, w):
    """Fixed-weight average over targets idx of per-target values E (B+1, nT), defined where D_ > 0."""
    e, dd = E[:, idx], D_[:, idx]
    ww = np.where((dd > 0) & np.isfinite(e), w[idx][None, :], 0.0)
    return div(np.nansum(np.where(ww > 0, e, 0.0) * ww, 1), ww.sum(1))


# ------------------------------------------------------------------------------------------- LD graphs
def ld_graph(strs, maxd=MAX_LD, chunk=1500):
    """Sparse D x D matrix of Levenshtein distances 1..maxd between distinct strings (0 = farther)."""
    n = len(strs)
    R, C, V = [], [], []
    for i in range(0, n, chunk):
        M = cdist(strs[i:i + chunk], strs, scorer=LV.distance, score_cutoff=maxd, dtype=np.uint8, workers=-1)
        r, c = np.nonzero(M <= maxd)
        keep = (r + i) != c
        R.append(r[keep] + i)
        C.append(c[keep])
        V.append(M[r[keep], c[keep]])
    if not R:
        return sparse.csr_matrix((n, n), dtype=np.uint8)
    return sparse.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(n, n), dtype=np.uint8)


def lookup(Z, r, c):
    if not len(r):
        return np.zeros(0)
    return np.asarray(Z[r, c]).ravel()


def draw_donors(node_cell, p_cell, fc, fn, rng):
    """For each focal cell fc[k], fn[k] node indices drawn (prob. proportional to the donor cell's bootstrap
    weight) from nodes of other cells. Returns (nodes, owner) or None."""
    p = p_cell[node_cell]
    tot = p.sum()
    if tot <= 0 or fn.sum() == 0:
        return None
    p = p / tot
    owner = np.repeat(np.arange(len(fc)), fn)
    nodes = rng.choice(len(node_cell), size=len(owner), p=p)
    for _ in range(100):
        bad = np.flatnonzero(node_cell[nodes] == fc[owner])
        if not len(bad):
            break
        nodes[bad] = rng.choice(len(node_cell), size=len(bad), p=p)
    bad = node_cell[nodes] == fc[owner]
    return nodes[~bad], owner[~bad]


# ------------------------------------------------------------------------------------------- metrics
class Suite:
    """All metrics for one (v1 source, v2) pair on one bootstrap; results as {key: dict(arr, nat, ev)}."""

    def __init__(self, S, D, U1, U2, boot, args, rng_seed, sr=None, graphs=None):
        self.S, self.D, self.V = S, D, {"v1": U1, "v2": U2}
        self.b, self.a, self.seed = boot, args, rng_seed
        self.R = {}
        self.meta = {}
        self.sr = sr
        self.G = graphs if graphs is not None else {}
        nT = D.nT
        # fixed weights: each target's v1 covered pairs (>= 1 v1 unit labelled WT or MUT), all compartments
        lab = np.isin(U1.cls, ["WT", "MUT"])
        cov = np.zeros((len(D.cells), nT), bool)
        cov[U1.ci[lab], U1.ti[lab]] = True
        self.wfix = cov.sum(0).astype(float)
        self.strata = [(vc, "ALL", [i for i, t in enumerate(D.targets) if vc == "all" or D.vc[t] == vc])
                       for vc in ("SNV", "indel", "all")]
        self.strata = [s for s in self.strata if s[2]]
        self.strata += [(D.vc[t], t, [i]) for i, t in enumerate(D.targets)]

    def put(self, metric, arm, vc, target, ver, arr, nat=None, **ev):
        self.R[(metric, arm, vc, target, ver)] = dict(arr=np.asarray(arr, float),
                                                      nat=None if nat is None else np.asarray(nat, float), ev=ev)

    def per_stratum(self, metric, arm, ver, E, Dn, Nnat=None, Dnat=None, ev=None):
        """E: per-target values (B+1, nT) with defining denominators Dn; Nnat/Dnat: natural pooled ratio."""
        for vc, tg, idx in self.strata:
            arr = fixw(E, Dn, idx, self.wfix)
            nat = div(Nnat[:, idx].sum(1), Dnat[:, idx].sum(1)) if Nnat is not None else None
            evs = {k: float(np.asarray(v)[idx].sum()) for k, v in (ev or {}).items()}
            self.put(metric, arm, vc, tg, ver, arr, nat, **evs)

    def agg(self, vals, U):
        return self.b.agg(vals, U.ci, U.ti, self.D.nT)

    # ------------------------------------------------------------------ string graphs per target
    def graph(self, ti):
        if ti not in self.G:
            D = self.D
            m = D.ti == ti
            codes = np.unique(np.concatenate([D.ub[m], D.bx[m], D.seed[m]]))
            codes = codes[codes >= 0]
            t0 = time.time()
            A = ld_graph(list(D.STR[codes]))
            self.G[ti] = (codes, A)
            log(f"  graph {D.targets[ti]}: {len(codes)} strings, {A.nnz} edges, {time.time() - t0:.0f}s")
        return self.G[ti]

    # ------------------------------------------------------------------ U1
    def u1(self):
        D, nT = self.D, self.D.nT
        nC = len(D.cells)
        per = {}
        for ver, U in self.V.items():
            g = U.ci.astype(np.int64) * nT + U.ti
            order = np.argsort(g, kind="stable")
            gs = g[order]
            bounds = np.flatnonzero(np.r_[True, gs[1:] != gs[:-1], True])
            nn = np.full(U.n, 99, np.int64)
            sub = np.zeros(U.n, bool)
            for a, z in zip(bounds[:-1], bounds[1:]):
                if z - a < 2:
                    continue
                ix = order[a:z]
                s = list(D.STR[U.rep[ix]])
                L = cdist(s, s, scorer=LV.distance, dtype=np.int32, workers=1)
                np.fill_diagonal(L, 99)
                H = cdist(s, s, scorer=HM.distance, dtype=np.int32, workers=1) if len({len(x) for x in s}) == 1 else None
                mn = L.min(1)
                nn[ix] = mn
                if H is not None:
                    sub[ix] = ((L == mn[:, None]) & (H == L)).any(1)
            npair = np.zeros((nC, nT))
            np.add.at(npair, (U.ci, U.ti), 1)
            per[ver] = (nn, sub, npair)
        both2 = (per["v1"][2] >= 2) & (per["v2"][2] >= 2)
        both5 = (per["v1"][2] >= 5) & (per["v2"][2] >= 5)
        self.u1_pairs = both2
        for ver, U in self.V.items():
            nn, sub, npair = per[ver]
            inP = both2[U.ci, U.ti]
            o12 = inP & (nn >= 1) & (nn <= 2)
            N = self.agg(o12, U)
            Dn = self.agg(inP, U)
            obs = div(N, Dn)
            null = self.u1_null(ver, U, both2)
            nullr = div(null, Dn)
            ev = dict(pairs_ge5=both5.sum(0), umis=np.bincount(U.ti[inP], minlength=nT))
            self.per_stratum("U1", "obs_ld12", ver, obs, Dn, N, Dn, ev)
            self.per_stratum("U1", "null_ld12", ver, nullr, Dn, null, Dn, ev)
            self.per_stratum("U1", "excess", ver, obs - nullr, Dn, None, None, ev)
            self.per_stratum("U1", "deficit", ver, nullr - obs, Dn, None, None, ev)
            # display: full nearest-neighbour LD distribution, observed (natural, CI) + substitution share
            for k in range(6):
                x = inP & (np.minimum(nn, 5) == k)
                Nk = self.agg(x, U)
                self.per_stratum("U1", f"obs_ld{k}{'+' if k == 5 else ''}", ver, div(Nk, Dn), Dn, Nk, Dn, ev)
                if 1 <= k <= 4:
                    Ns = self.agg(x & sub, U)
                    self.per_stratum("U1", f"obs_ld{k}_subst_share", ver, div(Ns, Nk), Nk, Ns, Nk)
            self.u1_null_display(ver, U, both2)

    def _u1_setup(self, ver, U, pairs, ti):
        codes, A = self.graph(ti)
        mt = U.ti == ti
        node_cell = U.ci[mt]
        node_s = np.searchsorted(codes, U.rep[mt])
        A12 = A.copy()
        A12.data = np.ones_like(A12.data)
        fc = np.flatnonzero(pairs[:, ti])
        fn = np.bincount(node_cell, minlength=len(self.D.cells))[fc]
        return node_cell, node_s, A12, fc, fn

    def u1_null(self, ver, U, pairs):
        """Size-matched cross-cell null: per focal cell x target in the pair set, the same number of v-version
        representatives drawn from other cells at the target; count those with a neighbour at LD 1-2 (LD-0
        cross-cell matches excluded). Row 0 = mean of nnull draws on the full data; rows 1..B = one draw on
        each resample, donors weighted by the resample, bootstrap copies of the focal cell excluded."""
        Bp1, nT = self.b.W.shape[0], self.D.nT
        out = np.zeros((Bp1, nT))
        rng = np.random.default_rng(self.seed + 11 + (ver == "v2"))
        for ti in range(nT):
            if not pairs[:, ti].any():
                continue
            node_cell, node_s, A12, fc, fn = self._u1_setup(ver, U, pairs, ti)
            Dn = A12.shape[0]
            for b in range(Bp1):
                w = self.b.W[b]
                reps = self.a.nnull if b == 0 else 1
                acc = 0.0
                for _ in range(reps):
                    keep = w[fc] > 0
                    r = draw_donors(node_cell, w, fc[keep], fn[keep], rng)
                    if r is None:
                        continue
                    nodes, owner = r
                    X = sparse.csr_matrix((np.ones(len(nodes)), (owner, node_s[nodes])), shape=(keep.sum(), Dn))
                    Z = X @ A12
                    H = Z.multiply(X > 0)
                    H.data = np.ones_like(H.data)
                    cnt = np.asarray(H.multiply(X).sum(1)).ravel()
                    acc += float((cnt * w[fc[keep]]).sum())
                out[b, ti] = acc / reps
        return out

    def u1_null_display(self, ver, U, pairs):
        """Exploratory: nearest-neighbour LD distribution of NDISP null draws (full data, exact, LD-0 excluded)."""
        nT = self.D.nT
        rng = np.random.default_rng(self.seed + 21 + (ver == "v2"))
        hist = np.zeros((nT, 6))
        for ti in range(nT):
            if not pairs[:, ti].any():
                continue
            codes, _ = self.graph(ti)
            node_cell, node_s, _, fc, fn = self._u1_setup(ver, U, pairs, ti)
            w = np.ones(len(self.D.cells))
            for _ in range(NDISP):
                r = draw_donors(node_cell, w, fc, fn, rng)
                if r is None:
                    continue
                nodes, owner = r
                srt = np.argsort(owner, kind="stable")
                nodes, owner = nodes[srt], owner[srt]
                bd = np.flatnonzero(np.r_[True, owner[1:] != owner[:-1], True])
                for a, z in zip(bd[:-1], bd[1:]):
                    if z - a < 2:
                        continue
                    s = list(self.D.STR[codes[node_s[nodes[a:z]]]])
                    L = cdist(s, s, scorer=LV.distance, dtype=np.int32, workers=1)
                    L[L == 0] = 99  # diagonal and LD-0 cross-cell matches excluded
                    mn = np.minimum(L.min(1), 5)
                    hist[ti] += np.bincount(mn[mn < 99], minlength=6)[:6]
        for vc, tg, idx in self.strata:
            h = hist[idx].sum(0)
            for k in range(6):
                self.put("U1", f"null_ld{k}{'+' if k == 5 else ''}_display", vc, tg, ver,
                         [h[k] / h.sum() if h.sum() else np.nan])

    # ------------------------------------------------------------------ U2
    def u2(self):
        if self.sr is None:
            return
        D, nT = self.D, self.D.nT
        sr = self.sr
        # member raw UBs matched to the short-read UMIs of the same cell x target at Hamming <= 1 (the #108
        # tolerance, cross-cell null <= 0.0002); unique matches only: a UB within 1 of exactly one short-read UMI.
        # (Exact matching would make v2 over-split 0 by construction: a raw UB sits in one v2 cluster only.)
        mm = pd.concat([pd.DataFrame({"ci": U.ci[U.mem_unit], "ti": U.ti[U.mem_unit], "ub": U.mem_str})
                        for U in self.V.values()]).drop_duplicates()
        srt = pd.DataFrame({"ci": sr["ci"].values, "ti": sr["ti"].values, "s": np.arange(len(sr))})
        P = mm.merge(srt, on=["ci", "ti"])
        strlen = np.fromiter((len(x) for x in D.STR), dtype=np.int64, count=len(D.STR))
        P = P[strlen[P["ub"].values] == 12]

        def enc(x):
            return np.array(list(x), dtype="S12").view(np.uint8).reshape(-1, 12)

        h = (enc(D.STR[P["ub"].values]) != enc(sr["umi"].values[P["s"].values])).sum(1)
        P = P.assign(h=h)[h <= 1]
        P = P[P.groupby(["ci", "ti", "ub"])["s"].transform("size") == 1]
        self.meta["U2_ub_matches"] = dict(unique=int(len(P)), exact=int((P["h"] == 0).sum()))
        hit, hitcnt = {}, {}
        for ver, U in self.V.items():
            q = pd.DataFrame({"u": U.mem_unit, "ci": U.ci[U.mem_unit], "ti": U.ti[U.mem_unit], "ub": U.mem_str,
                              "cnt": U.mem_cnt}).merge(P[["ci", "ti", "ub", "s"]], on=["ci", "ti", "ub"])
            hit[ver] = q[["u", "s"]].drop_duplicates()
            hitcnt[ver] = q
        common = np.intersect1d(hit["v1"]["s"].unique(), hit["v2"]["s"].unique())
        nsr = len(sr)
        incommon = np.zeros(nsr, bool)
        incommon[common] = True
        sci, sti = sr["ci"].values, sr["ti"].values
        Ncom = self.b.agg(incommon, sci, sti, nT)
        # targets with median >= 2 short-read UMIs per cell x gene among QC cells with >= 1 (#108 table)
        med = sr.groupby(["ti", "ci"]).size().groupby("ti").median()
        om_t = np.array([med.get(i, 0) >= 2 for i in range(nT)])
        res = {}
        for ver, U in self.V.items():
            p = hit[ver][incommon[hit[ver]["s"].values]]
            # over-split: common short-read UMIs hit by >= 2 clusters
            k = p.groupby("s")["u"].nunique()
            os_ = np.zeros(nsr, bool)
            os_[k.index.values[k.values >= 2]] = True
            Nos = self.b.agg(os_, sci, sti, nT)
            # over-merge: clusters with >= 1 common match that span >= 2 short-read UMIs
            c = p.groupby("u")["s"].nunique()
            hasm = np.zeros(U.n, bool)
            hasm[c.index.values] = True
            span2 = np.zeros(U.n, bool)
            span2[c.index.values[c.values >= 2]] = True
            Nm, Nsp = self.agg(hasm, U), self.agg(span2, U)
            # unique-match rate: clusters with >= 1 unique short-read match, among clusters in cells with SR UMIs
            anym = np.zeros(U.n, bool)
            anym[hit[ver]["u"].unique()] = True
            srcell = np.zeros((len(D.cells), nT), bool)
            srcell[sci, sti] = True
            elig = srcell[U.ci, U.ti]
            Ne, Na = self.agg(elig, U), self.agg(anym & elig, U)
            res[ver] = (Nos, Nm, Nsp)
            ev = dict(sr_common=Ncom[0])
            self.per_stratum("U2", "over_split", ver, div(Nos, Ncom), Ncom, Nos, Ncom, ev)
            self.per_stratum("U2", "over_merge", ver, div(Nsp, Nm), Nm, Nsp, Nm, ev)
            self.per_stratum("U2", "match_rate", ver, div(Na, Ne), Ne, Na, Ne, ev)
            om = np.where(om_t[None, :], div(Nsp, Nm), np.nan)
            self.per_stratum("U2", "over_merge_omtargets", ver, om, np.where(om_t[None, :], Nm, 0), None, None,
                             dict(sr_common=np.where(om_t, Ncom[0], 0)))
        # allowance: v2's own merge rule (LD <= 2 + absorb ratio) applied to the common short-read UMIs of each
        # cell x target bundle, with their long-read read counts in the v2 bundle
        U = self.V["v2"]
        q = hitcnt["v2"]
        q = q[incommon[q["s"].values]]
        cnts = q.groupby(["ci", "ti", "s"])["cnt"].sum()
        srumi = sr["umi"].values
        grp_tot = np.zeros((len(D.cells), nT))
        grp_2 = np.zeros((len(D.cells), nT))
        for (ci, ti), g in cnts.groupby(level=[0, 1]):
            counts = {srumi[sid]: int(c) for (_, _, sid), c in g.items()}
            cl = ug.cluster_umis(counts, max_ld=MAX_LD, ratio=RATIO, small_reads=SMALL)
            sz = Counter(cl.values())
            grp_tot[ci, ti] = len(sz)
            grp_2[ci, ti] = sum(1 for v in sz.values() if v >= 2)
        nzc, nzt = np.nonzero(grp_tot)
        At = self.b.agg(grp_tot[nzc, nzt], nzc, nzt, nT)
        A2 = self.b.agg(grp_2[nzc, nzt], nzc, nzt, nT)
        allow = div(A2, At)
        om1 = div(res["v1"][2], res["v1"][1])
        om2 = div(res["v2"][2], res["v2"][1])
        ev = dict(sr_common=Ncom[0])
        self.per_stratum("U2", "allowance", "v2", allow, At, A2, At, ev)
        self.per_stratum("U2", "over_merge_v2-v1", "v2-v1", om2 - om1, res["v2"][1], None, None, ev)
        x = np.where(om_t[None, :], om2 - om1 - allow, np.nan)
        self.per_stratum("U2", "over_merge_excess", "v2-v1", x, np.where(om_t[None, :], res["v2"][1], 0), None, None,
                         dict(sr_common=np.where(om_t, Ncom[0], 0)))
        x1 = np.where(om_t[None, :], om1, np.nan)
        self.per_stratum("U2", "over_merge_v1_omtargets", "v1", x1, np.where(om_t[None, :], res["v1"][1], 0))
        self.meta["U2_om_targets"] = [self.D.targets[i] for i in np.flatnonzero(om_t)]

    # ------------------------------------------------------------------ U3
    def u3(self):
        D, nT = self.D, self.D.nT
        d = D.d
        prim = (d["kind"].values == "prim") & d["usable"].values.astype(bool)
        ast = d["allele_strict"].values
        rr = np.zeros((len(D.cells), nT))
        aa = np.zeros((len(D.cells), nT))
        np.add.at(rr, (D.ci[prim & (ast == "REF")], D.ti[prim & (ast == "REF")]), 1)
        np.add.at(aa, (D.ci[prim & (ast == "ALT")], D.ti[prim & (ast == "ALT")]), 1)
        testcell = (rr >= 2) & (aa >= 2)
        negc = (D.cells.values == "neg")
        mr = np.array([D.cls[t] == "MR" for t in D.targets])
        vct = np.array([D.vc[t] for t in D.targets])
        for rule in ("strict", "tol"):
            for ver, U in self.V.items():
                r, a, o = (U.sr, U.sa, U.so) if rule == "strict" else (U.tr, U.ta, U.to)
                n = r + a + o
                big = n >= 3
                mix = big & (np.minimum(r, a) / np.maximum(n, 1) >= 0.2)
                test = big & testcell[U.ci, U.ti]
                ref = big & negc[U.ci] & mr[U.ti]
                size = np.minimum(n, 21).astype(int)  # 21 = "> 20"
                for vc in ("SNV", "indel"):
                    tv = vct == vc
                    refv = ref & tv[U.ti]
                    if not refv.any() or not (test & tv[U.ti]).any():
                        self.put("U3", f"excess_{rule}", vc, "ALL", ver, [np.nan],
                                 clusters_test=float((test & tv[U.ti]).sum()), clusters_ref=float(refv.sum()))
                        continue
                    # size bins fixed on the full data: exact sizes 3..20, > 20 pooled, sizes with < 20 reference
                    # clusters merged upward (a short top remainder merged downward)
                    cnt = np.bincount(size[refv], minlength=22)
                    bins, cur, acc = {}, [], 0
                    for s in range(3, 22):
                        cur.append(s)
                        acc += cnt[s]
                        if acc >= 20:
                            for x in cur:
                                bins[x] = s
                            cur, acc = [], 0
                    if cur:
                        last = max(set(bins.values())) if bins else 21
                        for x in cur:
                            bins[x] = last
                    blab = np.array([bins.get(s, -1) for s in range(22)])
                    sb = blab[size]
                    ub_ = sorted(set(blab[blab >= 0]))
                    # reference rate per bin (resampled), test size distribution per target (resampled)
                    Rref = {}
                    for bl in ub_:
                        x = refv & (sb == bl)
                        Rn = self.agg(mix & x, U).sum(1)
                        Rd = self.agg(x, U).sum(1)
                        Rref[bl] = div(Rn, Rd)
                    Tn = self.agg(mix & test, U)
                    Td = self.agg(test, U)
                    exp_ = np.zeros_like(Td)
                    for bl in ub_:
                        exp_ += self.agg(test & (sb == bl), U) * Rref[bl][:, None]
                    idx = [i for i in range(nT) if tv[i]]
                    obs = div(Tn, Td)
                    refrw = div(exp_, Td)
                    ev = dict(clusters_test=Td[0], clusters_ref=float(refv.sum()))
                    for vc2, tg, ix in [(vc, "ALL", idx)] + [(vc, D.targets[i], [i]) for i in idx]:
                        evs = dict(clusters_test=float(Td[0][ix].sum()), clusters_ref=float(refv.sum()))
                        self.put("U3", f"excess_{rule}", vc2, tg, ver, fixw(obs - refrw, Td, ix, self.wfix),
                                 div((Tn - exp_)[:, ix].sum(1), Td[:, ix].sum(1)), **evs)
                        self.put("U3", f"test_{rule}", vc2, tg, ver, fixw(obs, Td, ix, self.wfix),
                                 div(Tn[:, ix].sum(1), Td[:, ix].sum(1)), **evs)
                        self.put("U3", f"ref_rw_{rule}", vc2, tg, ver, fixw(refrw, Td, ix, self.wfix),
                                 div(exp_[:, ix].sum(1), Td[:, ix].sum(1)), **evs)
                    if rule == "strict":
                        for lab, lo, hi in (("3-4", 3, 4), ("5-9", 5, 9), (">=10", 10, 999)):
                            x = (n >= lo) & (n <= hi)
                            for arm, msk in (("test", test & tv[U.ti]), ("ref", refv)):
                                Nn, Dd = self.agg(mix & msk & x, U).sum(1), self.agg(msk & x, U).sum(1)
                                self.put("U3", f"{arm}_size{lab}", vc, "ALL", ver, div(Nn, Dd), clusters=float(Dd[0]))

    # ------------------------------------------------------------------ U6
    def u6(self):
        D, nT = self.D, self.D.nT
        diam = {}
        for ver, U in self.V.items():
            dm = np.zeros(U.n)
            ln = np.diff(U.mem_ptr)
            for u in np.flatnonzero(ln >= 2):
                s = list(D.STR[U.mem_str[U.mem_ptr[u]:U.mem_ptr[u + 1]]])
                dm[u] = cdist(s, s, scorer=LV.distance, dtype=np.int32, workers=1).max()
            diam[ver] = dm
            N, Dn = self.agg(dm > 4, U), self.agg(np.ones(U.n), U)
            ev = dict(clusters=Dn[0])
            self.per_stratum("U6", "obs_diam_gt4", ver, div(N, Dn), Dn, N, Dn, ev)
            Ng = self.agg(dm > 8, U)
            self.per_stratum("U6", "obs_diam_gt8_display", ver, div(Ng, Dn), Dn, Ng, Dn, ev)
        self.meta["U6_v1_max_diameter"] = float(diam["v1"].max()) if len(diam["v1"]) else None
        U = self.V["v2"]
        Dn = self.agg(np.ones(U.n), U)
        Nobs = self.agg(diam["v2"] > 4, U)
        ncl, ncol = self.u6_null(U)
        ch = div(ncol, ncl)
        obs = div(Nobs, Dn)
        ev = dict(clusters=Dn[0])
        self.per_stratum("U6", "chance_diam_gt4", "v2", ch, ncl, ncol, ncl, ev)
        self.per_stratum("U6", "excess", "v2", obs - ch, Dn, None, None, ev)

    def u6_null(self, U):
        """Chance-collision rate: per focal cell x target, the same number of v2 clusters (molecules, each with
        its member raw UBs and their read counts) drawn from other cells at the target, re-clustered with v2's
        rule; numerator = resulting clusters that join >= 2 drawn molecules and have diameter > 4, denominator =
        all resulting clusters. Only synthetic bundles with an LD <= 2 edge between different molecules are
        re-clustered (elsewhere every molecule stays one cluster). Raw UBs drawn twice in one bundle (LD-0
        cross-cell matches) are kept once."""
        D, nT = self.D, self.D.nT
        Bp1 = self.b.W.shape[0]
        ncl, ncol = np.zeros((Bp1, nT)), np.zeros((Bp1, nT))
        rng = np.random.default_rng(self.seed + 31)
        nC = len(D.cells)
        self.meta.setdefault("U6_null_reclustered_bundles", 0)
        for ti in range(nT):
            mt = np.flatnonzero(U.ti == ti)
            if not len(mt):
                continue
            codes, A = self.graph(ti)
            A1 = A.copy()
            A1.data = np.ones_like(A1.data)
            Dn = A.shape[0]
            node_cell = U.ci[mt]
            fn_all = np.bincount(node_cell, minlength=nC)
            fc = np.flatnonzero(fn_all)
            fn = fn_all[fc]
            mptr = U.mem_ptr
            for b in range(Bp1):
                w = self.b.W[b]
                reps = self.a.nnull if b == 0 else 1
                a_cl = a_col = 0.0
                for _ in range(reps):
                    keep = w[fc] > 0
                    r = draw_donors(node_cell, w, fc[keep], fn[keep], rng)
                    if r is None:
                        continue
                    nodes, owner = r
                    wf = w[fc[keep]]
                    mol = mt[nodes]
                    ln = mptr[mol + 1] - mptr[mol]
                    inst = np.repeat(np.arange(len(mol)), ln)
                    off = np.repeat(mptr[mol] - np.r_[0, np.cumsum(ln)[:-1]], ln) + np.arange(ln.sum())
                    es = np.searchsorted(codes, U.mem_str[off])
                    ecnt = U.mem_cnt[off]
                    eg = owner[inst]
                    k = eg.astype(np.int64) * Dn + es
                    _, first = np.unique(k, return_index=True)
                    keepe = np.zeros(len(k), bool)
                    keepe[first] = True
                    es, ecnt, eg, inst = es[keepe], ecnt[keepe], eg[keepe], inst[keepe]
                    nf = int(keep.sum())
                    Xs = sparse.csr_matrix((np.ones(len(es)), (eg, es)), shape=(nf, Dn))
                    Xi = sparse.csr_matrix((np.ones(len(es)), (inst, es)), shape=(len(mol), Dn))
                    zs = lookup(Xs @ A1, eg, es)
                    zi = lookup(Xi @ A1, inst, es)
                    inter = (zs - zi) > 0
                    nclus = np.bincount(owner, minlength=nf).astype(float)
                    ncoll = np.zeros(nf)
                    aff = np.unique(inst[inter])
                    if len(aff):
                        affg = owner[aff]
                        ia = np.isin(inst, aff)
                        sel_g, sel_i, sel_s, sel_c = eg[ia], inst[ia], es[ia], ecnt[ia]
                        o = np.argsort(sel_g, kind="stable")
                        sel_g, sel_i, sel_s, sel_c = sel_g[o], sel_i[o], sel_s[o], sel_c[o]
                        bd = np.flatnonzero(np.r_[True, sel_g[1:] != sel_g[:-1], True])
                        for a_, z_ in zip(bd[:-1], bd[1:]):
                            g = sel_g[a_]
                            s = list(D.STR[codes[sel_s[a_:z_]]])
                            L = cdist(s, s, scorer=LV.distance, dtype=np.int32, workers=1)
                            cl = cluster_fast(s, sel_c[a_:z_], L)
                            ii = sel_i[a_:z_]
                            nins = len(np.unique(ii))
                            ncl_g = 0
                            for c in np.unique(cl):
                                mm = cl == c
                                ncl_g += 1
                                if len(np.unique(ii[mm])) >= 2 and L[np.ix_(mm, mm)].max() > 4:
                                    ncoll[g] += 1
                            nclus[g] += ncl_g - nins
                        if b == 0:
                            self.meta["U6_null_reclustered_bundles"] += int(len(bd) - 1)
                    a_cl += float((nclus * wf).sum())
                    a_col += float((ncoll * wf).sum())
                ncl[b, ti] = a_cl / reps
                ncol[b, ti] = a_col / reps
        return ncl, ncol

    # ------------------------------------------------------------------ U9, U8, U4, U7, C6
    def u9(self):
        D = self.D
        U2, U1 = self.V["v2"], self.V["v1"]
        a = pd.DataFrame({"g": D.ci[U2.rows].astype(np.int64) * D.nT + D.ti[U2.rows], "q": D.qh[U2.rows], "c2": U2.inv})
        b = pd.DataFrame({"g": D.ci[U1.rows].astype(np.int64) * D.nT + D.ti[U1.rows], "q": D.qh[U1.rows], "u1": U1.inv})
        k = a.merge(b, on=["g", "q"]).groupby("c2")["u1"].nunique()
        x = np.zeros(U2.n, bool)
        x[k.index.values[k.values >= 2]] = True
        N, Dn = self.agg(x, U2), self.agg(np.ones(U2.n), U2)
        self.per_stratum("U9", "v2_in_ge2_v1_units", "v2", div(N, Dn), Dn, N, Dn, dict(clusters=Dn[0]))

    def u8(self):
        D, nT = self.D, self.D.nT
        has = {}
        for ver, U in self.V.items():
            p = np.zeros((len(D.cells), nT), bool)
            m = U.usable >= 1
            p[U.ci[m], U.ti[m]] = True
            has[ver] = p
        P = has["v1"] & has["v2"]
        rpm = {}
        for ver, U in self.V.items():
            m = (U.usable >= 1) & P[U.ci, U.ti]
            Nr, Nm = self.agg(np.where(m, U.usable, 0), U), self.agg(m, U)
            rpm[ver] = (div(Nr, Nm), Nm, Nr)
            self.per_stratum("U8", "reads_per_molecule", ver, rpm[ver][0], Nm, Nr, Nm, dict(clusters=Nm[0]))
            allm = self.agg(np.ones(U.n), U)
            cls = U.cls.astype(str)
            if ver == "v2":
                cls = np.where((cls == "discarded") & U.mixed, "discarded_mixed", cls)
            for c in sorted(set(cls)):
                Nc = self.agg(cls == c, U)
                self.per_stratum("U8", f"class_{c}", ver, div(Nc, allm), allm, Nc, allm)
        self.per_stratum("U8", "reads_per_molecule", "v2-v1", rpm["v2"][0] - rpm["v1"][0], rpm["v2"][1], None, None,
                         dict(clusters=np.minimum(rpm["v1"][1][0], rpm["v2"][1][0])))

    def u4_u7(self):
        D, nT = self.D, self.D.nT
        for ver, U in self.V.items():
            m = np.isfinite(U.sd3)
            N, Dn = self.agg(np.where(m, U.sd3, 0), U), self.agg(m, U)
            self.per_stratum("U4", "mean_sd_end3", ver, div(N, Dn), Dn, N, Dn)
            mx = (U.plus > 0) & (U.minus > 0)
            N, Dn = self.agg(mx, U), self.agg(np.ones(U.n), U)
            self.per_stratum("U7", "strand_mixed", ver, div(N, Dn), Dn, N, Dn)
        ok = D.ub >= 0
        it = pd.DataFrame({"ci": D.ci[ok], "ti": D.ti[ok], "u": D.ub[ok]}).drop_duplicates()
        nc = it.groupby(["ti", "u"])["ci"].transform("nunique").values
        N = self.b.agg(nc >= 2, it["ci"].values, it["ti"].values, nT)
        Dd = self.b.agg(np.ones(len(it)), it["ci"].values, it["ti"].values, nT)
        self.per_stratum("U7", "raw_ub_in_ge2_cells", "raw", div(N, Dd), Dd, N, Dd)

    def c6(self):
        """Indel targets: molecules labelled MUT by the version's own ALT definition and label rule minus the rate
        under strict ALT (entry == alt) through the same label rule; base quality >= 20 for both versions."""
        D, nT = self.D, self.D.nT
        d = D.d
        ind = [i for i, t in enumerate(D.targets) if D.vc[t] == "indel"]
        if not ind:
            return
        tinfo = self._tinfo()
        chk = Counter()
        for ver, U in self.V.items():
            own = np.zeros(U.n, bool)
            strict = np.zeros(U.n, bool)
            den = np.zeros(U.n, bool)
            if ver == "v2":
                n = U.tr + U.ta + U.to
                m = np.isin(U.ti, ind) & (n >= NMIN)
                for u in np.flatnonzero(m):
                    own[u] = cc3.classify_counts(int(U.tr[u]), int(U.ta[u]), int(U.to[u]), FMIN, NMIN) == "MUT"
                    strict[u] = cc3.classify_counts(int(U.sr[u]), int(U.sa[u]), int(U.so[u]), FMIN, NMIN) == "MUT"
                den = m
            else:
                rows = U.rows
                sel = np.isin(D.ti[rows], ind) & d["in_pileup"].values[rows].astype(bool) & \
                    (d["bq_site"].values[rows] >= BQ) & (d["entry_raw"].values[rows] != "")
                ents = defaultdict(Counter)
                for u, e in zip(U.inv[sel], d["entry_raw"].values[rows][sel]):
                    ents[u].update(e.split(","))
                for u, c in ents.items():
                    if U.below[u]:
                        continue
                    t = tinfo[U.ti[u]]
                    o = v1_consensus_own(c, t["ref"], t["alt"])
                    chk["v1_own_eq_dump"] += int(o == U.cls[u])
                    chk["v1_own_n"] += 1
                    den[u] = True
                    own[u] = o == "MUT"
                    strict[u] = v1_consensus_strict(c, t["ref"], t["alt"]) == "MUT"
            negm = (D.cells.values == "neg")[U.ci]
            tumm = (D.cells.values == "tum")[U.ci]
            mr = np.array([D.cls[t] == "MR" for t in D.targets])[U.ti]
            for comp, cm, tm, lab in (("neg", negm, mr, "MR"), ("tum", tumm, mr, "MR"), ("tum", tumm, np.ones(U.n, bool), "allT"),
                                      ("neg", negm, np.ones(U.n, bool), "allT")):
                x = den & cm & tm
                Dd = self.agg(x, U)
                No, Ns = self.agg(own & x, U), self.agg(strict & x, U)
                ev = dict(molecules=Dd[0])
                for vc, tg, idx in [("indel", "ALL", ind)] + [("indel", D.targets[i], [i]) for i in ind]:
                    evs = dict(molecules=float(Dd[0][idx].sum()))
                    self.put("C6", f"own_minus_strict_{comp}_{lab}", vc, tg, ver,
                             fixw(div(No - Ns, Dd), Dd, idx, self.wfix),
                             div((No - Ns)[:, idx].sum(1), Dd[:, idx].sum(1)), **evs)
                    self.put("C6", f"own_mut_rate_{comp}_{lab}", vc, tg, ver, fixw(div(No, Dd), Dd, idx, self.wfix),
                             div(No[:, idx].sum(1), Dd[:, idx].sum(1)), **evs)
        self.meta["C6_check"] = dict(chk)

    def _tinfo(self):
        inp = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample").loc[self.S]
        out = []
        for l in open(inp["bed"]):
            if l.strip():
                c, s, e, r, a = l.rstrip("\n").split("\t")[:5]
                out.append(dict(chr=c, start=int(s), ref=r, alt=a))
        assert len(out) == self.D.nT
        return out

    def run(self, skip=()):
        for nm in ("u1", "u2", "u3", "u6", "u9", "u8", "u4_u7", "c6"):
            if nm in skip:
                continue
            t0 = time.time()
            getattr(self, nm)()
            log(f"  {nm} {time.time() - t0:.0f}s")
        return self.R


# ------------------------------------------------------------------------------------------- checks + U5
def checks(D, U1, U2):
    """Self-checks: v2 class re-derived from per-read counts == dump v2_class; fast clustering == cluster_umis."""
    out = {}
    r = U2.wr
    pres = U2.inpile
    eq = tot = 0
    for u in np.flatnonzero(pres):
        k = cc3.classify_counts(int(r[u]), int(U2.wa[u]), int(U2.wo[u]), FMIN, NMIN)
        eq += int(k == U2.cls[u])
        tot += 1
    out["v2_class_rederived"] = f"{eq}/{tot}"
    assert eq == tot, out
    # fast clustering vs umi_grouping.cluster_umis on observed v2 bundles (raw UB counts per cell x target)
    rng = np.random.default_rng(5)
    g = U2.ci.astype(np.int64) * D.nT + U2.ti
    ug_ = np.unique(g)
    pick = rng.choice(ug_, size=min(1500, len(ug_)), replace=False)
    same = 0
    for gg in pick:
        us = np.flatnonzero(g == gg)
        cnt = Counter()
        for u in us:
            for s_, c_ in zip(U2.mem_str[U2.mem_ptr[u]:U2.mem_ptr[u + 1]], U2.mem_cnt[U2.mem_ptr[u]:U2.mem_ptr[u + 1]]):
                cnt[D.STR[s_]] += int(c_)
        ref = ug.cluster_umis(dict(cnt), max_ld=MAX_LD, ratio=RATIO, small_reads=SMALL)
        s = list(cnt)
        L = cdist(s, s, scorer=LV.distance, dtype=np.int32, workers=1)
        fast = cluster_fast(s, [cnt[x] for x in s], L)
        a = {}
        ok = True
        for x, f in zip(s, fast):
            if a.setdefault(ref[x], f) != f:
                ok = False
        ok &= len(set(fast)) == len(set(ref.values()))
        same += int(ok)
    out["cluster_fast_eq_cluster_umis"] = f"{same}/{len(pick)}"
    assert same == len(pick), out
    return out


def u5(D, U1, U2, seed=55):
    """Exploratory (PALM14E): molecules per covered cell x target after downsampling reads to 25/50/75 %. v2 is
    re-clustered with cluster_umis on the thinned reads; v1 counts units keeping >= 1 / >= min_reads records
    (umi_tools is not re-run)."""
    rng = np.random.default_rng(seed)
    d = D.d
    rows = []
    m2 = d["v2_in"].values.astype(bool) & (D.ub >= 0)
    g2 = D.ci[m2].astype(np.int64) * D.nT + D.ti[m2]
    s2 = D.ub[m2]
    m1 = d["v1_in"].values.astype(bool)
    for f in (0.25, 0.5, 0.75, 1.0):
        keep = rng.random(m2.sum()) < f if f < 1 else np.ones(m2.sum(), bool)
        df = pd.DataFrame({"g": g2[keep], "s": s2[keep]}).value_counts().reset_index(name="n")
        nmol = []
        for gg, x in df.groupby("g"):
            cl = ug.cluster_umis({D.STR[a]: int(b) for a, b in zip(x["s"], x["n"])}, max_ld=MAX_LD, ratio=RATIO, small_reads=SMALL)
            nmol.append(len(set(cl.values())))
        k1 = rng.random(m1.sum()) < f if f < 1 else np.ones(m1.sum(), bool)
        u1n = pd.Series(U1.inv[k1]).value_counts()
        rows.append(dict(frac=f, v2_bundles=len(nmol), v2_mol_per_bundle=float(np.mean(nmol)),
                         v1_units_ge1=int((u1n >= 1).sum()), v1_units_ge2=int((u1n >= 2).sum())))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- driver
def load_sr(S, D):
    p = f"{SRDIR}/{S}.tsv.gz"
    if S not in PALM or not os.path.exists(p):
        return None
    sr = pd.read_csv(p, sep="\t")
    sr["ci"] = pd.Index(D.cells.index).get_indexer(sr["cell"])
    sr["ti"] = pd.Index(D.targets).get_indexer(sr["T"])
    sr = sr[(sr["ci"] >= 0) & (sr["ti"] >= 0)].reset_index(drop=True)
    return sr


def rows_of(S, R, tag=None):
    out = []
    for (metric, arm, vc, target, ver), v in R.items():
        a = v["arr"]
        lo, hi = pct(a[1:])
        r = dict(sample=S, metric=metric, arm=arm, vc=vc, target=target, ver=ver, est=float(a[0]), lo=lo, hi=hi)
        if v["nat"] is not None:
            r["nat"] = float(v["nat"][0])
            r["nat_lo"], r["nat_hi"] = pct(v["nat"][1:])
        r.update({k: float(x) for k, x in v["ev"].items()})
        out.append(r)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("S")
    ap.add_argument("B", type=int)
    ap.add_argument("--dump", default=None, help="dump name under q110_readdump/out (default S)")
    ap.add_argument("--noise", default=None, help="second dump (umi_tools seed 1) for v1 delta_noise")
    ap.add_argument("--nnull", type=int, default=200)
    ap.add_argument("--seed", type=int, default=112)
    ap.add_argument("--skip", default="")
    a = ap.parse_args()
    t0 = time.time()
    assert hashlib.sha256(open(KEY, "rb").read()).hexdigest() == KEY_SHA, "target-class key changed"
    S = a.S
    od = os.path.join(a.outdir, S)
    os.makedirs(od, exist_ok=True)
    D = Data(S, a.dump or S)
    U1, U2 = Units(D, "v1"), Units(D, "v2")
    log(f"units: v1 {U1.n}, v2 {U2.n}")
    meta = dict(sample=S, dump=a.dump or S, B=a.B, nnull=a.nnull, seed=a.seed, cells=int(len(D.cells)),
                compartments=D.cells.value_counts().to_dict(), v1_units=int(U1.n), v2_clusters=int(U2.n),
                targets={t: dict(vc=D.vc[t], cls=D.cls[t]) for t in D.targets})
    meta["checks"] = checks(D, U1, U2)
    log("checks", meta["checks"])
    boot = Boot(D.cells.values, a.B, a.seed)
    sr = load_sr(S, D)
    skip = set(x for x in a.skip.split(",") if x)
    suite = Suite(S, D, U1, U2, boot, a, a.seed, sr)
    R = suite.run(skip)
    meta.update(suite.meta)
    meta["wfix"] = dict(zip(D.targets, suite.wfix.tolist()))
    pd.DataFrame(rows_of(S, R)).to_csv(f"{od}/metrics.tsv", sep="\t", index=False)
    if S == "PALM14_E" and "u5" not in skip:
        u5(D, U1, U2).to_csv(f"{od}/u5_saturation.tsv", sep="\t", index=False)
    if a.noise:
        Dn = Data(S, a.noise, cells=D.cells)
        V1n = Units(Dn, "v1")
        U2n = Units(Dn, "v2")
        assert U2n.n == U2.n, "v2 differs between the seed dumps"
        # v1 from the seed-1 dump (v2 identical by #110); same resamples, same null RNG seeds
        suite_n = Suite(S, Dn, V1n, U2n, boot, a, a.seed, load_sr(S, Dn))
        Rn = suite_n.run(skip | {"u1", "u6", "u9", "u4_u7"})  # metrics with a v1 alarm only
        diff = {}
        for k, v in Rn.items():
            if k in R and ("v1" in k[4]):
                x = dict(arr=v["arr"] - R[k]["arr"], nat=None if v["nat"] is None or R[k]["nat"] is None else v["nat"] - R[k]["nat"],
                         ev=R[k]["ev"])
                diff[k] = x
        pd.DataFrame(rows_of(S, diff)).to_csv(f"{od}/noise_v1seed.tsv", sep="\t", index=False)
        meta["noise_dump"] = a.noise
    meta["seconds"] = round(time.time() - t0)
    json.dump(meta, open(f"{od}/meta.json", "w"), indent=1, default=str)
    log(f"done {S} {meta['seconds']}s")


if __name__ == "__main__":
    main()
