#!/usr/bin/env python3
"""Ticket #157 (map #106; report (A) #149): per-target U3 reference arm for one patient.

  u3ref157.py <outdir> <S> <B> [--dump NAME] [--seed 112] [--thr 0.13]

Re-uses q112's U3 definitions verbatim (umiqc112.py, imported): clusters (v1 units / v2 clusters) with >= 3 usable
primary reads under the strict (headline) or tolerant allele rule; mixed = min(REF, ALT) / n >= 0.2; reference arm =
negative-control cells x myeloid-restricted (MR) targets of the variant class; test arm = cells with >= 2 REF and
>= 2 ALT primary reads at the target; reference reweighted to the test size distribution in q112's size bins;
target values combined with q112's fixed weights (v1 covered pairs). Same cell bootstrap (seed 112) as q112, so the
pooled reference reproduces q112's ref_rw exactly (asserted when the dump is the full one).

Per MR target T of the class (descriptive, post hoc):
  raw          negative-control mixing rate at T (mixed / clusters), cell-bootstrap CI; plus size bands
  alone_rw     the pooled reference if T alone formed it (reweighted to the class's test sizes)
  loo_rw       the pooled reference with T left out (size bins re-fixed on the remaining reference)
  loo_excess   U3 excess with T left out of the reference only; loo_excess_both: of both arms
Pre-registered reading (ticket #157), per version x rule x class: "one target" if some T's loo_rw point estimate
is <= thr (0.13, the highest pooled reference in the other patients); the named target is the one with the lowest
loo_rw. Otherwise "spread". The U3 flag count and alarm rule are not touched. Headline: v1, strict.
Aggregate output only, targets as T1..Tn.
"""
import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, "/beegfs/scratch/ieo6129/scmseq/q112_umiqc/code")
import umiqc112 as q  # noqa: E402  q112 @ research/112-umi-qc 8926076

Q112 = "/beegfs/scratch/ieo6129/scmseq/q112_umiqc/out/full/collect/metrics_all.tsv"
SIZES = list(range(3, 22))  # 21 = "> 20", as in q112


def bins_of(cnt):
    """q112's size bins from reference cluster counts per size (index 0..21)."""
    bins, cur, acc = {}, [], 0
    for s in SIZES:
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
    return bins


def ci(arr):
    arr = np.asarray(arr, float)
    lo, hi = q.pct(arr[1:])
    return float(arr[0]), lo, hi


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("S")
    ap.add_argument("B", type=int)
    ap.add_argument("--dump", default=None)
    ap.add_argument("--seed", type=int, default=112)
    ap.add_argument("--thr", type=float, default=0.13)
    a = ap.parse_args()
    t0 = time.time()
    assert hashlib.sha256(open(q.KEY, "rb").read()).hexdigest() == q.KEY_SHA, "target-class key changed"
    S, dump = a.S, a.dump or a.S
    od = os.path.join(a.outdir, S)
    os.makedirs(od, exist_ok=True)
    D = q.Data(S, dump)
    V = {"v1": q.Units(D, "v1"), "v2": q.Units(D, "v2")}
    boot = q.Boot(D.cells.values, a.B, a.seed)
    nT, TG = D.nT, D.targets
    agg = lambda m, U: boot.agg(m, U.ci, U.ti, nT)  # noqa: E731
    # q112 fixed weights
    U1 = V["v1"]
    lab = np.isin(U1.cls, ["WT", "MUT"])
    cov = np.zeros((len(D.cells), nT), bool)
    cov[U1.ci[lab], U1.ti[lab]] = True
    wfix = cov.sum(0).astype(float)
    # q112 test cells
    d = D.d
    prim = (d["kind"].values == "prim") & d["usable"].values.astype(bool)
    ast = d["allele_strict"].values
    rr = np.zeros((len(D.cells), nT))
    aa = np.zeros((len(D.cells), nT))
    np.add.at(rr, (D.ci[prim & (ast == "REF")], D.ti[prim & (ast == "REF")]), 1)
    np.add.at(aa, (D.ci[prim & (ast == "ALT")], D.ti[prim & (ast == "ALT")]), 1)
    testcell = (rr >= 2) & (aa >= 2)
    negc = D.cells.values == "neg"
    mr = np.array([D.cls[t] == "MR" for t in TG])
    vct = np.array([D.vc[t] for t in TG])
    tgt_rows, pool_rows, dec_rows, checks = [], [], [], {}
    for rule in ("strict", "tol"):
        for ver, U in V.items():
            r, al, o = (U.sr, U.sa, U.so) if rule == "strict" else (U.tr, U.ta, U.to)
            n = r + al + o
            big = n >= 3
            mix = big & (np.minimum(r, al) / np.maximum(n, 1) >= 0.2)
            test = big & testcell[U.ci, U.ti]
            ref = big & negc[U.ci] & mr[U.ti]
            size = np.minimum(n, 21).astype(int)
            Rd = {s: agg(ref & (size == s), U) for s in SIZES}
            Rn = {s: agg(mix & ref & (size == s), U) for s in SIZES}
            Tds = {s: agg(test & (size == s), U) for s in SIZES}
            Tn, Td = agg(mix & test, U), agg(test, U)
            obs = q.div(Tn, Td)

            def rw(refT, testT):
                cnt = np.zeros(22)
                for s in SIZES:
                    cnt[s] = Rd[s][0, refT].sum()
                bins = bins_of(cnt)
                exp_ = np.zeros_like(Td)
                for bl in sorted(set(bins.values())):
                    ss = [s for s in SIZES if bins[s] == bl]
                    R = q.div(sum(Rn[s][:, refT].sum(1) for s in ss), sum(Rd[s][:, refT].sum(1) for s in ss))
                    exp_ += sum(Tds[s] for s in ss) * R[:, None]
                refrw = q.div(exp_, Td)
                return (q.fixw(refrw, Td, testT, wfix), q.div(exp_[:, testT].sum(1), Td[:, testT].sum(1)),
                        q.fixw(obs - refrw, Td, testT, wfix))

            for vc in ("SNV", "indel"):
                idx = [i for i in range(nT) if vct[i] == vc]
                mrT = [i for i in idx if mr[i]]
                nref = sum(Rd[s][0, mrT].sum() for s in SIZES) if mrT else 0
                if not mrT or nref == 0 or Td[0, idx].sum() == 0:
                    continue
                base = dict(sample=S, rule=rule, ver=ver, vc=vc)
                est, nat, exc = rw(mrT, idx)
                rawN = sum(Rn[s][:, mrT].sum(1) for s in SIZES)
                rawD = sum(Rd[s][:, mrT].sum(1) for s in SIZES)
                pr = dict(base, clusters_ref=float(rawD[0]), mixed_ref=float(rawN[0]), clusters_test=float(Td[0, idx].sum()))
                for k, arr in (("ref_rw", est), ("ref_rw_nat", nat), ("excess", exc), ("ref_raw", q.div(rawN, rawD))):
                    pr[k], pr[k + "_lo"], pr[k + "_hi"] = ci(arr)
                pool_rows.append(pr)
                loo_best = None
                for t in mrT:
                    rd_t = sum(Rd[s][:, t] for s in SIZES)
                    rn_t = sum(Rn[s][:, t] for s in SIZES)
                    row = dict(base, target=TG[t], clusters_ref=float(rd_t[0]), mixed_ref=float(rn_t[0]),
                               neg_cells=int(np.unique(U.ci[ref & (U.ti == t)]).size),
                               share_of_mixed=float(rn_t[0] / rawN[0]) if rawN[0] > 0 else np.nan,
                               share_of_clusters=float(rd_t[0] / rawD[0]))
                    row["raw"], row["raw_lo"], row["raw_hi"] = ci(q.div(rn_t, rd_t))
                    for blab, lo, hi in (("3-4", 3, 4), ("5-9", 5, 9), (">=10", 10, 21)):
                        nn = sum(Rn[s][0, t] for s in range(lo, hi + 1))
                        dd = sum(Rd[s][0, t] for s in range(lo, hi + 1))
                        row[f"raw_{blab}"] = nn / dd if dd > 0 else np.nan
                        row[f"n_{blab}"] = float(dd)
                    if rd_t[0] > 0:
                        e_alone = rw([t], idx)[0]
                        row["alone_rw"], row["alone_rw_lo"], row["alone_rw_hi"] = ci(e_alone)
                    rest = [x for x in mrT if x != t]
                    if rest and sum(Rd[s][0, rest].sum() for s in SIZES) > 0:
                        e_l, _, x_l = rw(rest, idx)
                        row["loo_rw"], row["loo_rw_lo"], row["loo_rw_hi"] = ci(e_l)
                        row["loo_excess"], row["loo_excess_lo"], row["loo_excess_hi"] = ci(x_l)
                        tb = [i for i in idx if i != t]
                        if Td[0, tb].sum() > 0:
                            row["loo_excess_both"], row["loo_excess_both_lo"], row["loo_excess_both_hi"] = ci(rw(rest, tb)[2])
                        if loo_best is None or row["loo_rw"] < loo_best[1]:
                            loo_best = (TG[t], row["loo_rw"])
                    tgt_rows.append(row)
                dec = dict(base, pooled_ref_rw=pr["ref_rw"], mr_targets=len(mrT), thr=a.thr,
                           min_loo_target=loo_best[0] if loo_best else None,
                           min_loo_rw=loo_best[1] if loo_best else np.nan)
                dec["reading"] = ("one target" if loo_best and loo_best[1] <= a.thr else "spread")
                dec_rows.append(dec)
                # reproduce q112
                if dump == S and os.path.exists(Q112):
                    m = pd.read_csv(Q112, sep="\t")
                    m = m[(m["sample"] == S) & (m["metric"] == "U3") & (m["arm"] == f"ref_rw_{rule}") & (m["vc"] == vc)
                          & (m["target"] == "ALL") & (m["ver"] == ver)]
                    if len(m):
                        g = m.iloc[0]
                        ok = abs(g["est"] - pr["ref_rw"]) < 1e-9 and abs(g["lo"] - pr["ref_rw_lo"]) < 1e-9 \
                            and abs(g["hi"] - pr["ref_rw_hi"]) < 1e-9 and abs(g["nat"] - pr["ref_rw_nat"]) < 1e-9
                        checks[f"{rule}/{ver}/{vc}"] = bool(ok)
                        assert ok, f"q112 ref_rw not reproduced {rule} {ver} {vc}: {g['est']} vs {pr['ref_rw']}"
            q.log(f"{rule} {ver} done")
    pd.DataFrame(tgt_rows).to_csv(f"{od}/per_target.tsv", sep="\t", index=False)
    pd.DataFrame(pool_rows).to_csv(f"{od}/pooled.tsv", sep="\t", index=False)
    pd.DataFrame(dec_rows).to_csv(f"{od}/reading.tsv", sep="\t", index=False)
    meta = dict(sample=S, dump=dump, B=a.B, seed=a.seed, thr=a.thr, cells=int(len(D.cells)),
                compartments=D.cells.value_counts().to_dict(), v1_units=int(V["v1"].n), v2_clusters=int(V["v2"].n),
                q112_reproduced=checks, seconds=round(time.time() - t0))
    json.dump(meta, open(f"{od}/meta.json", "w"), indent=1, default=str)
    q.log(f"done {S} {meta['seconds']}s")


if __name__ == "__main__":
    main()
