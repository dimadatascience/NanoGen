#!/usr/bin/env python3
"""Ticket #112 (map #106): apply the frozen catalogue's rules (qc-catalogue.md @ f10195c section 1-2, C6 of section 3,
amendment 70a71bd) to the per-patient outputs of umiqc112.py: delta_noise for v1 from the PALM14E umi_tools-seed pair,
evaluability minimums, alarms, the U6 headline switch and the flag rule.

  collect112.py <outdir>   -> <outdir>/collect/{alarms,flags,noise_floor,metrics_all}.tsv (aggregate only)
"""
import json
import os
import sys

import numpy as np
import pandas as pd

PATIENTS = ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E", "AML4", "AML5", "sAML1"]
DEEP = "PALM14_E"


def rd(p):
    return pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""])


def sel(M, **kw):
    m = np.ones(len(M), bool)
    for k, v in kw.items():
        m &= (M[k].isin(v) if isinstance(v, (list, tuple, set)) else (M[k] == v)).values
    return M[m]


def noise_table(outdir):
    p = f"{outdir}/{DEEP}/noise_v1seed.tsv"
    if not os.path.exists(p):
        return pd.DataFrame(columns=["metric", "arm", "vc", "ver", "delta_noise"])
    N = sel(rd(p), target="ALL")
    N = N.assign(delta_noise=np.nanmax(np.abs(N[["lo", "hi"]].values), axis=1))
    return N[["metric", "arm", "vc", "ver", "est", "lo", "hi", "delta_noise"]]


def dnoise(N, metric, arm, vc, ver):
    for v in (vc, "all"):
        x = N[(N.metric == metric) & (N.arm == arm) & (N.vc == v) & (N.ver == ver)]
        if len(x) and np.isfinite(x["delta_noise"].iloc[0]):
            return float(x["delta_noise"].iloc[0])
    return 0.0


def alarms(M, N):
    A = []

    def add(r, tier, name, ev, note, delta, fired, ref=""):
        A.append(dict(sample=r["sample"], metric=r["metric"], tier=tier, alarm=name, vc=r["vc"], target=r["target"],
                      ver=r["ver"], est=r["est"], lo=r["lo"], hi=r["hi"], nat=r.get("nat", np.nan), evaluable=bool(ev),
                      eval_basis=note, delta=delta, reference=ref, fired=(bool(fired) if ev else None)))

    T = sel(M, target="ALL", vc=["SNV", "indel"])
    # U1 over-split (v2 only); the deficit is reported, not alarmed
    for _, r in sel(T, metric="U1", arm="excess", ver="v2").iterrows():
        add(r, "headline", "U1 over-split (v2 excess over cross-cell null)", r["pairs_ge5"] >= 50,
            f"pairs >= 5 UMIs: {r['pairs_ge5']:.0f}", 0.02, r["lo"] > 0.02, "size-matched cross-cell null")
    # U2 (PALM only)
    u2om = {}
    for _, r in sel(T, metric="U2", arm="over_split", ver="v2").iterrows():
        add(r, "headline", "U2 over-split (v2)", r["sr_common"] >= 200, f"SR UMIs matched by both: {r['sr_common']:.0f}",
            0.10, r["lo"] > 0.10, "short-read anchor")
    for _, r in sel(T, metric="U2", arm="over_merge_excess", ver="v2-v1").iterrows():
        d = max(0.02, dnoise(N, "U2", "over_merge_v1_omtargets", r["vc"], "v1"))
        ev = np.isfinite(r["est"]) and r["sr_common"] >= 200
        u2om[(r["sample"], r["vc"])] = ev
        add(r, "headline", "U2 over-merge ((v2 - v1) - allowance)", ev,
            f"SR UMIs at median-SR>=2 targets: {r['sr_common']:.0f}", d, r["lo"] > d, "short-read anchor + v1")
    # U3: headline at SNVs, supporting at indels, per version
    for _, r in sel(T, metric="U3", arm="excess_strict", ver=["v1", "v2"]).iterrows():
        # PALM14E has no MR target, so its seed pair has no U3 reference arm: the v1 floor comes from the test arm
        d = max(0.02, dnoise(N, "U3", "excess_strict", r["vc"], "v1") or dnoise(N, "U3", "test_strict", r["vc"], "v1")) \
            if r["ver"] == "v1" else 0.02
        ev = np.isfinite(r["est"]) and r.get("clusters_test", 0) >= 1000 and r.get("clusters_ref", 0) >= 1000
        add(r, "headline" if r["vc"] == "SNV" else "supporting", f"U3 allele purity ({r['ver']})", ev,
            f"clusters test {r.get('clusters_test', 0):.0f} / ref {r.get('clusters_ref', 0):.0f}", d, r["lo"] > d,
            "negative-control MR clusters, size-reweighted")
    # U6: headline where U2's over-merge arm is not evaluable
    for _, r in sel(T, metric="U6", arm="excess", ver="v2").iterrows():
        om = u2om.get((r["sample"], r["vc"]), False)
        add(r, "supporting" if om else "headline", "U6 cluster diameter > 4 (v2 excess over chance)",
            r["clusters"] >= 500, f"clusters {r['clusters']:.0f}; U2 over-merge evaluable: {om}", 0.01, r["lo"] > 0.01,
            "chance-collision rate")
    # supporting
    for _, r in sel(T, metric="U9", arm="v2_in_ge2_v1_units", ver="v2").iterrows():
        add(r, "supporting", "U9 v1 double-count / emulation check", r["clusters"] >= 500, f"clusters {r['clusters']:.0f}",
            0.0, r["hi"] <= 0)
    for _, r in sel(T, metric="U8", arm="reads_per_molecule", ver="v2-v1").iterrows():
        d = dnoise(N, "U8", "reads_per_molecule", r["vc"], "v1")
        add(r, "supporting", "U8 v2 reads per molecule >= v1", r["clusters"] >= 500, f"molecules {r['clusters']:.0f}",
            d, r["hi"] < -d)
    # C6 (indels; negative-control cells at myeloid-restricted indel targets)
    for _, r in sel(M, metric="C6", arm="own_minus_strict_neg_MR", target="ALL", ver=["v1", "v2"]).iterrows():
        d = max(0.02, dnoise(N, "C6", "own_minus_strict_neg_allT", "indel", "v1")) if r["ver"] == "v1" else 0.02
        add(r, "headline", f"C6 indel own-ALT minus strict-ALT ({r['ver']})", r["molecules"] >= 1000,
            f"negative-control molecules {r['molecules']:.0f}", d, r["lo"] > d, "strict ALT, same label rule")
    A = pd.DataFrame(A)
    # strata where no over-merge guard is evaluable
    G = []
    for S in sorted(A["sample"].unique()):
        for vc in ("SNV", "indel"):
            a = A[(A["sample"] == S) & (A["vc"] == vc)]
            om = a[a["alarm"].str.startswith("U2 over-merge")]["evaluable"].any()
            u6 = a[a["alarm"].str.startswith("U6")]["evaluable"].any()
            has_targets = a["alarm"].str.startswith("U6").any()  # U6 rows exist only where the class has clusters
            if has_targets and not om and not u6:
                G.append(dict(sample=S, vc=vc, note="no over-merge guard evaluable"))
    return A, pd.DataFrame(G)


def flags(A):
    rows = []
    for (alarm, ver), g in A[A["tier"] == "headline"].groupby(["alarm", "ver"]):
        ev = g[g["evaluable"]]
        evp = sorted(ev["sample"].unique())
        fp = sorted(ev[ev["fired"] == True]["sample"].unique())  # noqa: E712
        flag = "yes" if len(fp) >= 2 else ("PALM14E-only" if fp == [DEEP] else "no")
        rows.append(dict(alarm=alarm, ver=ver, evaluable_patients=len(evp), fired_patients=len(fp), fired="/".join(fp),
                         flag=flag, shown=f"{len(fp)}/{len(evp)}"))
    return pd.DataFrame(rows)


def main():
    outdir = sys.argv[1]
    pats = [S for S in PATIENTS if os.path.exists(f"{outdir}/{S}/metrics.tsv")]
    M = pd.concat([rd(f"{outdir}/{S}/metrics.tsv") for S in pats], ignore_index=True)
    os.makedirs(f"{outdir}/collect", exist_ok=True)
    N = noise_table(outdir)
    A, G = alarms(M, N)
    F = flags(A)
    M.to_csv(f"{outdir}/collect/metrics_all.tsv", sep="\t", index=False)
    N.to_csv(f"{outdir}/collect/noise_floor.tsv", sep="\t", index=False)
    A.to_csv(f"{outdir}/collect/alarms.tsv", sep="\t", index=False)
    F.to_csv(f"{outdir}/collect/flags.tsv", sep="\t", index=False)
    G.to_csv(f"{outdir}/collect/no_overmerge_guard.tsv", sep="\t", index=False)
    meta = {S: json.load(open(f"{outdir}/{S}/meta.json")) for S in pats}
    json.dump({S: dict(checks=m.get("checks"), C6_check=m.get("C6_check"), seconds=m.get("seconds"),
                       U2_om_targets=m.get("U2_om_targets"), U6_v1_max_diameter=m.get("U6_v1_max_diameter"),
                       U6_null_reclustered_bundles=m.get("U6_null_reclustered_bundles")) for S, m in meta.items()},
              open(f"{outdir}/collect/checks.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(F.to_string(index=False))


if __name__ == "__main__":
    main()
