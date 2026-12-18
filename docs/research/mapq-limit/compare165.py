"""Compare v2 at MAPQ 15 and 10 against MAPQ 20 (ticket #165, map #106). Aggregate output only.

Per patient x variant class (SNV / indel), from mapq165.py outputs:
  1 reads      records x bundle entering grouping (primary, UB, MAPQ >= limit), the extra ones vs MAPQ 20,
               and the MAPQ of the extra ones (bands 10-14, 15-19); all cells of the run.
  2 molecules  clusters (cell x target x cluster), labelled UMIs (WT + MUT + OTH), n = WT + MUT per covered
               QC cell x target (covered: n >= 1), share of QC cell x target rows covered; pooled P_s.
  3 calls      MUT / WT / NA transitions from MAPQ 20, tumour (Leukemic) and negative-control (T/B/NK) QC
               cells, at WES-clonal targets and at all targets.
  4 clean      usable reads by band (kept: MAPQ >= 20; extra: limit <= MAPQ < 20): REF / ALT / OTH shares;
               discordance with their cluster's label (WT->REF, MUT->ALT, OTH->OTH); mixed clusters
               (REF and ALT reads, >= n_min usable) per labelled-or-discarded cluster; clusters made only of
               extra reads and their classes.
Compartments, clonal sets and T labels as #113 (common89.load rule, C.CLONAL, BED order).
usage: compare165.py <q165 out dir> <collect dir> [samples...]
"""
import json
import os
import sys
from glob import glob

import numpy as np
import pandas as pd

W = "/beegfs/scratch/ieo6129/scmseq"
sys.path.insert(0, f"{W}/q65_probe/code/NanoGen-v3/bin/long_reads")   # score_lib (via common89) imports it
sys.path.insert(0, f"{W}/q89_score/code")
import common89 as C  # noqa: E402

KEY = f"{W}/q116_classkey/target_class_key.tsv"
MQ = [20, 15, 10]
NMIN, FMIN = 3, 0.6


def tmap(S, tids):
    inp = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample").loc[S]
    out = {}
    for i, (c, s, e, r, a) in enumerate(C.bed_keys(inp["bed"])):
        cand = {f"{c}:{p}:{r}>{a}" for p in (s, s + 1, e)}
        hit = [t for t in tids if t in cand]
        assert len(hit) == 1, (S, i)
        out[hit[0]] = f"T{i + 1}"
    return out


def compartments(S):
    inputs = pd.read_csv(f"{W}/q79_full/sheets/inputs.tsv", sep="\t").set_index("sample")
    qc = C.read_list(inputs.loc[S, "qc"])
    neg = C.read_list(inputs.loc[S, "negatives"]) & qc
    lab = C.read_labels(C.label_path(S))
    leuk = {b for b, c in lab.items() if c == "Leukemic"} & qc
    return qc, neg, leuk


def classify(r, a, o):
    u = r + a + o
    cls = np.full(len(u), "discarded", dtype=object)
    for lab, x in (("OTH", o), ("MUT", a), ("WT", r)):
        cls = np.where((x >= NMIN) & (x / np.maximum(u, 1) >= FMIN), lab, cls)
    return np.where(u < NMIN, "sub-n_min", cls)


def one(out, S):
    vc = pd.read_csv(KEY, sep="\t").query("sample == @S").set_index("target")["variant_class"]
    qc, neg, leuk = compartments(S)
    clonal = set(C.CLONAL.get(S, []))
    R = {}
    # ---------------- calls and counts
    calls = None
    for m in MQ:
        d = pd.read_csv(f"{out}/{S}/{S}_m{m}.csv", usecols=["cell", "target_id", "WT", "MUT", "OTH", "genotype"])
        d = d.rename(columns={c: f"{c}_{m}" for c in ("WT", "MUT", "OTH", "genotype")})
        calls = d if calls is None else calls.merge(d, on=["cell", "target_id"], how="outer", validate="1:1")
    assert calls.notna()[[f"WT_{m}" for m in MQ]].all().all(), "row sets differ between arms"
    tm = tmap(S, calls["target_id"].unique())
    calls["T"] = calls["target_id"].map(tm)
    calls["vc"] = calls["T"].map(vc)
    calls["bc"] = calls["cell"].map(C.bare)
    calls = calls[calls["bc"].isin(qc)].copy()
    calls["comp"] = np.where(calls["bc"].isin(neg), "neg", np.where(calls["bc"].isin(leuk), "tum", "other"))
    calls["clonal"] = calls["T"].isin(clonal)
    for m in MQ:
        calls[f"g_{m}"] = calls[f"genotype_{m}"].fillna("NA")
        calls[f"n_{m}"] = calls[f"WT_{m}"] + calls[f"MUT_{m}"]
    rows2, rows3 = [], []
    for v, g in list(calls.groupby("vc")) + [("all", calls)]:
        for m in MQ:
            cov = g[f"n_{m}"] >= 1
            rows2.append(dict(sample=S, vc=v, mapq=m, qc_rows=len(g),
                              labelled_umis=int(g[[f"WT_{m}", f"MUT_{m}", f"OTH_{m}"]].sum().sum()),
                              oth_umis=int(g[f"OTH_{m}"].sum()), covered_rows=int(cov.sum()),
                              share_covered=round(cov.mean(), 4),
                              umis_per_covered=round(g.loc[cov, f"n_{m}"].mean(), 3) if cov.any() else np.nan,
                              rows_n_changed=int((g[f"n_{m}"] != g["n_20"]).sum()),
                              rows_n_up=int((g[f"n_{m}"] > g["n_20"]).sum()),
                              rows_n_down=int((g[f"n_{m}"] < g["n_20"]).sum())))
        for m in MQ[1:]:
            for comp in ("tum", "neg"):
                for scope in ("clonal", "all"):
                    h = g[(g["comp"] == comp) & (g["clonal"] | (scope == "all"))]
                    if scope == "clonal" and not clonal:
                        continue
                    ct = pd.crosstab(h["g_20"], h[f"g_{m}"])
                    rec = dict(sample=S, vc=v, mapq=m, comp=comp, scope=scope, rows=len(h))
                    for a in ("MUT", "WT", "NA"):
                        for b in ("MUT", "WT", "NA"):
                            rec[f"{a}>{b}"] = int(ct.loc[a, b]) if a in ct.index and b in ct.columns else 0
                    rec["MUT_20"] = int((h["g_20"] == "MUT").sum())
                    rec["WT_20"] = int((h["g_20"] == "WT").sum())
                    rec[f"MUT_m"] = int((h[f"g_{m}"] == "MUT").sum())
                    rec[f"WT_m"] = int((h[f"g_{m}"] == "WT").sum())
                    rec["changed"] = int((h["g_20"] != h[f"g_{m}"]).sum())
                    rows3.append(rec)
    # pooled P_s per target
    ps = []
    for m in MQ:
        t = pd.read_csv(f"{out}/{S}/{S}_m{m}_targets.csv")
        t["T"] = t["target_id"].map(tm)
        ps.append(t.set_index("T")[["N", "w", "P_s", "mixed_discarded", "subnmin_umis"]].add_suffix(f"_{m}"))
    ps = pd.concat(ps, axis=1)
    ps["vc"] = ps.index.map(vc)
    rows_ps = []
    for v, g in ps.groupby("vc"):
        for m in MQ[1:]:
            ratio = g[f"P_s_{m}"] / g["P_s_20"]
            rows_ps.append(dict(sample=S, vc=v, mapq=m, targets=len(g),
                                Ps_ratio_median=round(float(ratio.median()), 3),
                                Ps_ratio_min=round(float(ratio.min()), 3), Ps_ratio_max=round(float(ratio.max()), 3),
                                targets_Ps_up=int((ratio > 1 + 1e-9).sum()), targets_Ps_down=int((ratio < 1 - 1e-9).sum())))
    # ---------------- reads
    cols = ["cell", "T", "mapq", "in_pileup", "usable", "allele", "c20", "c15", "c10"]
    rd = pd.concat([pd.read_pickle(p)[cols] for p in sorted(glob(f"{out}/{S}/reads/part-*.pkl.gz"))],
                   ignore_index=True)
    rd["vc"] = rd["T"].map(vc)
    rows1, rows4, rows_t = [], [], []
    for Tn, g in rd.groupby("T"):
        base = int((g["mapq"] >= 20).sum())
        rows_t.append(dict(sample=S, T=Tn, vc=vc[Tn], records_20=base,
                           extra_15=int(((g["mapq"] >= 15) & (g["mapq"] < 20)).sum()),
                           extra_10=int(((g["mapq"] >= 10) & (g["mapq"] < 20)).sum()),
                           cells_with_extra_10=int(g.loc[(g["mapq"] >= 10) & (g["mapq"] < 20), "cell"].nunique())))
    for v, g in list(rd.groupby("vc")) + [("all", rd)]:
        base = int((g["mapq"] >= 20).sum())
        for m in MQ:
            enter = int((g["mapq"] >= m).sum())
            ex = g[(g["mapq"] >= m) & (g["mapq"] < 20)]
            rows1.append(dict(sample=S, vc=v, mapq=m, records_entering=enter, extra_vs_20=enter - base,
                              extra_pct=round(100 * (enter - base) / base, 2) if base else np.nan,
                              extra_mapq_10_14=int((ex["mapq"] < 15).sum()),
                              extra_mapq_15_19=int((ex["mapq"] >= 15).sum()),
                              extra_mapq_median=float(ex["mapq"].median()) if len(ex) else np.nan,
                              clusters=int(g.loc[g[f"c{m}"] >= 0, ["cell", "T", f"c{m}"]].drop_duplicates().shape[0]),
                              below_10=int((g["mapq"] < 10).sum())))
        for m in MQ:
            sub = g[(g[f"c{m}"] >= 0) & g["in_pileup"]].copy()
            sub["band"] = np.where(sub["mapq"] >= 20, "kept", "extra")
            us = sub[sub["usable"]]
            agg = (us.assign(r=us["allele"] == "REF", a=us["allele"] == "ALT", o=us["allele"] == "OTH",
                             x=us["band"] == "extra")
                   .groupby(["cell", "T", f"c{m}"])[["r", "a", "o", "x"]].sum())
            # covering clusters whose usable reads are all filtered keep the sub-n_min class
            cl = sub[["cell", "T", f"c{m}"]].drop_duplicates().set_index(["cell", "T", f"c{m}"])
            cl = cl.join(agg, how="left").fillna(0)
            cl["cls"] = classify(cl["r"].values, cl["a"].values, cl["o"].values)
            cl["has_extra"] = cl["x"] > 0
            kept_any = (sub["band"] == "kept").groupby([sub["cell"], sub["T"], sub[f"c{m}"]]).max()
            cl["only_extra"] = ~kept_any.reindex(cl.index).astype(bool)
            lab = us.join(cl[["cls", "has_extra"]], on=["cell", "T", f"c{m}"])
            want = lab["cls"].map({"WT": "REF", "MUT": "ALT", "OTH": "OTH"})
            lab = lab[want.notna()]
            want = want[want.notna()]
            rec = dict(sample=S, vc=v, mapq=m, clusters_covering=len(cl))
            for band in ("kept", "extra"):
                b = us[us["band"] == band]
                rec[f"{band}_usable"] = len(b)
                for al in ("REF", "ALT", "OTH"):
                    rec[f"{band}_{al}_share"] = round(float((b["allele"] == al).mean()), 4) if len(b) else np.nan
                bl = lab["band"] == band
                rec[f"{band}_in_labelled"] = int(bl.sum())
                rec[f"{band}_discordant_share"] = (round(float((lab.loc[bl, "allele"] != want[bl]).mean()), 4)
                                                   if bl.any() else np.nan)
            # kept reads of the very clusters that took extra reads: the like-for-like comparator
            bk = (lab["band"] == "kept") & lab["has_extra"]
            rec["kept_in_extra_clusters"] = int(bk.sum())
            rec["kept_discordant_share_in_extra_clusters"] = (round(float((lab.loc[bk, "allele"] != want[bk]).mean()), 4)
                                                              if bk.any() else np.nan)
            big = cl[(cl["r"] + cl["a"] + cl["o"]) >= NMIN]
            mixed = (big["r"] > 0) & (big["a"] > 0)
            rec["clusters_ge_nmin"] = len(big)
            rec["mixed_share"] = round(float(mixed.mean()), 4) if len(big) else np.nan
            rec["clusters_with_extra"] = int(cl["has_extra"].sum())
            rec["mixed_share_with_extra"] = (round(float(mixed[big["has_extra"]].mean()), 4)
                                             if big["has_extra"].any() else np.nan)
            rec["clusters_only_extra"] = int(cl["only_extra"].sum())
            for k in ("WT", "MUT", "OTH", "discarded", "sub-n_min"):
                rec[f"only_extra_{k}"] = int((cl.loc[cl["only_extra"], "cls"] == k).sum())
                rec[f"cls_{k}"] = int((cl["cls"] == k).sum())
            rows4.append(rec)
    R = dict(reads_by_target=rows_t, reads=rows1, molecules=rows2, calls=rows3, ps=rows_ps, clean=rows4,
             meta=dict(sample=S, qc=len(qc), neg=len(neg), leuk=len(leuk), clonal=sorted(clonal),
                       qc_rows=len(calls), read_rows=len(rd)))
    return R


def main():
    out, coll = sys.argv[1], sys.argv[2]
    samples = sys.argv[3:] or C.PATIENTS
    os.makedirs(coll, exist_ok=True)
    allr = {k: [] for k in ("reads_by_target", "reads", "molecules", "calls", "ps", "clean")}
    meta = {}
    for S in samples:
        R = one(out, S)
        for k in allr:
            allr[k].extend(R[k])
        meta[S] = R["meta"]
        print(S, "done", flush=True)
    for k, v in allr.items():
        pd.DataFrame(v).to_csv(f"{coll}/{k}.tsv", sep="\t", index=False)
    json.dump(meta, open(f"{coll}/meta.json", "w"), indent=1)


if __name__ == "__main__":
    main()
