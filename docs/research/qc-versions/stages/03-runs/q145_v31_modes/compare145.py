#!/usr/bin/env python3
"""Ticket #145 (spec #138): acceptance checks of --genotyping_mode relaxed|strict (genotype-v3 @ e657b4f)
against the scored calls, for the 8 confirmation-pool patients.

POST-HOC LABEL: the two modes were offered after the scores were seen; the pre-registered verdict is rule 4
(neither contender confirmed; v3 stays the provisional setting).

References (all frozen, HPC only):
  relaxed  <- q79_full/runs/v3_<S>/results/<S>/<S>{,_targets}.csv   (v3 @ 61d8809, same BAMs/negatives/params)
  strict   <- q94_v3ub/out/<S>_v3ub.csv                              (per-cell v3-ub re-call; genotype_ub, P_null_ub, p_ub)
  totals   <- q94_v3ub/out/checks.json                               (MUT_v3 / MUT_ub per patient)
New runs:   q145_accept/runs/<S>/results_<mode>/<S>/{<S>.csv,<S>_targets.csv,logs/genotype.log}

PASS criteria per patient x mode (agreed in the #145 grilling):
  rows      identical (cell, target_id) universe, no duplicates
  counts    WT, MUT, OTH identical per row (the counts were regenerated identically)
  negs      per-target n_neg_cells, n_neg_umis, n_neg_mut identical to v3; P_s, c_s equal (atol TOL)
  c_ub      == CPU(n_neg_mut, n_neg_umis) at every target (atol TOL), in both modes
  mode      `mode` column == the run's mode on every target row; log's first line "Genotyping mode: <mode>"
  pnull     per-cell P_null == reference null (relaxed: v3 P_null; strict: P_null_ub), atol TOL
  p         per-cell p == reference p (relaxed: v3 p; strict: p_ub), atol TOL (NaN == NaN)
  mut       the MUT (cell, target_id) set == the reference's exactly
  wt_na     every genotype change vs the reference is WT -> NA at a target with reference null >= 1, and the
            changed set == the predicted set (reference WT rows at targets with reference null >= 1); split by null_status
  log       "Uninformative targets (P_null = 1): n of N" agrees with the targets table; no "Warning:" lines;
            "Negative-control cells with counts: k of L" with k > 0
  subset    (strict only) strict MUT set within relaxed MUT set
Reported, not pass/fail: max |dp|, rows with p within 1e-9 of MUT_P_MAX/WT_P_MIN, the section-10 totals, and the
"+25 WT" erratum check (does the v3 -> v3-ub WT gain sit only at targets the guard makes NA?).
Output: aggregate numbers only, per patient (no barcodes, no target names): OUT/compare145.json + stdout.
Usage: compare145.py OUT
"""
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy.stats import beta

import os
W = os.environ.get("Q145_W", "/beegfs/scratch/ieo6129/scmseq")
PATIENTS = os.environ["Q145_PATIENTS"].split(",") if os.environ.get("Q145_PATIENTS") else ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E", "AML4", "AML5", "sAML1"]
SECTION10 = {"PALM14_E": (977, 688), "AML5": (620, 434), "sAML1": (595, 366)}  # versions.md section 10, MUT v3 -> v3-ub
TOL = 1e-12
KEY = ["cell", "target_id"]


def cpu(x, n):
    return 1.0 if n == 0 or x >= n else float(beta.ppf(0.95, x + 1, n - x))


def same_obj(a, b):
    a, b = pd.Series(list(a), dtype=object), pd.Series(list(b), dtype=object)
    return (a == b) | (a.isna() & b.isna())


def close(a, b, tol=TOL):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.isclose(a, b, rtol=0, atol=tol) | (np.isnan(a) & np.isnan(b))


def maxabs(a, b):
    d = np.abs(np.asarray(a, float) - np.asarray(b, float))
    d = d[~np.isnan(d)]
    return float(d.max()) if d.size else 0.0


def parse_log(path):
    lines = open(path).read().splitlines()
    out = dict(first_line=lines[0] if lines else "", warnings=sum(l.startswith("Warning:") for l in lines))
    for l in lines:
        m = re.match(r"Uninformative targets \(P_null = 1\): (\d+) of (\d+)", l)
        if m:
            out["uninformative"] = (int(m.group(1)), int(m.group(2)))
        m = re.match(r"Negative-control cells with counts: (\d+) of (\d+)", l)
        if m:
            out["neg_matched"] = (int(m.group(1)), int(m.group(2)))
    return out


def check(S, mode, v3, v3t, ub, relaxed_mut=None):
    base = f"{W}/q145_accept/runs/{S}/results_{mode}/{S}/{S}"
    new = pd.read_csv(f"{base}.csv")
    nt = pd.read_csv(f"{base}_targets.csv")
    log = parse_log(f"{W}/q145_accept/runs/{S}/results_{mode}/{S}/logs/genotype.log")

    ref = ub if mode == "strict" else v3
    ref_null, ref_p, ref_g = ("P_null_ub", "p_ub", "genotype_ub") if mode == "strict" else ("P_null", "p", "genotype")
    r = {}

    # rows
    dup = int(new.duplicated(KEY).sum())
    m = ref.merge(new, on=KEY, how="outer", suffixes=("_ref", ""), indicator=True, validate="1:1")
    r["rows"] = dict(ref=len(ref), new=len(new), only_ref=int((m["_merge"] == "left_only").sum()),
                     only_new=int((m["_merge"] == "right_only").sum()), dup_new=dup)
    r["rows_pass"] = r["rows"]["only_ref"] == 0 and r["rows"]["only_new"] == 0 and dup == 0
    m = m[m["_merge"] == "both"]

    # counts
    r["count_diff"] = {c: int((m[f"{c}_ref"] != m[c]).sum()) for c in ["WT", "MUT", "OTH"]}
    r["counts_pass"] = sum(r["count_diff"].values()) == 0

    # per-target negatives, c_ub, mode
    t = v3t.merge(nt, on="target_id", how="outer", suffixes=("_v3", ""), indicator=True)
    unmatched_t = int((t["_merge"] != "both").sum())
    t = t[t["_merge"] == "both"]
    neg_diff = int(sum((t[f"{c}_v3"] != t[c]).sum() for c in ["n_neg_cells", "n_neg_umis", "n_neg_mut"]))
    ps_cs_diff = int((~close(t["P_s_v3"], t["P_s"])).sum() + (~close(t["c_s_v3"], t["c_s"])).sum())
    cub_exp = [cpu(int(x), int(n)) for x, n in zip(t["n_neg_mut"], t["n_neg_umis"])]
    r["targets"] = dict(n=len(nt), unmatched=unmatched_t, neg_count_diff=neg_diff,
                        P_s_c_s_diff=ps_cs_diff, c_ub_diff=int((~close(cub_exp, t["c_ub"])).sum()),
                        mode_bad=int((nt["mode"] != mode).sum()))
    r["targets_pass"] = all(v == 0 for k, v in r["targets"].items() if k != "n")

    # per-cell null and p
    r["pnull_diff"] = int((~close(m[f"{ref_null}_ref" if ref_null == "P_null" else ref_null], m["P_null"])).sum())
    p_ref = m["p_ref"] if ref_p == "p" else m[ref_p]
    r["p_diff"] = int((~close(p_ref, m["p"])).sum())
    r["p_maxabs"] = maxabs(p_ref, m["p"])
    r["p_near_threshold"] = int(((np.abs(m["p"] - 0.1) < 1e-9) | (np.abs(m["p"] - 0.9) < 1e-9)).sum())
    r["null_p_pass"] = r["pnull_diff"] == 0 and r["p_diff"] == 0

    # MUT set
    g_ref = m["genotype_ref"] if ref_g == "genotype" else m[ref_g]
    mut_ref, mut_new = set(map(tuple, m.loc[g_ref == "MUT", KEY].values)), set(map(tuple, m.loc[m["genotype"] == "MUT", KEY].values))
    r["MUT"] = dict(ref=len(mut_ref), new=len(mut_new), only_ref=len(mut_ref - mut_new), only_new=len(mut_new - mut_ref))
    r["mut_pass"] = mut_ref == mut_new

    # WT -> NA, predicted from the reference null
    null_at_ref = m[f"{ref_null}_ref"] if ref_null == "P_null" else m[ref_null]
    changed = ~same_obj(g_ref.values, m["genotype"].values).values
    predicted = ((g_ref == "WT") & (null_at_ref >= 1.0)).values
    wt_to_na = changed & (g_ref == "WT").values & m["genotype"].isna().values
    status = m["target_id"].map(nt.set_index("target_id")["null_status"])
    r["wt_to_na"] = dict(observed=int(wt_to_na.sum()), predicted=int(predicted.sum()),
                         changed_total=int(changed.sum()), unexplained=int((changed & ~predicted).sum()),
                         by_null_status={s: int((wt_to_na & (status == s).values).sum())
                                         for s in ["no_negatives", "all_negatives_mut", "ok"]})
    r["wt_na_pass"] = bool((changed == predicted).all() and (wt_to_na == predicted).all())

    # log
    n_unin = int((nt["P_null"] >= 1.0).sum())
    r["log"] = dict(first_line_ok=log["first_line"] == f"Genotyping mode: {mode}", warnings=log["warnings"],
                    uninformative_log=log.get("uninformative"), uninformative_table=n_unin,
                    neg_matched=log.get("neg_matched"))
    r["log_pass"] = (r["log"]["first_line_ok"] and log["warnings"] == 0
                     and log.get("uninformative") == (n_unin, len(nt))
                     and log.get("neg_matched") is not None and log["neg_matched"][0] > 0)

    # subset
    if relaxed_mut is not None:
        r["strict_not_in_relaxed"] = len(mut_new - relaxed_mut)
        r["subset_pass"] = r["strict_not_in_relaxed"] == 0
    r["counts_out"] = dict(MUT=int((new["genotype"] == "MUT").sum()), WT=int((new["genotype"] == "WT").sum()),
                           NA=int(new["genotype"].isna().sum()), uninformative_targets=n_unin)
    r["PASS"] = all(v for k, v in r.items() if k.endswith("_pass"))
    return r, mut_new


def erratum_25(ub):
    """+25 claim (spec 138): the v3 -> v3-ub WT gain sat at targets the guard now makes NA (strict null >= 1).
    #94's table carries v3's own `genotype` next to `genotype_ub` on every row, so both come from one frame."""
    g3, gu = ub["genotype"], ub["genotype_ub"]
    gained = (gu == "WT") & (g3 != "WT")
    lost = (g3 == "WT") & (gu != "WT")
    at_guard = ub["P_null_ub"] >= 1.0
    return dict(WT_v3=int((g3 == "WT").sum()), WT_ub=int((gu == "WT").sum()),
                WT_gained=int(gained.sum()), WT_gained_at_guarded_targets=int((gained & at_guard).sum()),
                WT_gained_at_informative_targets=int((gained & ~at_guard).sum()), WT_lost=int(lost.sum()))


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    frozen = json.load(open(f"{W}/q94_v3ub/out/checks.json"))["per_patient"]
    res = {}
    for S in PATIENTS:
        v3 = pd.read_csv(f"{W}/q79_full/runs/v3_{S}/results/{S}/{S}.csv")
        v3t = pd.read_csv(f"{W}/q79_full/runs/v3_{S}/results/{S}/{S}_targets.csv")
        ub = pd.read_csv(f"{W}/q94_v3ub/out/{S}_v3ub.csv")
        rr, relaxed_mut = check(S, "relaxed", v3, v3t, ub)
        rs, _ = check(S, "strict", v3, v3t, ub, relaxed_mut)
        fz = frozen[S]
        tot = dict(relaxed_MUT=rr["counts_out"]["MUT"], frozen_MUT_v3=fz["MUT_v3"],
                   strict_MUT=rs["counts_out"]["MUT"], frozen_MUT_ub=fz["MUT_ub"])
        tot["pass"] = (tot["relaxed_MUT"], tot["strict_MUT"]) == (fz["MUT_v3"], fz["MUT_ub"])
        if S in SECTION10:
            tot["section10"] = SECTION10[S]
            tot["pass"] = tot["pass"] and (tot["relaxed_MUT"], tot["strict_MUT"]) == SECTION10[S]
        res[S] = dict(relaxed=rr, strict=rs, totals=tot, erratum_25=erratum_25(ub))
        print(f"{S}: relaxed {'PASS' if rr['PASS'] else 'FAIL'}  strict {'PASS' if rs['PASS'] else 'FAIL'}  "
              f"totals {'PASS' if tot['pass'] else 'FAIL'}  MUT {tot['relaxed_MUT']}->{tot['strict_MUT']}  "
              f"WT->NA relaxed {rr['wt_to_na']['observed']} strict {rs['wt_to_na']['observed']}", flush=True)
    res["ALL_PASS"] = all(res[S]["relaxed"]["PASS"] and res[S]["strict"]["PASS"] and res[S]["totals"]["pass"]
                          for S in PATIENTS)
    res["erratum_25_holds"] = all(res[S]["erratum_25"]["WT_gained_at_informative_targets"] == 0 for S in PATIENTS)
    json.dump(res, open(f"{out}/compare145.json", "w"), indent=1, default=str)
    print(json.dumps({"ALL_PASS": res["ALL_PASS"], "erratum_25_holds": res["erratum_25_holds"]}))


if __name__ == "__main__":
    main()
