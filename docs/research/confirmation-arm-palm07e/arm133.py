#!/usr/bin/env python3
"""Ticket #133: §9 supplementary arm (pre-registration @ e6f629f §9) for PALM07E T1 and T3.

A wrapper on the frozen scoring library of #89 (`23e407c`, branch research/89-confirmation-score): common89.py,
nosignal89.py, score89.py and score_lib.py are imported unmodified, and `call` still comes from
bin/long_reads/genotyping.py at genotype-v3@61d8809 (GENOTYPING_DIR). The only change, a declared deviation, is that
the hard-coded WES-clonal and tumour-evaluable sets are replaced before the frozen code runs:

  CLONAL = {PALM07_E: T1, T2, T3}   (#77's frozen rule applied to PALM07E's WES by #121)
  TUMOUR = {PALM07_E: T1, T3}       (§6.1: ≥ 100 covered Leukemic cells in pool86.tsv @ 546386e; T2 has 9)

common89.check_fixed_sets() re-derives TUMOUR from CLONAL and the frozen proxy table and asserts the override.
POOL, seeds, flags and every rule are untouched, so calibration outputs must equal the main arm's.

Stages (aggregate output only):
  stage1 OUT            nosignal89.main(): §3 checks, §5.4 flags, §6.2 mixture fit on T1/T3 (no tumour calls)
  stage2 OUT            score89.main(): every quantity of §5–§6 under the override
  summary OUT MAIN      arm tallies, sensitivity lines, combined 8 + 2 line, agree/disagree (MAIN = #89 outputs)
  check OUT MAIN        exact-match implementation check against #89's outputs @ 6a9a9fd (run last)
"""
import json
import sys

import numpy as np
import pandas as pd

import common89 as C

S7 = "PALM07_E"
C.CLONAL = {S7: ["T1", "T2", "T3"]}
C.TUMOUR = {S7: ["T1", "T3"]}

# columns of targets.tsv that depend on the overridden sets (everything else must match #89 exactly)
SET_DEPENDENT = {"tumour_evaluable", "clonal", "pi_hat", "f_hat", "rho0", "efficiency_v3", "efficiency_v3-ub",
                 "no_signal"}


def stage1(out):
    import nosignal89
    sys.argv = ["nosignal89.py", out]
    nosignal89.main()


def stage2(out):
    import score89
    sys.argv = ["score89.py", out]
    score89.main()


def fdr_pass(x):
    return float(x) <= 0.2


def summary(out, main):
    tum = pd.read_csv(f"{out}/tumour.tsv", sep="\t")
    mv = json.load(open(f"{main}/verdict.json"))
    mt = pd.read_csv(f"{main}/tumour.tsv", sep="\t")
    rows = []
    for _, r in tum.iterrows():
        rows.append(dict(target=r["target"], status=r["status"], leuk_covered=int(r["leuk_covered"]),
                         n_s=int(r["n_s"]), c_s=r["c_s"], pi_hat=r.get("pi_hat"), f_hat=r.get("f_hat"),
                         O_T_v3=int(r["O_T_v3"]), E_T_v3=r["E_T_v3"], FDR_v3=r["FDR_v3"], gate_v3=r["gate_v3"],
                         **{"O_T_v3-ub": int(r["O_T_v3-ub"]), "E_T_v3-ub": r["E_T_v3-ub"],
                            "FDR_v3-ub": r["FDR_v3-ub"], "gate_v3-ub": r["gate_v3-ub"]},
                         loss_target=r["loss_target"], efficiency_v3=r.get("efficiency_v3"),
                         **{"efficiency_v3-ub": r.get("efficiency_v3-ub")},
                         undet_leuk_v3=r["undet_leuk_v3"], **{"undet_leuk_v3-ub": r["undet_leuk_v3-ub"]}))
    arm = pd.DataFrame(rows)
    gated = arm[arm["status"] == "gated"]
    res = dict(arm_targets=arm.to_dict("records"))

    def tally(df):
        o3, oub = int(df["O_T_v3"].sum()), int(df["O_T_v3-ub"].sum())
        return dict(loci=len(df), O_T_v3=o3, O_T_ub=oub, loss=(1 - oub / o3) if o3 else float("nan"),
                    all_pass_v3=bool(df["FDR_v3"].map(fdr_pass).all()) if len(df) else None,
                    all_pass_ub=bool(df["FDR_v3-ub"].map(fdr_pass).all()) if len(df) else None)

    res["arm"] = tally(gated)
    res["arm_without_T3"] = tally(gated[gated["target"] != "T3"])
    no_sig = sorted(arm.loc[arm["status"] == "no-signal", "target"])
    flagged = sorted(arm.loc[arm["status"] == "flagged", "target"])
    res["arm_scope_line"] = (f"§9 supplementary arm: per-target precision on {len(gated)} covered, signal-bearing "
                             f"loci in {1 if len(gated) else 0} patient (PALM07E). 1 under-covered (T2) and "
                             f"{len(no_sig)} no-signal targets are listed.")
    # combined, supplementary only: main gated loci (phased locus once, as in the verdict) + the arm's gated loci
    o3 = mv["O_T_gated_v3"] + res["arm"]["O_T_v3"]
    oub = mv["O_T_gated_ub"] + res["arm"]["O_T_ub"]
    res["combined"] = dict(loci=len(mv["gated_loci"]) + len(gated),
                           patients=mv["patients_with_gated_locus"] + (1 if len(gated) else 0),
                           O_T_v3=o3, O_T_ub=oub, loss=1 - oub / o3, loss_le_5pct=bool(1 - oub / o3 <= 0.05),
                           main_loss=mv["loss"])
    # agree / disagree (fixed before scoring, #129): a contender's §6.3 gate outcome at T1 or T3 differs from its
    # outcome in the main arm, where every gated target passes for both contenders.
    main_gated = mt[mt["status"] == "gated"]
    main_out = {c: bool(main_gated[f"FDR_{c}"].map(fdr_pass).all()) for c in ("v3", "v3-ub")}
    assert main_out == {"v3": True, "v3-ub": True}, main_out
    diffs = [f"{c} at {t}: {g}" for _, r in gated.iterrows() for c, t, g in
             [("v3", r["target"], r["gate_v3"]), ("v3-ub", r["target"], r["gate_v3-ub"])] if g != "pass"]
    res["main_gate_outcome"] = main_out
    res["disagree"] = bool(diffs)
    res["disagreements"] = diffs
    res["no_signal"], res["flagged"] = no_sig, flagged
    res["note_6_5"] = "§6.5's 'fewer than 3 patients' test does not apply to a one-patient arm."
    json.dump(res, open(f"{out}/arm133.json", "w"), indent=1, default=str)
    arm.to_csv(f"{out}/arm133_targets.tsv", sep="\t", index=False)
    print(json.dumps({k: v for k, v in res.items() if k != "arm_targets"}, indent=1, default=str))
    print(arm.to_string())


def same(a, b, name, key):
    """Exact equality of two frames on shared columns (NaN == NaN), rows aligned on key."""
    a, b = a.set_index(key).sort_index(), b.set_index(key).sort_index()
    assert list(a.index) == list(b.index), f"{name}: row keys differ"
    # set-dependent columns differ by design in every file (first run of this check compared stage1_flags'
    # tumour_evaluable and failed on exactly the 17 main + 2 arm targets; see the report)
    cols = [c for c in a.columns if c in b.columns and c not in SET_DEPENDENT]
    bad = []
    for c in cols:
        x, y = a[c], b[c]
        eq = (x.astype(str) == y.astype(str)) | (x.isna() & y.isna())
        if not eq.all():
            bad.append((c, int((~eq).sum())))
    return dict(file=name, rows=len(a), columns_compared=len(cols), only_arm=sorted(set(a.columns) - set(b.columns)),
                only_main=sorted(set(b.columns) - set(a.columns)), mismatches=bad)


def check(out, main):
    rep = []
    ta = pd.read_csv(f"{out}/targets.tsv", sep="\t")
    tm = pd.read_csv(f"{main}/targets.tsv", sep="\t")
    keep = [c for c in ta.columns if c not in SET_DEPENDENT]
    rep.append(same(ta[keep], tm[[c for c in tm.columns if c not in SET_DEPENDENT]], "targets.tsv (all rows)",
                    ["sample", "target"]))
    s7a, s7m = ta[ta["sample"] == S7][keep], tm[tm["sample"] == S7][[c for c in keep if c in tm.columns]]
    rep.append(same(s7a, s7m, "targets.tsv (PALM07_E rows)", ["sample", "target"]))
    for f, key in [("pooled.tsv", ["test", "contender"]), ("pooled_by_seed.tsv", ["test", "contender", "seed"]),
                   ("patients.tsv", ["sample", "contender"]), ("site_screen.tsv", ["sample", "target"]),
                   ("zero_info.tsv", ["sample"]), ("stage1_flags.tsv", ["sample", "target"])]:
        rep.append(same(pd.read_csv(f"{out}/{f}", sep="\t"), pd.read_csv(f"{main}/{f}", sep="\t"), f, key))
    ok = all(not r["mismatches"] for r in rep)
    json.dump(dict(exact_match=ok, files=rep), open(f"{out}/check133.json", "w"), indent=1)
    print(json.dumps(dict(exact_match=ok, files=rep), indent=1))
    if not ok:
        raise SystemExit("exact-match check FAILED")


if __name__ == "__main__":
    st, o = sys.argv[1], sys.argv[2]
    {"stage1": lambda: stage1(o), "stage2": lambda: stage2(o),
     "summary": lambda: summary(o, sys.argv[3]), "check": lambda: check(o, sys.argv[3])}[st]()
