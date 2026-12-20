"""Ticket #114 (map #106): apply the pre-registered k_min rule to the sealed #113 tables.

Rule: https://github.com/dimadatascience/NanoGen/issues/114#issuecomment-7816432937
Non-tumour compartment = `neg` (T/B/NK negative-control cells; `amb` belongs to neither, CONTEXT.md).
Cost = frozen D3 est (WT m=0 & k<k_min over MUT+WT at k=2), v3 counts, clonal targets pooled (target ALL).
Output: aggregate numbers only. Usage: python3 kmin114.py <collect_dir> <out_dir>
"""
import os
import sys

import numpy as np
import pandas as pd

KS = (3, 4, 5)
ALPHA, CAP, MIN_TARGETS = 0.10, 0.30, 5
CLASSES = ("SNV", "indel")


def choose(a, cost, alpha, cap):
    """Return (k, met_alpha) under the pre-registered rule for one class."""
    p = {k: (1 - a) ** k for k in KS}
    both = [k for k in KS if p[k] <= alpha and cost[k] <= cap]
    if both:
        return min(both), True
    within = [k for k in KS if cost[k] <= cap]
    k = max(within) if within else 3
    return k, p[k] <= alpha


def class_costs(d3, comp, ver):
    """Per class and k_min: per-patient D3 est, its median, max and patient count."""
    sel = d3[(d3.comp == comp) & (d3.cl == "clonal") & (d3.target == "ALL") & (d3.ver == ver)
             & d3.vc.isin(CLASSES)].dropna(subset=["est"])
    g = sel.groupby(["vc", "k_min"]).est
    return pd.DataFrame({"median": g.median(), "worst": g.max(), "n_patients": g.size()})


def main(collect, out):
    ref = pd.read_csv(os.path.join(collect, "kmin_alpha_referent.tsv"), sep="\t").set_index("vc")
    d3 = pd.read_csv(os.path.join(collect, "kmin_D3.tsv"), sep="\t")
    d5 = pd.read_csv(os.path.join(collect, "kmin_D5.tsv"), sep="\t")
    d1p = pd.read_csv(os.path.join(collect, "kmin_D1_plateau.tsv"), sep="\t")
    neg = class_costs(d3, "neg", "v3")
    lines = ["# k_min decision (#114), applied mechanically", ""]

    lines += ["## Referent and cost inputs", "",
              "| class | n targets | a_ref | k | P binom | P BB(rho med) | cost neg median | neg worst | n pts |",
              "|---|---|---|---|---|---|---|---|---|"]
    for vc in CLASSES:
        r = ref.loc[vc]
        for k in KS:
            c = neg.loc[(vc, k)] if (vc, k) in neg.index else pd.Series({"median": np.nan, "worst": np.nan, "n_patients": 0})
            lines.append(f"| {vc} | {int(r.n_targets)} | {r.a_p10:.3f} | {k} | {(1 - r.a_p10) ** k:.3f} | "
                         f"{r[f'P_het_reads_WT_k{k}_bb_rho_median']:.3f} | {c['median']:.3f} | {c['worst']:.3f} | {int(c.n_patients)} |")

    def decide(alpha, cap):
        res = {}
        for vc in CLASSES:
            a = ref.loc[vc, "a_p10"]
            cost = {k: neg.loc[(vc, k), "median"] if (vc, k) in neg.index else np.nan for k in KS}
            cost = {k: (np.inf if np.isnan(v) else v) for k, v in cost.items()}
            res[vc] = choose(a, cost, alpha, cap)
        n = {vc: int(ref.loc[vc, "n_targets"]) for vc in CLASSES}
        final = dict(res)
        for vc, other in (("SNV", "indel"), ("indel", "SNV")):
            if n[vc] < MIN_TARGETS and n[other] >= MIN_TARGETS:
                final[vc] = res[other]
        return res, final

    res, final = decide(ALPHA, CAP)
    lines += ["", "## Decision (alpha 0.10, cap 30 %)", ""]
    for vc in CLASSES:
        k, ok = final[vc]
        own_k, own_ok = res[vc]
        guard = "" if (k, ok) == (own_k, own_ok) else f" (own result k={own_k}, reported only: < {MIN_TARGETS} targets)"
        lines.append(f"- **{vc}: k_min = {k}**; alpha met: {ok}{guard}")
    ks = {final[vc][0] for vc in CLASSES}
    lines.append(f"- Collapsed: {'k_min = ' + str(ks.pop()) if len(ks) == 1 else 'no (classes differ)'}")

    lines += ["", "## Sensitivity grid (SNV / indel k_min)", "", "| alpha \\ cap | 20 % | 30 % | 40 % |", "|---|---|---|---|"]
    for al in (0.05, 0.10, 0.15):
        row = [f"{decide(al, cp)[1]['SNV'][0]} / {decide(al, cp)[1]['indel'][0]}" for cp in (0.20, 0.30, 0.40)]
        lines.append(f"| {al:.2f} | " + " | ".join(row) + " |")

    lines += ["", "## Reported only", "", "### Cost, tumour compartment and v3-ub (median / worst over patients)", "",
              "| class | k | tum v3 | neg ub |", "|---|---|---|---|"]
    tum, negub = class_costs(d3, "tum", "v3"), class_costs(d3, "neg", "ub")
    for vc in CLASSES:
        for k in KS:
            f = lambda t: f"{t.loc[(vc, k), 'median']:.3f} / {t.loc[(vc, k), 'worst']:.3f}" if (vc, k) in t.index else "NA"
            lines.append(f"| {vc} | {k} | {f(tum)} | {f(negub)} |")

    lines += ["", "### D5: clause WT calls, tumour compartment, clonal targets (sum over patients)", "",
              "| class | ver | WT from clause | of all WT |", "|---|---|---|---|"]
    s5 = d5[(d5.comp == "tum") & (d5.cl == "clonal") & (d5.target == "ALL") & d5.vc.isin(CLASSES)]
    for (vc, ver), g in s5.groupby(["vc", "ver"]):
        tot = g.wt.sum()
        lines.append(f"| {vc} | {ver} | {int(g.est.sum())} | {g.est.sum() / tot if tot else float('nan'):.4f} |")

    lines += ["", "### D1 plateau (v3)", "", "| class | patients | plateau k range |", "|---|---|---|"]
    p1 = d1p[(d1p.ver == "v3") & d1p.vc.isin(CLASSES)]
    for vc, g in p1.groupby("vc"):
        lines.append(f"| {vc} | {len(g)} | {g.n_plateau.min()}–{g.n_plateau.max()} |")

    os.makedirs(out, exist_ok=True)
    text = "\n".join(lines) + "\n"
    open(os.path.join(out, "kmin114_decision.md"), "w").write(text)
    print(text)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
