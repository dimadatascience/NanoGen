#!/usr/bin/env python3
"""Ticket #133, checklist item 2: WES-only quantities for the §9 supplementary arm. No single-cell data is read.

PALM07E: #77's frozen rule (purity p = 2 × median VAF of the top cluster above the largest VAF gap; CCF = 2·VAF/p,
copy-neutral), and #87's yardstick for the margin: the 95 % Wilson interval on VAF, scaled by 2/p with p held fixed.
"Straddles 0.8" ⇔ lower bound < 0.8 ≤ upper bound (non-gating label). Sensitivity: CCF at ASCAT purity.

PALM21E (exploratory, gates nothing): copy-aware CCF = VAF·(p·CN + 2(1 − p)) / (p·m) for every multiplicity
m = 1..M, M = CN − minor CN where DRAGEN gives the minor CN (LOH ⇒ minor 0), else M = CN. A target is "clonal at every
multiplicity" if CCF ≥ 0.8 at m = M, "subclonal at every multiplicity" if CCF < 0.8 at m = 1, else it "flips".
Repeated at DRAGEN purity as a robustness line.

Input: the per-patient WES tables of #105 (q95_wes/out/<S>_wes.tsv), rows T1..Tn. Aggregate output only.
Usage: wes133.py WES_DIR
"""
import csv
import math
import statistics as st
import sys


def wilson(k, n, z=1.96):  # verbatim formula of #87's q87_clonal/ccf.py
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def rows(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def frozen_purity(vafs):
    v = sorted(vafs)
    g, i = max((v[j + 1] - v[j], j) for j in range(len(v) - 1))
    return 2 * st.median(v[i + 1:]), g, v[i], len(v) - i - 1


def main():
    w = sys.argv[1]
    # ---------------- PALM07E ----------------
    r7 = rows(f"{w}/PALM07_E_wes.tsv")
    assert [r["target_id"] for r in r7] == [f"T{i}" for i in range(1, len(r7) + 1)]
    assert all(r["wes_filter"] == "PASS" and r["copy_state"] == "cn" and r["ascat_major_minor"] == "1/1" for r in r7)
    vaf = {r["target_id"]: int(r["t_alt_count"]) / (int(r["t_alt_count"]) + int(r["t_ref_count"])) for r in r7}
    p, gap, below, ntop = frozen_purity(list(vaf.values()))
    p_tab = float(r7[0]["purity"])
    assert abs(p - p_tab) < 1e-3, (p, p_tab)
    p_ascat = float(r7[0]["purity_ascat"])
    print(f"## PALM07E: purity (frozen rule) {p:.4f} (largest gap {gap:.3f} above {below:.3f}, top n={ntop}); "
          f"table {p_tab:.4f}; ASCAT {p_ascat:.2f}")
    print("target\tDP\tVAF\tVAF_wilson95\tCCF\tCCF_wilson95\tclonal\tstraddles_0.8\tCCF_at_ASCAT")
    for r in r7:
        t = r["target_id"]
        k, n = int(r["t_alt_count"]), int(r["t_alt_count"]) + int(r["t_ref_count"])
        lo, hi = wilson(k, n)
        ccf, clo, chi = 2 * vaf[t] / p, 2 * lo / p, 2 * hi / p
        assert abs(ccf - float(r["copy_aware_ccf"])) < 1e-3
        print(f"{t}\t{n}\t{vaf[t]:.4f}\t[{lo:.4f}, {hi:.4f}]\t{ccf:.3f}\t[{clo:.3f}, {chi:.3f}]\t{ccf >= 0.8}"
              f"\t{clo < 0.8 <= chi}\t{2 * vaf[t] / p_ascat:.3f}")

    # ---------------- PALM21E (exploratory) ----------------
    r21 = rows(f"{w}/PALM21_E_wes.tsv")
    assert [r["target_id"] for r in r21] == [f"T{i}" for i in range(1, len(r21) + 1)]
    for lab, pur in [("frozen-rule purity (descriptive)", float(r21[0]["purity"])),
                     ("DRAGEN purity", float(r21[0]["purity_dragen"]))]:
        print(f"## PALM21E multiplicity line at {lab} {pur:.4f}")
        print("target\tCN\tminorCN\tM\tCCF_m1\tCCF_mM\tclass")
        tally = {"clonal at every multiplicity": [], "subclonal at every multiplicity": [], "flips": []}
        for r in r21:
            k, n = int(r["t_alt_count"]), int(r["t_alt_count"]) + int(r["t_ref_count"])
            f = k / n
            cn = int(r["dragen_cn"])
            mcn = r["dragen_mcn"]
            M = cn - int(mcn) if mcn not in ("", "NA") else cn
            base = f * (pur * cn + 2 * (1 - pur)) / pur
            c1, cM = base, base / M
            cls = ("clonal at every multiplicity" if cM >= 0.8 else
                   "subclonal at every multiplicity" if c1 < 0.8 else "flips")
            tally[cls].append(r["target_id"])
            print(f"{r['target_id']}\t{cn}\t{mcn}\t{M}\t{c1:.3f}\t{cM:.3f}\t{cls}")
        for k_, v in tally.items():
            print(f"  {k_}: {len(v)} {','.join(v)}")


if __name__ == "__main__":
    main()
