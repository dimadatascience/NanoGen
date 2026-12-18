"""Stage 1: eligibility and group sizes for the non-clonal genotype-phenotype analysis.

No expression is read here. For every target of every patient: clonality evidence (WES), driver status
(gene in a private list), negative-control null, and the tumour-cell MUT / WT group sizes under v3
(primary) and v3-ub (sensitivity), with WT counted at k >= 2, 3, 5, 9 (m = 0 and k WT molecules).

Inputs (env): GP_BASE = working folder; GP_DRIVERS = private driver gene list; PYTHONPATH must reach
common89.py (q89_score/code). Outputs (GP_BASE/qgp_nonclonal/out, never committed):
  elig_full.tsv      one row per patient x target, with gene  (HPC only)
  elig.tsv           same without gene / chrom / position     (aggregate, may be committed)
  cells/<S>_<T>.tsv  per-cell groups for each eligible target  (HPC only)
"""
import os
import sys

import numpy as np
import pandas as pd

import common89 as C

BASE = os.environ["GP_BASE"]
OUT = f"{BASE}/qgp_nonclonal/out"
DRIVERS = {g.strip() for g in open(os.environ["GP_DRIVERS"]) if g.strip()}
KS = (2, 3, 5, 9)
MIN_CELLS = 30
A_REF = {"SNV": 0.347, "indel": 0.102}  # versions.md §17


def wes_table(S):
    w = pd.read_csv(f"{BASE}/q95_wes/out/{S}_wes.tsv", sep="\t", dtype={"clonal_frozen": str})
    w["clonal_frozen"] = w["clonal_frozen"].str.upper() == "TRUE"
    return w.set_index("target_id")


def ccf_evidence(S, w, T):
    """Return (ccf, ccf_lo, ccf_hi, source). PALM07E/PALM21E were frozen as 'no WES' (clonal_frozen FALSE
    everywhere); their CCF comes from the later WES tables (#121/#124)."""
    r = w.loc[T]
    lo = r.get("ccf_lo", np.nan)
    hi = r.get("ccf_hi", np.nan)
    if pd.notna(r["copy_aware_ccf"]):
        src = "copy_aware" + ("; tier " + str(r["tier"]) if "tier" in r and pd.notna(r.get("tier")) else "")
        return float(r["copy_aware_ccf"]), lo, hi, src
    # PALM21E: non-diploid, untiered. Descriptive CCF from VAF, DRAGEN purity and DRAGEN CN, mult = 1.
    if pd.notna(r.get("vaf")) and pd.notna(r.get("purity_dragen")) and pd.notna(r.get("dragen_cn")):
        p, cn = float(r["purity_dragen"]), float(r["dragen_cn"])
        ccf = float(r["vaf"]) * (p * cn + 2 * (1 - p)) / p
        return ccf, np.nan, np.nan, f"descriptive (VAF, DRAGEN purity, CN {int(cn)}, mult 1; untiered)"
    return np.nan, np.nan, np.nan, "none (no WES call)"


def groups(sub, gcol):
    """sub: tumour rows of one target. Returns per-cell frame with group labels per k."""
    g = sub[["bc", "MUT", "WT", "n", gcol]].rename(columns={gcol: "call"}).copy()
    g["call"] = g["call"].fillna("NA")
    for k in KS:
        g[f"grp_k{k}"] = np.where(g["call"] == "MUT", "MUT",
                                  np.where((g["call"] == "WT") & (g["MUT"] == 0) & (g["WT"] >= k), "WT", ""))
    return g


def main():
    os.makedirs(f"{OUT}/cells", exist_ok=True)
    rows = []
    for S in C.PATIENTS:
        d, tg, neg, meta = C.load(S)
        ub = pd.read_csv(f"{BASE}/q94_v3ub/out/{S}_v3ub.csv")
        ub["bc"] = ub["cell"].map(C.bare)
        t_of = {tid: T for T, tid in tg["target_id"].items()}
        ub["T"] = ub["target_id"].map(t_of)
        d = d.merge(ub[["bc", "T", "genotype_ub", "MUT", "WT"]].rename(columns={"MUT": "MUT_ub", "WT": "WT_ub"}),
                    on=["bc", "T"], how="left")
        assert (d["MUT"] == d["MUT_ub"]).all() and (d["WT"] == d["WT_ub"]).all(), f"{S}: v3/v3-ub counts differ"
        w = wes_table(S)
        for T in sorted(tg.index, key=lambda t: int(t[1:])):
            gene = tg.loc[T, "gene"]
            vtype = tg.loc[T, "type"]
            st = C.target_stats(d, tg, T)
            ccf, lo, hi, src = ccf_evidence(S, w, T) if T in w.index else (np.nan, np.nan, np.nan, "none")
            frozen = bool(w.loc[T, "clonal_frozen"]) if T in w.index else False
            tum = d[(d["T"] == T) & (d["set"] == "leuk")]
            r = dict(sample=S, T=T, gene=gene, type=vtype, driver=gene in DRIVERS,
                     clonal_frozen=frozen, ccf=ccf, ccf_lo=lo, ccf_hi=hi, ccf_source=src,
                     c_s=st["c_s"], n_neg_umis=st["n_s"], null_flag=st["flag"],
                     tumour_cells=meta["leuk"], covered=int((tum["n"] >= 1).sum()),
                     a_ref=A_REF["indel" if vtype != "SNV" else "SNV"])
            for ver, gcol in (("v3", "genotype"), ("v3ub", "genotype_ub")):
                g = groups(tum, gcol)
                r[f"{ver}_MUT"] = int((g["call"] == "MUT").sum())
                r[f"{ver}_WT_any"] = int((g["call"] == "WT").sum())
                for k in KS:
                    r[f"{ver}_WT_k{k}"] = int((g[f"grp_k{k}"] == "WT").sum())
                mut = g[g["call"] == "MUT"]
                r[f"{ver}_MUT_median_n"] = float(mut["n"].median()) if len(mut) else np.nan
                r[f"{ver}_MUT_m1_frac"] = float((mut["MUT"] == 1).mean()) if len(mut) else np.nan
                r[f"{ver}_WT9_median_n"] = float(g.loc[g["grp_k9"] == "WT", "n"].median()) if (g["grp_k9"] == "WT").any() else np.nan
            r["het_miss_k9"] = (1 - r["a_ref"]) ** 9
            nonclonal = not frozen and not (pd.notna(ccf) and pd.notna(lo) and lo >= 0.8)
            r["nonclonal"] = nonclonal
            r["eligible"] = bool(r["driver"] and nonclonal and r["v3_MUT"] >= MIN_CELLS and r["v3_WT_k9"] >= MIN_CELLS)
            rows.append(r)
            if r["driver"] and nonclonal and r["v3_MUT"] >= MIN_CELLS:
                cells = groups(tum, "genotype").rename(columns={"call": "call_v3"})
                gub = groups(tum, "genotype_ub")
                for k in KS:
                    cells[f"ub_grp_k{k}"] = gub[f"grp_k{k}"].values
                cells["call_v3ub"] = gub["call"].values
                cells.to_csv(f"{OUT}/cells/{S}_{T}.tsv", sep="\t", index=False)
    full = pd.DataFrame(rows)
    full.to_csv(f"{OUT}/elig_full.tsv", sep="\t", index=False)
    pub = full.drop(columns=["gene", "ccf_source"]).assign(
        ccf_source=full["ccf_source"].str.replace(r"tier .*", "tier", regex=True))
    pub.to_csv(f"{OUT}/elig.tsv", sep="\t", index=False)
    cols = ["sample", "T", "type", "driver", "clonal_frozen", "ccf", "c_s", "null_flag", "covered",
            "v3_MUT", "v3_WT_any"] + [f"v3_WT_k{k}" for k in KS] + ["v3ub_MUT", "v3ub_WT_k9", "eligible"]
    with pd.option_context("display.width", 250, "display.max_columns", 40):
        print(full.loc[full["driver"] | ~full["clonal_frozen"], cols].to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
