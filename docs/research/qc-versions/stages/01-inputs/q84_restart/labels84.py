#!/usr/bin/env python3
"""Ticket 84 intake: per-sample cell16,ct labels for the old-panel samples (aggregate counts to stdout).
Tumour compartment = 01_tme_annotation.rds `compartment == "tumor"` (= tierI: phenotype-only, myeloid/erythroid/HSC
cell type, healthy-free cluster, >= 4x expansion vs healthy BM) -> "Leukemic"; "undefined" -> "Ambiguous";
"tme" -> "TME". Negatives are the provided T/B/NK CSV (as for the census)."""
import csv, re
W = "/beegfs/scratch/ieo6129/scmseq/q84_restart"
SEU = "/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/seu_objects"
B = re.compile(r"[ACGT]{16}")
MAP = {"tumor": "Leukemic", "undefined": "Ambiguous", "tme": "TME"}
for s in ("AML4", "AML5", "sAML1"):
    qc = {B.search(l).group(0) for l in open(f"{SEU}/{s}_qc_10x_barcodes.txt") if B.search(l)}
    tb = {B.search(r["cell"]).group(0) for r in csv.DictReader(open(f"{SEU}/{s}_T_B_barcodes.csv")) if B.search(r["cell"])}
    rows = list(csv.DictReader(open(f"{W}/annot/meta_01_tme_annotation_{s}.csv")))
    lab = {r["cell16"]: MAP[r["compartment"]] for r in rows}
    clash = {c for c, v in lab.items() if v == "Leukemic" and c in tb}
    print(f"{s}: tumour-labelled cells in the negatives list, relabelled TME (the list wins): {len(clash)}")
    for c in clash:
        lab[c] = "TME"
    with open(f"{W}/derived/{s}_ct.csv", "w") as f:
        w = csv.writer(f); w.writerow(["cell16", "ct"])
        for c, v in sorted(lab.items()):
            w.writerow([c, v])
    leuk = {c for c, v in lab.items() if v == "Leukemic"}
    print(f"{s}: QC {len(qc)}; negatives {len(tb)} (in QC {len(tb & qc)}); annotated {len(lab)} (in QC {len(set(lab) & qc)}); "
          f"QC unannotated {len(qc - set(lab))}; Leukemic in QC {len(leuk & qc)}; Leukemic in negatives {len(leuk & tb)}; "
          f"Ambiguous in QC {sum(1 for c in qc if lab.get(c) == 'Ambiguous')}; TME in QC not negative {sum(1 for c in qc - tb if lab.get(c) == 'TME')}")
