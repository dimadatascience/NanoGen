#!/usr/bin/env python3
"""Target-class key for the QC catalogue (ticket 116, map 106).

Mechanical application of qc-catalogue.md @ f10195c, section 1 "Target classes":
  lymphoid-plausible  = gene in the CH epigenetic-regulator list
                        OR WES copy-aware CCF >= 0.9
                        OR documented clinical evidence of clonal haematopoiesis
  myeloid-restricted  = everything else
Variant class: indel if the BED alt is +seq/-seq or ref/alt lengths differ, else SNV.

Inputs: canonical BEDs (q79_full/sheets/inputs.tsv), WES tables (q95_wes/out/<S>_wes.tsv),
gene list (ch_epigenetic_genes.txt), pool membership (q86_pool/out/pool86.tsv: sample, target, in_pool only).
No genotype output is read.
"""
import csv, sys, os, hashlib, collections

BASE = "/beegfs/scratch/ieo6129/scmseq"
OUT = os.path.join(BASE, "q116_classkey")
CCF_EARLY = 0.9
# Sources searched for documented clinical CH evidence: lab sheet (SCMseq_PALM_AdultsAML.xlsx: library /
# sequencing fields only), sample-paths sheet, every README section of this folder. None records CH.
CLINICAL_CH = {}  # sample -> set of T#; empty: no documented clinical CH evidence for any pool patient

genes = [l.strip() for l in open(os.path.join(OUT, "ch_epigenetic_genes.txt")) if l.strip() and not l.startswith("#")]
gene_set = set(genes)

inputs = list(csv.DictReader(open(os.path.join(BASE, "q79_full/sheets/inputs.tsv")), delimiter="\t"))
pool = {}
for r in csv.DictReader(open(os.path.join(BASE, "q86_pool/out/pool86.tsv")), delimiter="\t"):
    pool[(r["sample"], r["target"])] = r["in_pool"] == "True"

rows = []
for inp in inputs:
    s = inp["sample"]
    bed = [l.rstrip("\n").split("\t") for l in open(inp["bed"]) if l.strip()]
    wes = {r["target_id"]: r for r in csv.DictReader(open(os.path.join(BASE, f"q95_wes/out/{s}_wes.tsv")), delimiter="\t")}
    assert len(wes) == len(bed), (s, len(wes), len(bed))
    for i, b in enumerate(bed, 1):
        t = f"T{i}"
        chrom, pos, ref, alt, gene = b[0], b[1], b[3], b[4], b[5]
        w = wes[t]
        assert (w["chrom"], w["pos"], w["gene"]) == (chrom, pos, gene), (s, t, "BED/WES mismatch")
        vclass = "indel" if alt[:1] in "+-" or len(ref) != len(alt) else "SNV"
        ccf_raw = w["copy_aware_ccf"]
        try:
            ccf = float(ccf_raw)
        except ValueError:
            ccf = None
        reasons = []
        if gene in gene_set:
            reasons.append("ch_gene")
        if ccf is not None and ccf >= CCF_EARLY:
            reasons.append("ccf_ge_0.9")
        if t in CLINICAL_CH.get(s, set()):
            reasons.append("clinical_ch")
        rows.append(dict(sample=s, target=t, gene=gene, variant_class=vclass,
                         copy_aware_ccf=ccf_raw if ccf is not None else "NA",
                         target_class="lymphoid-plausible" if reasons else "myeloid-restricted",
                         reason="+".join(reasons) if reasons else "none",
                         in_pool=str(pool.get((s, t), False))))

key = os.path.join(OUT, "target_class_key.tsv")
cols = ["sample", "target", "gene", "variant_class", "copy_aware_ccf", "target_class", "reason", "in_pool"]
with open(key, "w", newline="") as fh:
    wr = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
sha = hashlib.sha256(open(key, "rb").read()).hexdigest()
gsha = hashlib.sha256(open(os.path.join(OUT, "ch_epigenetic_genes.txt"), "rb").read()).hexdigest()

# Aggregate-only summary (no gene names)
lines = [f"key {key}", f"key_sha256 {sha}", f"genes_sha256 {gsha}", f"n_genes {len(genes)}", f"n_targets {len(rows)}", ""]
hdr = "sample\tscope\tn\tLP\tMR\tLP_SNV\tLP_indel\tMR_SNV\tMR_indel\tLP_by_ch_gene\tLP_by_ccf\tLP_by_both\tLP_by_clinical\tccf_NA"
lines.append(hdr)
order = [i["sample"] for i in inputs] + ["ALL"]
for scope in ("all", "pool"):
    for s in order:
        rs = [r for r in rows if (s == "ALL" or r["sample"] == s) and (scope == "all" or r["in_pool"] == "True")]
        c = collections.Counter()
        for r in rs:
            lp = r["target_class"] == "lymphoid-plausible"
            c["LP" if lp else "MR"] += 1
            c[("LP_" if lp else "MR_") + r["variant_class"]] += 1
            if r["reason"] == "ch_gene": c["g"] += 1
            if r["reason"] == "ccf_ge_0.9": c["f"] += 1
            if r["reason"] == "ch_gene+ccf_ge_0.9": c["b"] += 1
            if "clinical_ch" in r["reason"]: c["k"] += 1
            if r["copy_aware_ccf"] == "NA": c["na"] += 1
        lines.append("\t".join(map(str, [s, scope, len(rs), c["LP"], c["MR"], c["LP_SNV"], c["LP_indel"],
                                         c["MR_SNV"], c["MR_indel"], c["g"], c["f"], c["b"], c["k"], c["na"]])))
open(os.path.join(OUT, "summary.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
