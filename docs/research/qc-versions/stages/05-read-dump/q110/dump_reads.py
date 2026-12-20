"""Read-level dump for the UMI-collapse QC (ticket #110, map #106).

One row per alignment record x target reached, per patient, with v1 (main) and v2
(genotype-v2/v3) grouping side by side. Field list: docs/research/qc-catalogue.md
@ f10195c section 5 (frozen), plus the target-class key amendment @ 70a71bd.

Runs inside main's image (docker://acox1/scmseq:1.0: UMI-tools 1.1.5, samtools 1.20,
bedtools, bam-readcount 1.0.1, pysam 0.22.1), with pyarrow side-loaded for Parquet.
Every grouping and labelling step uses the real tool or the real function:

  v1 (main @ 9fe147a, make_consensus.sh + count_consensus.py), per cell:
     bedtools intersect -u on the BED -> samtools sort/index -> umi_tools group
     (adjacency, edit distance 1, --paired, UB tag; exactly main's argv) -> BX per record;
     records with MAPQ >= 20 and a BX form units (BX, chr, floor(POS / 100) * 100);
     unit size n = its records (main's wc -l). Units with n < min_reads (2) are KEPT and
     flagged (catalogue section 1). Unit class at a target = main's consensus_on_umi on
     the unit's bam-readcount -b 20 entries at the site (main's own function, imported).
  v2 (genotype-v3 @ 61d8809, umi_grouping.py + count_consensus.py), per cell:
     group_reads (primary, MAPQ >= 20, UB, bundle per target, LD <= 2 hybrid merge) is
     imported and run unchanged; cluster class = classify_counts(allele_counts(entries))
     with n_min 3, f_min 0.6, on bam-readcount entries at -b 20 (SNV) / -b 0 (indel).

Per-record bam-readcount entries come from a read-level emulation of the site line
(the kit_indel.read_info logic validated in tickets #11 / #21). --check-brc K runs the
real bam-readcount on K cells (v1 units and v2 clusters as read groups, both versions'
-b settings) and reports any library whose entry counts differ from the emulation.

Inputs stay on the HPC; outputs are patient data (Parquet dataset per patient, HPC only).
Aggregate summaries (targets as T1..Tn) go to <out>/<S>/summary.json.
"""
import argparse
import glob
import hashlib
import importlib.util
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd
import pysam

MAPQ = 20          # min_mapping_quality, both versions
BQ = 20            # min_base_quality (v1 everywhere) / snv_min_base_quality (v2 SNV)
WIN = 100          # main window_width
V1_MIN_READS = 2   # main min_reads (unit file size gate and consensus n)
V1_FMIN = 0.6
V2_NMIN = 3
V2_FMIN = 0.6
V2_MAX_LD, V2_RATIO, V2_SMALL = 2, 2, 3
PAD = 60           # superset extraction pad around each target (bp)
UMI_TOOLS_ARGS = ["--edit-distance-threshold", "1", "--method", "adjacency", "--paired",
                  "--umi-tag=UB", "--extract-umi-method=tag"]

G = {}  # per-process globals (set before the pool forks)


# ---------------------------------------------------------------- module loading
def load_modules(main_bin, v3_bin, c89_dir):
    sys.path.insert(0, v3_bin)
    import count_consensus as cc3  # genotype-v3 @ 61d8809
    import umi_grouping as ug
    from genotyping import target_id
    spec = importlib.util.spec_from_file_location("cc_main", os.path.join(main_bin, "count_consensus.py"))
    ccm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ccm)   # main @ 9fe147a
    sys.path.insert(0, c89_dir)
    import common89 as c89
    return cc3, ug, target_id, ccm, c89


# ---------------------------------------------------------------- per-record site entry
def site_entry(r, s0, fa, w0):
    """bam-readcount site-line entries this record would add at 0-based position s0.

    Returns (entries, bq, in_pileup): entries is a tuple of strings ('A', 'A', '+TCTG' for an
    insertion read on its anchor, '-TTA' for a deletion starting at the site); bq is the
    base quality of the site base, or of the anchor base before a deletion (-1 if none);
    in_pileup is whether the record is in the pileup at s0 (aligned base or deletion).
    Logic of kit_indel.read_info (tickets #11 / #21), generalised to every target.
    """
    seq, q = r.query_sequence, r.query_qualities
    site, ins = None, []
    rp, qp = r.reference_start, 0
    for op, ln in r.cigartuples:
        if op in (0, 7, 8):
            if rp <= s0 < rp + ln:
                site = ("base", qp + s0 - rp)
            rp += ln
            qp += ln
        elif op == 1:
            if rp - 1 == s0 and seq is not None:
                ins.append(seq[qp:qp + ln])
            qp += ln
        elif op == 2:
            if rp == s0:
                site = ("del", ln, q[qp - 1] if (q is not None and qp > 0) else -1)
            elif site is None and rp <= s0 < rp + ln:
                site = ("in_del",)
            rp += ln
        elif op == 3:
            if site is None and rp <= s0 < rp + ln:
                site = ("skip",)
            rp += ln
        elif op == 4:
            qp += ln
    if site is None or site[0] == "skip":
        return (), -1, False
    if site[0] == "in_del":
        return (), -1, True
    if site[0] == "del":
        return ("-" + fa[s0 - w0:s0 - w0 + site[1]],), int(site[2]), True
    if seq is None:
        return (), -1, True
    qpos = site[1]
    return (seq[qpos],) + tuple("+" + s for s in ins), (int(q[qpos]) if q is not None else -1), True


def per_read_allele(entries, ref, alt, indel, strict, cc3):
    """Allele of one record at the site from its entries: REF / ALT / OTH / None.
    Tolerant = v3 count_consensus rule (indel_matches); strict = entry == alt."""
    if not entries:
        return None
    if indel:
        for e in entries:
            if e[0] in "+-":
                ok = (e == alt) if strict else cc3.indel_matches(e, alt)
                return "ALT" if ok else "OTH"
    b = entries[0]
    if b == ref:
        return "REF"
    if not indel and b == alt:
        return "ALT"
    if b in ("A", "C", "G", "T"):
        return "OTH"
    return None


def v1_unit_class(counter, t, ccm):
    """main's consensus_on_umi on one unit's -b 20 entries (one bam-readcount block)."""
    block = " ".join(f"{e}:{n}" for e, n in counter.items())
    line = f"{t['chr']}\t{t['start']}\t{t['ref']}\t0\tlib\t{{{block}}}"
    res = ccm.consensus_on_umi(line, t["ref"], t["alt"], V1_FMIN, V1_MIN_READS)
    for k in ("WT", "MUT", "MIS"):
        if res[k]:
            return k
    return "unlabelled"


# ---------------------------------------------------------------- per-cell work
def rkey(r):
    return (r.query_name, r.flag, r.reference_id, r.reference_start, r.cigarstring)


def run_v1_grouping(cell_bam, work):
    """main's make_consensus.sh up to umi_tools group; returns {record key: BX}."""
    bed = G["bed"]
    filt = os.path.join(work, "filtered_input.bam")
    with open(filt, "wb") as fo:
        subprocess.run(["bedtools", "intersect", "-abam", cell_bam, "-b", bed, "-u"], stdout=fo, check=True)
    subprocess.run(["samtools", "sort", filt, "-o", os.path.join(work, "sorted.bam")], check=True,
                   stderr=subprocess.DEVNULL)
    os.replace(os.path.join(work, "sorted.bam"), filt)
    subprocess.run(["samtools", "index", filt], check=True)
    with pysam.AlignmentFile(filt, "rb") as f:
        n_filt = f.count(until_eof=True)
    if n_filt == 0:
        return {}, set()
    env = dict(os.environ, PYTHONHASHSEED=str(G["hashseed"]))
    subprocess.run(["umi_tools", "group", "-I", filt, f"--group-out={work}/grouped_reads.tsv", "--output-bam",
                    "-S", os.path.join(work, "output.bam"), "-L", os.path.join(work, "umi.log")] + UMI_TOOLS_ARGS,
                   check=True, env=env, cwd=work, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    bx, inset = {}, set()
    with pysam.AlignmentFile(filt, "rb") as f:
        for r in f.fetch(until_eof=True):
            inset.add(rkey(r))
    with pysam.AlignmentFile(os.path.join(work, "output.bam"), "rb") as f:
        for r in f.fetch(until_eof=True):
            if r.has_tag("BX"):
                bx[rkey(r)] = r.get_tag("BX")
    return bx, inset


def process_cell(args):
    cell, cell_bam = args
    cc3, ug, ccm = G["cc3"], G["ug"], G["ccm"]
    T = G["targets"]
    work = tempfile.mkdtemp(prefix="c_", dir=G["tmp"])
    try:
        with pysam.AlignmentFile(cell_bam, "rb", check_sq=False) as f:
            reads = [r for r in f.fetch(until_eof=True) if not r.is_unmapped and r.cigartuples]
        # ---- v1
        bx, v1set = run_v1_grouping(cell_bam, work)
        unit_of, unit_n = {}, Counter()
        for r in reads:
            k = rkey(r)
            if k in bx and r.mapping_quality >= MAPQ:
                u = (bx[k], r.reference_name, ((r.reference_start + 1) // WIN) * WIN)
                unit_of[id(r)] = u
                unit_n[u] += 1
        uid = {u: i for i, u in enumerate(sorted(unit_n))}
        # ---- v2 (real group_reads, unchanged)
        v2c = {}
        bundles = defaultdict(Counter)
        for tid, c, r in ug.group_reads(reads, G["ug_targets"], min_mapq=MAPQ, max_ld=V2_MAX_LD,
                                        ratio=V2_RATIO, small_reads=V2_SMALL):
            v2c[(id(r), tid)] = c
            bundles[tid][r.get_tag("UB")] += 1
        seeds, csize = {}, Counter()
        for tid, counts in bundles.items():
            cl = ug.cluster_umis(counts, max_ld=V2_MAX_LD, ratio=V2_RATIO, small_reads=V2_SMALL)
            for u in sorted(counts, key=lambda x: (-counts[x], x)):
                seeds.setdefault((tid, cl[u]), u)
                csize[(tid, cl[u])] += counts[u]
        # ---- rows: record x target reached (bundle geometry, no flag / MAPQ filter)
        rows = []
        for t in T:
            tgt = t["ug"]
            for r in reads:
                if not ug.in_bundle(r, tgt):
                    continue
                ent, bq, inp = site_entry(r, t["s0"], t["fa"], t["w0"])
                rows.append((r, t, ent, bq, inp))
        # unit / cluster entry aggregation
        v1agg, v1pres = defaultdict(Counter), set()
        v2agg, v2pres = defaultdict(Counter), set()
        for r, t, ent, bq, inp in rows:
            u = unit_of.get(id(r))
            if u is not None and inp:
                v1pres.add((u, t["T"]))
                if ent and bq >= BQ:
                    v1agg[(u, t["T"])].update(ent)
            c = v2c.get((id(r), t["tid"]))
            if c is not None and inp:
                v2pres.add((c, t["T"]))
                if ent and (t["indel"] or bq >= BQ):
                    v2agg[(c, t["T"])].update(ent)
        v1cls = {}
        for (u, Tn) in v1pres:
            if unit_n[u] < V1_MIN_READS:
                v1cls[(u, Tn)] = "below_min_reads"
            else:
                v1cls[(u, Tn)] = v1_unit_class(v1agg.get((u, Tn), Counter()), G["tby"][Tn], ccm)
        v2cls = {}
        for (c, Tn) in v2pres:
            t = G["tby"][Tn]
            ra, aa, oa = cc3.allele_counts(list(v2agg.get((c, Tn), Counter()).items()), t["ref"], t["alt"])
            k = cc3.classify_counts(ra, aa, oa, V2_FMIN, V2_NMIN)
            v2cls[(c, Tn)] = (k, k == cc3.DISCARDED and ra > 0 and aa > 0)
        out = []
        for r, t, ent, bq, inp in rows:
            Tn = t["T"]
            u = unit_of.get(id(r))
            c = v2c.get((id(r), t["tid"]))
            ub = r.get_tag("UB") if r.has_tag("UB") else None
            kind = "supp" if r.is_supplementary else ("sec" if r.is_secondary else "prim")
            strand = "-" if r.is_reverse else "+"
            a_tol = per_read_allele(ent, t["ref"], t["alt"], t["indel"], False, cc3)
            a_str = per_read_allele(ent, t["ref"], t["alt"], t["indel"], True, cc3)
            if u is not None:
                vc = v1cls.get((u, Tn), "absent")
                v1 = (True, uid[u], u[2], unit_n[u], unit_n[u] < V1_MIN_READS, vc)
            else:
                v1 = (False, -1, -1, 0, False, None)
            if c is not None:
                k, mixed = v2cls.get((c, Tn), ("absent", False))
                v2 = (True, c, seeds[(t["tid"], c)], csize[(t["tid"], c)], k, mixed)
            else:
                v2 = (False, -1, None, 0, None, False)
            out.append((cell, Tn, hashlib.blake2b(r.query_name.encode(), digest_size=8).hexdigest(),
                        r.flag, kind, r.mapping_quality, strand, r.reference_start + 1, r.reference_end,
                        r.reference_end if strand == "+" else r.reference_start + 1,
                        ub, bx.get(rkey(r)), rkey(r) in v1set,
                        ",".join(ent), bq, inp, a_tol, a_str, a_tol is not None and bq >= BQ) + v1 + v2)
        df = pd.DataFrame(out, columns=COLUMNS)
        chk = check_brc(cell, reads, unit_of, unit_n, v1agg, v2c, v2agg, work) if cell in G["check_cells"] else None
        return cell, df, chk
    finally:
        shutil.rmtree(work, ignore_errors=True)


COLUMNS = ["cell", "T", "qname_hash", "flag", "kind", "mapq", "strand", "ref_start", "ref_end", "end3",
           "ub", "bx", "v1_input", "entry_raw", "bq_site", "in_pileup", "allele_tol", "allele_strict", "usable",
           "v1_in", "v1_unit", "v1_win", "v1_unit_n", "v1_below_min", "v1_class",
           "v2_in", "v2_cluster", "v2_seed_ub", "v2_cluster_reads", "v2_class", "v2_mixed"]


# ---------------------------------------------------------------- real bam-readcount check
def _brc(bam, sites, b, out):
    if not sites:
        return []
    sl = out + ".sites"
    with open(sl, "w") as f:
        for t in sites:
            f.write(f"{t['chr']}\t{t['start']}\t{t['start']}\n")
    res = subprocess.run(["bam-readcount", "-f", G["ref"], "--site-list", sl, "-b", str(b), bam, "-p"],
                         check=True, capture_output=True, text=True)
    return [l for l in res.stdout.splitlines() if l.strip()]


def _write_rg_bam(reads, rg_of, path):
    with pysam.AlignmentFile(G["cell_header_src"], "rb", check_sq=False) as f:
        h = f.header.to_dict()
    names = sorted(set(rg_of.values()))
    h["RG"] = [{"ID": n, "LB": n, "SM": "s"} for n in names]
    h["HD"] = {"VN": "1.6", "SO": "coordinate"}
    hdr = pysam.AlignmentHeader.from_dict(h)
    recs = []
    for r, n in rg_of.items():
        a = pysam.AlignedSegment.from_dict(reads[r].to_dict(), hdr)
        a.set_tag("RG", n, "Z")
        recs.append(a)
    recs.sort(key=lambda a: (a.reference_id, a.reference_start))
    with pysam.AlignmentFile(path, "wb", header=hdr) as o:
        for a in recs:
            o.write(a)
    pysam.index(path)


def _blocks(lines, cc3):
    out = {}
    for l in lines:
        chrom, pos, ref, libs = cc3.parse_readcount_line(l)
        for lib, ent in libs:
            out[(lib, chrom, pos)] = Counter({e: n for e, n in ent if n > 0 and e != "="})
    return out


def check_brc(cell, reads, unit_of, unit_n, v1agg, v2c, v2agg, work):
    """Compare the emulated per-library entries with real bam-readcount -p (v1 and v2)."""
    cc3 = G["cc3"]
    byid = {id(r): r for r in reads}
    res = {"v1_libs": 0, "v1_mismatch": 0, "v2_libs": 0, "v2_mismatch": 0, "examples": []}
    # v1: units with n >= min_reads, one RG per unit, -b 20, all targets
    rg = {i: f"{u[0]}_{u[1]}_{u[2]}" for i, u in unit_of.items() if unit_n[u] >= V1_MIN_READS}
    if rg:
        p = os.path.join(work, "v1.bam")
        _write_rg_bam(byid, rg, p)
        real = _blocks(_brc(p, G["targets"], BQ, p), cc3)
        emu = {}
        for (u, Tn), cnt in v1agg.items():
            if unit_n[u] >= V1_MIN_READS:
                t = G["tby"][Tn]
                emu[(f"{u[0]}_{u[1]}_{u[2]}", t["chr"], t["start"])] = +cnt
        for k in set(real) | set(emu):
            if real.get(k, Counter()) or emu.get(k, Counter()):
                res["v1_libs"] += 1
                if real.get(k, Counter()) != emu.get(k, Counter()):
                    res["v1_mismatch"] += 1
                    if len(res["examples"]) < 5:
                        t = next(x for x in G["targets"] if (x["chr"], x["start"]) == k[1:])
                        res["examples"].append(("v1", t["T"], dict(real.get(k, {})), dict(emu.get(k, {}))))
    # v2: one RG per (target, cluster); SNV pass -b 20, indel pass -b 0
    rg2 = {}
    reads2 = {}
    for (rid, tid), c in v2c.items():
        a = byid[rid]
        key = (rid, tid)
        reads2[key] = a
        rg2[key] = f"{tid}_{c}"
    if rg2:
        p = os.path.join(work, "v2.bam")
        _write_rg_bam(reads2, rg2, p)
        lines = _brc(p, [t for t in G["targets"] if not t["indel"]], BQ, p + "s") + \
            _brc(p, [t for t in G["targets"] if t["indel"]], 0, p + "i")
        real = {}
        for l in lines:
            chrom, pos, ref, libs = cc3.parse_readcount_line(l)
            for lib, ent in libs:
                tid = lib.rsplit("_", 1)[0]
                t = G["tbytid"].get(tid)
                if t is None or (t["chr"], t["start"]) != (chrom, pos):
                    continue
                real[(lib, t["T"])] = Counter({e: n for e, n in ent if n > 0 and e != "="})
        emu = {(f"{G['tby'][Tn]['tid']}_{c}", Tn): +cnt for (c, Tn), cnt in v2agg.items()}
        for k in set(real) | set(emu):
            if real.get(k, Counter()) or emu.get(k, Counter()):
                res["v2_libs"] += 1
                if real.get(k, Counter()) != emu.get(k, Counter()):
                    res["v2_mismatch"] += 1
                    if len(res["examples"]) < 10:
                        res["examples"].append(("v2", k[1], dict(real.get(k, {})), dict(emu.get(k, {}))))
    return res


# ---------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--inputs", required=True, help="q79_full/sheets/inputs.tsv")
    ap.add_argument("--key", required=True, help="q116 target_class_key.tsv")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--main-bin", required=True)
    ap.add_argument("--v3-bin", required=True)
    ap.add_argument("--c89", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tmp", required=True)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--hashseed", type=int, default=0, help="PYTHONHASHSEED for umi_tools group")
    ap.add_argument("--max-cells", type=int, default=0, help="mock: N random QC cells + 3 deepest")
    ap.add_argument("--seed", type=int, default=110)
    ap.add_argument("--check-brc", type=int, default=0, help="real bam-readcount check on K cells")
    ap.add_argument("--part-rows", type=int, default=1_000_000)
    a = ap.parse_args()
    t0 = time.time()
    cc3, ug, target_id, ccm, c89 = load_modules(a.main_bin, a.v3_bin, a.c89)
    S = a.sample
    inputs = pd.read_csv(a.inputs, sep="\t").set_index("sample")
    bam, bed = inputs.loc[S, "bam"], inputs.loc[S, "bed"]
    key = pd.read_csv(a.key, sep="\t")
    key = key[key["sample"] == S].set_index("target")

    fa = pysam.FastaFile(a.ref)
    targets = []
    for i, (c, s, e, ref, alt) in enumerate(c89.bed_keys(bed)):
        Tn = f"T{i + 1}"
        w0 = max(0, s - 1 - 200)
        targets.append(dict(T=Tn, chr=c, start=s, end=e, ref=ref, alt=alt, s0=s - 1, w0=w0,
                            fa=fa.fetch(c, w0, s - 1 + 200).upper(), indel=alt.startswith(("+", "-")),
                            tid=target_id(c, s, ref, alt), ug=ug.Target.from_bed(c, s, ref, alt),
                            target_class=key.loc[Tn, "target_class"], variant_class=key.loc[Tn, "variant_class"]))
    G.update(cc3=cc3, ug=ug, ccm=ccm, targets=targets, tby={t["T"]: t for t in targets},
             tbytid={t["tid"]: t for t in targets}, ug_targets=ug.read_targets(bed), bed=bed, ref=a.ref,
             hashseed=a.hashseed)
    assert [t.target_id for t in G["ug_targets"]] == [t["tid"] for t in targets], "BED target ids not unique"

    # compartments: common89.load rule (negative-control > Leukemic > Ambiguous > other), QC cells
    qc = c89.read_list(inputs.loc[S, "qc"])
    neg = c89.read_list(inputs.loc[S, "negatives"]) & qc
    lab = c89.read_labels(c89.label_path(S))
    comp = {}
    for b in qc:
        comp[b] = ("negative-control" if b in neg else "tumour" if lab.get(b) == "Leukemic"
                   else "ambiguous" if lab.get(b) == "Ambiguous" else "other")

    # superset of on-target reads (padded BED), split by CB
    tmp = os.path.join(a.tmp, S + (f"_mock{a.max_cells}" if a.max_cells else "") + f"_h{a.hashseed}")
    os.makedirs(tmp, exist_ok=True)
    G["tmp"] = tmp
    pbed = os.path.join(tmp, "padded.bed")
    with open(pbed, "w") as f:
        for t in targets:
            f.write(f"{t['chr']}\t{max(0, t['s0'] - PAD)}\t{t['s0'] + len(t['alt']) + PAD}\n")
    sup = os.path.join(tmp, "super.bam")
    subprocess.run(["samtools", "view", "-b", "-M", "-L", pbed, "-o", sup, bam], check=True)
    cdir = os.path.join(tmp, "cells")
    os.makedirs(cdir, exist_ok=True)
    subprocess.run(["samtools", "split", "-M", "-1", "-d", "CB", "-f", os.path.join(cdir, "%!.bam"), sup],
                   check=True)
    files = {}
    for p in glob.glob(os.path.join(cdir, "*.bam")):
        b = c89.bare(os.path.basename(p)[:-4])
        if b in qc:
            files[b] = p
    cells = sorted(files)
    if a.max_cells:
        rnd = random.Random(a.seed).sample(cells, min(a.max_cells, len(cells)))
        deep = sorted(cells, key=lambda c: -os.path.getsize(files[c]))[:3]
        cells = sorted(set(rnd) | set(deep))
    chk = set(sorted(cells, key=lambda c: -os.path.getsize(files[c]))[:max(0, a.check_brc // 2)])
    chk |= set(random.Random(a.seed + 1).sample(cells, min(len(cells), a.check_brc - len(chk)))) if a.check_brc else set()
    G["check_cells"] = chk
    G["cell_header_src"] = sup
    print(f"{S}: {len(qc)} QC cells, {len(files)} with on-target reads, processing {len(cells)}; "
          f"check {len(chk)}; setup {time.time() - t0:.0f}s", flush=True)

    odir = os.path.join(a.out, S + (f"_mock{a.max_cells}" if a.max_cells else "") +
                        ("" if a.hashseed == 0 else f"_h{a.hashseed}"))
    pdir = os.path.join(odir, "reads.parquet")
    if os.path.exists(pdir):
        shutil.rmtree(pdir)
    os.makedirs(pdir)
    buf, nbuf, part, nrows, checks = [], 0, 0, 0, []
    with Pool(a.workers) as pool:
        for i, (cell, df, ck) in enumerate(pool.imap_unordered(process_cell, [(c, files[c]) for c in cells], 4), 1):
            if ck is not None:
                checks.append(ck)
            if len(df):
                buf.append(df)
                nbuf += len(df)
            if nbuf >= a.part_rows or (i == len(cells) and buf):
                d = pd.concat(buf, ignore_index=True)
                d.insert(0, "sample", S)
                d.insert(2, "compartment", d["cell"].map(comp))
                d.insert(4, "target_class", d["T"].map(lambda x: G["tby"][x]["target_class"]))
                d.insert(5, "variant_class", d["T"].map(lambda x: G["tby"][x]["variant_class"]))
                d.to_parquet(os.path.join(pdir, f"part-{part:04d}.parquet"), index=False)
                nrows += len(d)
                part += 1
                buf, nbuf = [], 0
            if i % 500 == 0:
                print(f"  {i}/{len(cells)} cells, {time.time() - t0:.0f}s", flush=True)
    summ = dict(sample=S, qc_cells=len(qc), cells_with_reads=len(files), cells_processed=len(cells), rows=nrows,
                parts=part, hashseed=a.hashseed, seconds=round(time.time() - t0),
                compartments=dict(Counter(comp[c] for c in cells)))
    if checks:
        summ["check_brc"] = {k: sum(c[k] for c in checks) for k in ("v1_libs", "v1_mismatch", "v2_libs", "v2_mismatch")}
        summ["check_brc"]["cells"] = len(checks)
        ex = [e for c in checks for e in c["examples"]][:20]
        with open(os.path.join(odir, "check_brc_examples.json"), "w") as f:   # HPC only
            json.dump(ex, f, indent=1, default=str)
    with open(os.path.join(odir, "summary.json"), "w") as f:
        json.dump(summ, f, indent=1)
    print(json.dumps(summ), flush=True)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
