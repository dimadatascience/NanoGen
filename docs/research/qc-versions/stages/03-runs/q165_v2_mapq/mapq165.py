"""v2 at lower MAPQ limits (ticket #165, map #106): one patient, MAPQ 20 / 15 / 10.

Runs genotype-v2 @ 9c233de's own code, per cell, exactly as its CONSENSUS module does, then
COLLAPSE and GENOTYPING; only --min_mapq changes between arms. Everything else is v2's defaults
(umi_max_ld 2, umi_ratio 2, umi_small_reads 3, min_reads 3, min_fraction 0.6,
snv_min_base_quality 20, error_floor 1e-4, min_mut_umis 1).

  SPLIT      samtools view -M -L (targets +- 60 bp) then samtools split -M -1 -d CB (as #110; the
             padded superset holds every record that can reach a v2 bundle). A cell with no record in
             the superset has an all-zero row in the pipeline; it is listed, not re-created.
  CONSENSUS  per cell x MAPQ: umi_grouping.write_grouped_bam (imported, unchanged) -> bam-readcount -p
             SNV pass (-b 20) then indel pass (-b 0) on the BED rows split by alt as consensus.nf's awk
             -> count_consensus.count_targets (imported, unchanged) -> the cell table, barcode column.
  COLLAPSE   concatenation of the cell tables (header once), gzip.
  GENOTYPING v2 bin/long_reads/genotyping.py as a subprocess, with genotyping.nf's arguments.

Read level (items 1 and 4): one row per primary, UB-tagged record x v2 bundle it reaches, any MAPQ,
with its cluster under each limit (-1 = not grouped), and its per-read allele at the site from the
read-level bam-readcount emulation of #110 (kit_indel.read_info logic; v2 rule: -b 20 at SNVs,
none at indels; tolerant indel match). Cluster classes from the emulation are tallied per cell x
target and compared with the real count table (check field in summary.json).

Patient data in, patient data out: outputs stay on the HPC. summary.json is aggregate only.
"""
import argparse
import glob
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from multiprocessing import Pool

import pandas as pd
import pysam

BQ = 20
NMIN, FMIN = 3, 0.6
MAX_LD, RATIO, SMALL = 2, 2, 3
ERROR_FLOOR, MIN_MUT_UMIS = "0.0001", "1"
PAD = 60
G = {}


def site_entry(r, s0, fa, w0):
    """bam-readcount entries one record adds at 0-based s0: (entries, bq, in_pileup). From #110."""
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


def per_read_allele(entries, ref, alt, indel, cc):
    """REF / ALT / OTH / None for one record (v2 tolerant indel match). From #110."""
    if not entries:
        return None
    if indel:
        for e in entries:
            if e[0] in "+-":
                return "ALT" if cc.indel_matches(e, alt) else "OTH"
    b = entries[0]
    if b == ref:
        return "REF"
    if not indel and b == alt:
        return "ALT"
    if b in ("A", "C", "G", "T"):
        return "OTH"
    return None


def brc(bam, sites_bed, b):
    if not os.path.getsize(sites_bed):
        return []
    res = subprocess.run(["bam-readcount", "-f", G["ref"], "--site-list", sites_bed, "-b", str(b), bam, "-p"],
                         check=True, capture_output=True, text=True)
    return res.stdout.splitlines(keepends=True)


LIB = re.compile(r"([^\t{}]+)\t\{([^}]*)\}")


def split_lines(lines, keys):
    """Split batched bam-readcount -p lines into per-(cell index, MAPQ) lines: each keeps the site fields
    and only that key's library blocks, renamed back to <target_id>_<cluster ID>; a key without a block at
    a site gets no line, as in a per-cell run. count_targets reads only the site fields and the blocks."""
    out = {k: [] for k in keys}
    for line in lines:
        head = "\t".join(line.split("\t", 4)[:4])
        per = defaultdict(list)
        for lib, body in LIB.findall(line):
            ci, m, name = lib.split("~", 2)
            per[(int(ci), int(m))].append(f"{name}\t{{{body}}}")
        for k, blocks in per.items():
            out[k].append(head + "\t" + "\t".join(blocks) + "\n")
    return out


def per_cell_tables(cell, cell_bam, work):
    """CONSENSUS exactly as consensus.nf, one cell at a time (validation path)."""
    ug, cc = G["ug"], G["cc"]
    tables = {}
    for m in G["mapqs"]:
        gb = os.path.join(work, f"{cell}_grouped_{m}.bam")
        ug.write_grouped_bam(cell_bam, G["bed"], gb, min_mapq=m, max_ld=MAX_LD, ratio=RATIO, small_reads=SMALL)
        lines = brc(gb, G["snv_bed"], BQ) + brc(gb, G["indel_bed"], 0)
        tab = cc.count_targets(G["target_df"], lines, FMIN, NMIN)
        tab["barcode"] = cell
        tables[m] = tab
    return tables


def process_batch(batch):
    """CONSENSUS for a batch of cells and every MAPQ arm with one bam-readcount call per pass: group_reads
    (imported, unchanged) per cell x arm; every cluster a read group <cell index>~<MAPQ>~<target_id>_<cluster>
    in one BAM (records as write_grouped_bam writes them); bam-readcount -p SNV pass then indel pass; lines
    split back per cell x arm; count_targets (imported, unchanged)."""
    ug, cc = G["ug"], G["cc"]
    T, mapqs = G["targets"], G["mapqs"]
    work = tempfile.mkdtemp(prefix="b_", dir=G["tmp"])
    tm = Counter()
    try:
        t1 = time.time()
        with pysam.AlignmentFile(batch[0][1], "rb", check_sq=False) as f:
            header = f.header.to_dict()
        reads_of, cl_of, recs = {}, {}, []
        for ci, (cell, cell_bam) in enumerate(batch):
            with pysam.AlignmentFile(cell_bam, "rb", check_sq=False) as f:
                reads_of[ci] = list(f.fetch(until_eof=True))
            for m in mapqs:
                for tid, c, r in ug.group_reads(reads_of[ci], G["ug_targets"], min_mapq=m, max_ld=MAX_LD,
                                                ratio=RATIO, small_reads=SMALL):
                    cl_of[(ci, m, id(r), tid)] = c
                    recs.append((f"{ci}~{m}~{ug.read_group(tid, c)}", r))
        names = sorted({n for n, _ in recs})
        header["HD"] = {**header.get("HD", {"VN": "1.6"}), "SO": "coordinate"}
        header["RG"] = [{"ID": n, "LB": n, "SM": "batch"} for n in names]
        hdr = pysam.AlignmentHeader.from_dict(header)
        gu = os.path.join(work, "grouped_unsorted.bam")
        with pysam.AlignmentFile(gu, "wb", header=hdr) as o:   # streamed: no copies held in memory
            for n, r in recs:
                a = pysam.AlignedSegment.from_dict(r.to_dict(), hdr)
                a.set_tag("RG", n, "Z")
                a.set_tag("MI", n.split("~", 2)[2], "Z")
                o.write(a)
        del recs
        gb = os.path.join(work, "grouped.bam")
        pysam.sort("-m", "256M", "-o", gb, gu)
        os.remove(gu)
        pysam.index(gb)
        tm["group"] += time.time() - t1
        t1 = time.time()
        keys = [(ci, m) for ci in range(len(batch)) for m in mapqs]
        snv = split_lines(brc(gb, G["snv_bed"], BQ), keys)
        ind = split_lines(brc(gb, G["indel_bed"], 0), keys)
        tm["brc"] += time.time() - t1
        results = []
        for ci, (cell, cell_bam) in enumerate(batch):
            t1 = time.time()
            tables = {}
            for m in mapqs:
                tab = cc.count_targets(G["target_df"], snv[(ci, m)] + ind[(ci, m)], FMIN, NMIN)
                tab["barcode"] = cell
                tables[m] = tab
            tm["count"] += time.time() - t1
            chk = Counter()
            if G["validate"]:
                t1 = time.time()
                ref = per_cell_tables(cell, cell_bam, work)
                for m in mapqs:
                    chk[f"m{m}_batch_vs_percell_rows"] += len(ref[m])
                    chk[f"m{m}_batch_vs_percell_mismatch"] += int((ref[m].reset_index(drop=True)
                                                                   != tables[m].reset_index(drop=True)).any(axis=1).sum())
                tm["validate"] += time.time() - t1
            # read level: primary mapped (any MAPQ), UB, in bundle
            t1 = time.time()
            rows = []
            for r in reads_of[ci]:
                if r.flag & ug.NOT_PRIMARY_MAPPED or not r.has_tag("UB") or not r.cigartuples:
                    continue
                for t in T:
                    if not ug.in_bundle(r, t["ug"]):
                        continue
                    ent, bq, inp = site_entry(r, t["s0"], t["fa"], t["w0"])
                    usable = bool(ent) and (t["indel"] or bq >= BQ)
                    al = per_read_allele(ent, t["ref"], t["alt"], t["indel"], cc) if usable else None
                    rows.append([cell, t["T"], r.mapping_quality, r.get_tag("UB"), inp, usable, ",".join(ent), al]
                                + [cl_of.get((ci, m, id(r), t["tid"]), -1) for m in mapqs])
            rd = pd.DataFrame(rows, columns=["cell", "T", "mapq", "ub", "in_pileup", "usable", "entry", "allele"]
                              + [f"c{m}" for m in mapqs])
            tm["reads"] += time.time() - t1
            t1 = time.time()
            # cluster classes from per-read alleles (the rule compare165.py uses) vs the real count table
            for m in mapqs:
                emu = defaultdict(Counter)
                sub = rd[(rd[f"c{m}"] >= 0) & rd["in_pileup"]]
                if len(sub):
                    agg = (sub.assign(r=sub["allele"] == "REF", a=sub["allele"] == "ALT", o=sub["allele"] == "OTH")
                           .groupby(["T", f"c{m}"])[["r", "a", "o"]].sum())
                    for (Tn, _), ra, aa, oa in zip(agg.index, agg["r"], agg["a"], agg["o"]):
                        emu[Tn][cc.classify_counts(int(ra), int(aa), int(oa), FMIN, NMIN)] += 1
                tab = tables[m]
                for ch, st, al, w, mu, o, sn in zip(tab["chr"], tab["start"], tab["alt"], tab["WT"], tab["MUT"],
                                                    tab["OTH"], tab["subnmin_umis"]):
                    e = emu.get(G["t_of_row"][(ch, int(st), al)], Counter())
                    chk[f"m{m}_rows"] += 1
                    chk[f"m{m}_mismatch"] += (int(w), int(mu), int(o), int(sn)) != (e["WT"], e["MUT"], e["OTH"],
                                                                                      e[cc.SUBNMIN])
            tm["check"] += time.time() - t1
            results.append((cell, tables, rd, dict(chk)))
        results[0][3].update({f"sec_{k}": v for k, v in tm.items()})
        return results
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--v2-bin", required=True)
    ap.add_argument("--c89", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tmp", required=True)
    ap.add_argument("--mapqs", default="20,15,10")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--max-cells", type=int, default=0)
    ap.add_argument("--seed", type=int, default=165)
    ap.add_argument("--batch", type=int, default=20, help="cells per bam-readcount call")
    ap.add_argument("--validate", action="store_true", help="also run consensus.nf per cell and diff the tables")
    a = ap.parse_args()
    t0 = time.time()
    sys.path.insert(0, a.v2_bin)
    sys.path.insert(0, a.c89)
    import count_consensus as cc
    import umi_grouping as ug
    from genotyping import target_id
    import common89 as c89

    S = a.sample
    mapqs = [int(x) for x in a.mapqs.split(",")]
    inputs = pd.read_csv(a.inputs, sep="\t").set_index("sample")
    bam, bed = inputs.loc[S, "bam"], inputs.loc[S, "bed"]
    tag = S + (f"_mock{a.max_cells}" if a.max_cells else "")
    tmp = os.path.join(a.tmp, tag)
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    odir = os.path.join(a.out, tag)
    os.makedirs(odir, exist_ok=True)

    fa = pysam.FastaFile(a.ref)
    targets = []
    for i, (c, s, e, ref, alt) in enumerate(c89.bed_keys(bed)):
        w0 = max(0, s - 1 - 200)
        targets.append(dict(T=f"T{i + 1}", chr=c, start=s, ref=ref, alt=alt, s0=s - 1, w0=w0,
                            fa=fa.fetch(c, w0, s - 1 + 200).upper(), indel=alt.startswith(("+", "-")),
                            tid=target_id(c, s, ref, alt), ug=ug.Target.from_bed(c, s, ref, alt)))
    ug_targets = ug.read_targets(bed)
    assert [t.target_id for t in ug_targets] == [t["tid"] for t in targets], "BED target ids not unique"
    target_df = pd.read_csv(bed, sep="\t", header=None)
    target_df.columns = ["chr", "start", "end", "ref", "alt", "gene"]
    snv_bed, indel_bed = os.path.join(tmp, "snv_targets.bed"), os.path.join(tmp, "indel_targets.bed")
    with open(bed) as f, open(snv_bed, "w") as fs, open(indel_bed, "w") as fi:
        for line in f:   # consensus.nf: awk -F'\t' '$5 !~ /^[+-]/' / '$5 ~ /^[+-]/'
            col5 = line.rstrip("\n").split("\t")[4] if line.count("\t") >= 4 else ""
            (fi if re.match(r"^[+-]", col5) else fs).write(line)
    G.update(validate=a.validate, ug=ug, cc=cc, targets=targets, tby={t["T"]: t for t in targets}, ug_targets=ug_targets, bed=bed,
             ref=a.ref, mapqs=mapqs, target_df=target_df, snv_bed=snv_bed, indel_bed=indel_bed, tmp=tmp,
             t_of_row={(t["chr"], t["start"], t["alt"]): t["T"] for t in targets})

    pbed = os.path.join(tmp, "padded.bed")
    with open(pbed, "w") as f:
        for t in targets:
            f.write(f"{t['chr']}\t{max(0, t['s0'] - PAD)}\t{t['s0'] + len(t['alt']) + PAD}\n")
    sup = os.path.join(tmp, "super.bam")
    subprocess.run(["samtools", "view", "-b", "-M", "-L", pbed, "-o", sup, bam], check=True)
    cdir = os.path.join(tmp, "cells")
    os.makedirs(cdir)
    subprocess.run(["samtools", "split", "-M", "-1", "-d", "CB", "-f", os.path.join(cdir, "%!.bam"), sup], check=True)
    files = {os.path.basename(p).split(".")[0]: p for p in glob.glob(os.path.join(cdir, "*.bam"))}
    cells = sorted(files)
    if a.max_cells:
        rnd = random.Random(a.seed).sample(cells, min(a.max_cells, len(cells)))
        deep = sorted(cells, key=lambda c: -os.path.getsize(files[c]))[:3]
        cells = sorted(set(rnd) | set(deep))
    print(f"{tag}: {len(files)} cells in the superset, processing {len(cells)}; setup {time.time() - t0:.0f}s",
          flush=True)

    tabs = {m: [] for m in mapqs}
    chk, part, buf, nbuf, nrows = Counter(), 0, [], 0, 0
    rdir = os.path.join(odir, "reads")
    shutil.rmtree(rdir, ignore_errors=True)
    os.makedirs(rdir)
    order = cells[:]
    random.Random(a.seed + 1).shuffle(order)   # spread deep cells over batches
    batches = [[(c, files[c]) for c in order[k:k + a.batch]] for k in range(0, len(order), a.batch)]
    i = 0
    with Pool(a.workers) as pool:
        for res in pool.imap_unordered(process_batch, batches, 1):
          for cell, tables, rd, ck in res:
            i += 1
            for m in mapqs:
                tabs[m].append(tables[m])
            chk.update(ck)
            if len(rd):
                buf.append(rd)
                nbuf += len(rd)
            if nbuf >= 2_000_000 or (i == len(cells) and buf):
                d = pd.concat(buf, ignore_index=True)
                d.to_pickle(os.path.join(rdir, f"part-{part:04d}.pkl.gz"))
                nrows += len(d)
                part += 1
                buf, nbuf = [], 0
            if i % 500 == 0:
                print(f"  {i}/{len(cells)} cells, {time.time() - t0:.0f}s", flush=True)

    geno = {}
    for m in mapqs:
        order = {c: k for k, c in enumerate(cells)}
        tab = pd.concat(sorted(tabs[m], key=lambda x: order[x["barcode"].iloc[0]]), ignore_index=True)
        cpath = os.path.join(odir, f"counts_m{m}.csv.gz")
        tab.to_csv(cpath, index=False, compression="gzip")
        t1 = time.time()
        subprocess.run([sys.executable, os.path.join(a.v2_bin, "genotyping.py"), "--input", cpath,
                        "--output", os.path.join(odir, f"{S}_m{m}.csv"),
                        "--targets_output", os.path.join(odir, f"{S}_m{m}_targets.csv"),
                        "--error_floor", ERROR_FLOOR, "--min_mut_umis", MIN_MUT_UMIS,
                        "--snv_min_base_quality", str(BQ)], check=True)
        g = pd.read_csv(os.path.join(odir, f"{S}_m{m}.csv"))
        geno[m] = dict(rows=len(g), seconds=round(time.time() - t1),
                       calls={k: int(v) for k, v in g["genotype"].fillna("NA").value_counts().items()})
    summ = dict(sample=S, tag=tag, mapqs=mapqs, batch=a.batch, validate=a.validate, cells_superset=len(files), cells_processed=len(cells),
                read_rows=nrows, read_parts=part, emulation_check=dict(chk), genotyping=geno,
                seconds=round(time.time() - t0))
    with open(os.path.join(odir, "summary.json"), "w") as f:
        json.dump(summ, f, indent=1)
    print(json.dumps(summ), flush=True)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
