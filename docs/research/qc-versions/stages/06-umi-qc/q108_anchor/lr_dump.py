#!/usr/bin/env python3
"""Dump long-read (target, CB, UB, nreads) at each BED site, QC cells only, primary reads.
usage: lr_dump.py SAMPLE BAM BED QC OUT_TSV"""
import sys, collections, pysam

sample, bam, bed, qc, out = sys.argv[1:6]
qcs = set(l.strip().split('-')[0] for l in open(qc) if l.strip())
rows = [l.rstrip('\n').split('\t') for l in open(bed) if l.strip() and not l.startswith(('#', 'track'))]
f = pysam.AlignmentFile(bam)
with open(out, 'w') as o:
    o.write('sample\ttarget\tgene\tcb\tub\tnreads\n')
    for i, r in enumerate(rows, 1):
        chrom, pos, gene = r[0], int(r[1]), r[5] if len(r) > 5 else 'NA'
        c = collections.Counter()
        for a in f.fetch(chrom, max(pos - 1, 0), pos):
            if a.is_unmapped or a.is_secondary or a.is_supplementary:
                continue
            if not (a.has_tag('CB') and a.has_tag('UB')):
                continue
            cb = a.get_tag('CB').split('-')[0]
            if cb not in qcs:
                continue
            c[(cb, a.get_tag('UB'))] += 1
        for (cb, ub), n in c.items():
            o.write(f'{sample}\tT{i}\t{gene}\t{cb}\t{ub}\t{n}\n')
        print(sample, f'T{i}', len(c), flush=True)
