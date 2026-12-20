#!/usr/bin/env python3
"""Short-read anchor feasibility from a Cell Ranger molecule_info.h5.
usage: anchor.py SAMPLE LABEL H5 QC LR_TSV OUT_PREFIX
Writes OUT_PREFIX.lib.tsv (library identity) and OUT_PREFIX.targets.tsv (per target)."""
import sys, random, collections
import numpy as np, h5py

sample, label, h5, qc, lr_tsv, outp = sys.argv[1:7]
random.seed(108); rng = np.random.default_rng(108)
BASES = 'ACGT'

def dec(u, L):
    return ''.join(BASES[(int(u) >> (2 * (L - 1 - k))) & 3] for k in range(L))

qcs = [l.strip().split('-')[0] for l in open(qc) if l.strip()]
qset = set(qcs)
f = h5py.File(h5, 'r')
bcs = [b.decode().split('-')[0] for b in f['barcodes'][:]]
bc2i = {b: i for i, b in enumerate(bcs)}
names = [n.decode() for n in f['features/name'][:]]
N = f['feature_idx'].shape[0]
nb = len(bcs)

# library identity: per-barcode total UMIs, CR cells
tot = np.zeros(nb, dtype=np.int64)
lr = collections.defaultdict(list)  # (target) -> rows
genes = {}
for l in open(lr_tsv):
    if l.startswith('sample\t'):
        continue
    s, t, g, cb, ub, n = l.rstrip('\n').split('\t')
    lr[t].append((cb, ub, int(n))); genes[t] = g
tg = dict(l.rstrip('\n').split('\t') for l in open(lr_tsv + '.genes'))  # T -> gene, every BED row
gene_set = sorted(set(tg.values()))
gfid = {g: [i for i, n in enumerate(names) if n == g] for g in gene_set}
fid2g = {i: g for g, ids in gfid.items() for i in ids}
tf = np.array(sorted(fid2g), dtype=np.int64)
umilen = None
sr = collections.defaultdict(set)  # (gene, bcidx) -> set(umi int)
CH = 20_000_000
for s in range(0, N, CH):
    e = min(N, s + CH)
    bi = f["barcode_idx"][s:e].astype(np.int64)
    tot += np.bincount(bi, minlength=nb).astype(np.int64)
    fi = f['feature_idx'][s:e]
    m = np.isin(fi, tf)
    if m.any():
        um = f['umi'][s:e][m]
        for b, fe, u in zip(bi[m], fi[m], um):
            sr[(fid2g[int(fe)], int(b))].add(int(u))
L = 12
pf = f['barcode_info/pass_filter'][:]
cr_cells = set(int(x) for x in pf[:, 0])
qidx = [bc2i[b] for b in qcs if b in bc2i]
qin_cr = sum(1 for i in qidx if i in cr_cells)
qtot = tot[qidx] if qidx else np.array([0])
cr_tot = tot[list(cr_cells)]
with open(outp + '.lib.tsv', 'w') as o:
    o.write('sample\tlabel\tn_qc\tqc_in_h5_barcodes\tqc_with_umis\tcr_cells\tqc_in_cr_cells\tmedian_umis_qc\tmedian_umis_cr_cells\tn_molecules\tchemistry\n')
    chem = ''
    try:
        import json
        chem = json.loads(f['metrics_json'][()]).get('chemistry_description', '') if 'metrics_json' in f else ''
    except Exception:
        chem = ''
    o.write(f'{sample}\t{label}\t{len(qcs)}\t{len(qidx)}\t{int((qtot > 0).sum())}\t{len(cr_cells)}\t{qin_cr}\t{float(np.median(qtot))}\t{float(np.median(cr_tot))}\t{N}\t{chem}\n')

qbi = [bc2i.get(b, -1) for b in qcs]
def ham_le1(a, sset):
    for s in sset:
        x = a ^ s
        # count differing 2-bit symbols
        d = 0
        while x:
            if x & 3:
                d += 1
                if d > 1:
                    break
            x >>= 2
        if d <= 1:
            return True
    return False

def enc(s):
    v = 0
    for ch in s:
        v = (v << 2) | BASES.index(ch)
    return v

with open(outp + '.targets.tsv', 'w') as o:
    o.write('sample\tlabel\ttarget\tgene_in_features\tn_features\tqc_cells_sr_ge1\tfrac_qc_sr_ge1\tmedian_sr_umis_pos\tmedian_sr_umis_all\t'
            'lr_cells\tlr_ubs\tmedian_lr_ubs_per_cell\tlr_cells_with_sr\tfrac_lr_cells_with_sr\t'
            'ub_exact\tub_ham1\tnull_exact\tnull_ham1\tub2_n\tub2_exact\tub2_ham1\tlr_cells_ge1_exact\tfrac_lr_cells_ge1_exact\n')
    for t in sorted(tg, key=lambda x: int(x[1:])):
        g = tg[t]
        nf = len(gfid.get(g, []))
        cnt = np.array([len(sr.get((g, i), ())) if i >= 0 else 0 for i in qbi])
        pos = cnt[cnt > 0]
        rows = [(cb, ub, n) for cb, ub, n in lr.get(t, []) if set(ub) <= set(BASES) and len(ub) == L]
        cells = collections.defaultdict(list)
        for cb, ub, n in rows:
            cells[cb].append((enc(ub), n))
        donors = [i for i in qbi if i >= 0 and (g, i) in sr]
        ex = h1 = nex = nh1 = u2 = u2e = u2h = cge = 0
        cws = 0
        for cb, lst in cells.items():
            i = bc2i.get(cb, -1)
            S = sr.get((g, i), set())
            if S:
                cws += 1
            hit = False
            for u, n in lst:
                e_ = u in S; h_ = e_ or ham_le1(u, S)
                ex += e_; h1 += h_; hit |= e_
                if n >= 2:
                    u2 += 1; u2e += e_; u2h += h_
            cge += hit
            # cross-cell null: a random other QC cell with SR UMIs for this gene
            cand = [d for d in random.sample(donors, min(len(donors), 3)) if d != i] if donors else []
            if cand:
                D = sr[(g, cand[0])]
                for u, n in lst:
                    ne = u in D; nex += ne; nh1 += ne or ham_le1(u, D)
        nu = len(rows); nc = len(cells)
        fr = lambda a, b: f'{a / b:.4f}' if b else 'NA'
        lrc = [len(v) for v in cells.values()]
        o.write(f'{sample}\t{label}\t{t}\t{int(nf > 0)}\t{nf}\t{int((cnt > 0).sum())}\t{fr(int((cnt > 0).sum()), len(qcs))}\t'
                f'{float(np.median(pos)) if len(pos) else 0}\t{float(np.median(cnt))}\t'
                f'{nc}\t{nu}\t{float(np.median(lrc)) if lrc else 0}\t{cws}\t{fr(cws, nc)}\t'
                f'{fr(ex, nu)}\t{fr(h1, nu)}\t{fr(nex, nu)}\t{fr(nh1, nu)}\t{u2}\t{fr(u2e, u2)}\t{fr(u2h, u2)}\t{cge}\t{fr(cge, nc)}\n')
        print(sample, label, t, nf, nc, nu, ex, flush=True)
