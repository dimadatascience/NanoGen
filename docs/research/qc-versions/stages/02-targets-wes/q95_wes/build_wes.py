"""Ticket 95 (map 92): per-patient WES table keyed by target_id.

One TSV per patient in out/<S>_wes.tsv; aggregate coverage in out/summary.txt.
CCF = PyClone cellular_prevalence (+/- std) where the target is in PyClone,
else the copy-aware CCF of tickets 77/87 (recomputed here from the same DRAGEN
VCF counts with their fixed purity and copy states, and checked against them).
"""
import csv, gzip, os, sys
import pysam

W = '/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/wes/zhan_analysis'
N = '/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment'
PG = '/hpcnfs/scratch/P_DIMA_SCMSEQ/softwares/phenotype_genotype/data'
C = '/hpcnfs/scratch/DIMA/zhan/dragen/231006_aml_caprioli'
R = '/beegfs/scratch/ieo6129/scmseq/q84_restart/derived'
BIO = {'PALM08_E': f'{W}/240126_palm/annotations/variant_biomarkers/240319/biomarkers/PALM_08_E/PALM_08_E',
       'PALM11_E': f'{W}/240513_palm/annotations/variant_biomarkers/240516/biomarkers/PALM_11_E/PALM_11_E',
       'PALM14_E': f'{W}/240513_palm/annotations/variant_biomarkers/240516/biomarkers/PALM_14_E/PALM_14_E'}
MAF_OVERRIDE = dict(a.split('=', 1) for a in sys.argv[1:])  # e.g. PALM08_E=/path/newer.maf

S = {
 'PALM08_E': dict(bed=f'{N}/zhan_analysis/panel2025/nested/PALM08E/target.bed',
                  maf=BIO['PALM08_E'] + '.maf', pyc=BIO['PALM08_E'] + '.pyclone.output.tsv',
                  vcf=f'{W}/240126_palm/PALM_08_E/PALM_08_E.hard-filtered.vcf.gz', tum='PALM_08_E',
                  p=0.93, clonal={1, 2, 3, 4}, kind={}),
 'PALM11_E': dict(bed=f'{N}/ozay_analysis/nanogen_results/bed_files/PALM11_E.bed',
                  maf=BIO['PALM11_E'] + '.maf', pyc=BIO['PALM11_E'] + '.pyclone.output.tsv',
                  vcf=f'{W}/240513_palm/PALM_11_E/PALM_11_E.hard-filtered.vcf.gz', tum='PALM_11_E',
                  p=0.93, clonal={1}, kind={}),
 'PALM14_E': dict(bed=f'{N}/zhan_analysis/panel2026/PALM14E/target.bed',
                  maf=BIO['PALM14_E'] + '.maf', pyc=BIO['PALM14_E'] + '.pyclone.output.tsv',
                  vcf=f'{W}/240513_palm/PALM_14_E/PALM_14_E.hard-filtered.vcf.gz', tum='PALM_14_E',
                  p=0.79, clonal=set(range(1, 8)), kind={}),
 # copy states fixed by ticket 87 (q87_clonal/ccf.py); NA = not PASS somatic / absent
 'AML4': dict(bed=f'{R}/AML4.bed', maf=f'{PG}/S34028_AML4_D.small_mutations.cancervar.escat.maf', pyc=None,
              vcf=f'{C}/S34028_AML4_D/S34028_AML4_D.hard-filtered.vcf.gz', tum=None, p=0.77,
              clonal={1, 2, 3, 4, 6, 7, 8, 9, 10}, kind={1: 'X', 6: 'X'}),
 'AML5': dict(bed=f'{R}/AML5.bed', maf=f'{PG}/S34030_AML5_D.small_mutations.cancervar.escat.maf', pyc=None,
              vcf=f'{C}/S34030_AML5_D/S34030_AML5_D.hard-filtered.vcf.gz', tum=None, p=0.88,
              clonal={1, 2, 3, 5, 6, 7, 9, 10, 12}, kind={1: 'hi', 4: 'L1', 6: 'L1', 13: 'NA', 14: 'NA', 15: 'NA', 16: 'X'}),
 'sAML1': dict(bed=f'{R}/sAML1.bed', maf=f'{PG}/S29942_sAML1_D.small_mutations.cancervar.escat.maf', pyc=None,
               vcf=f'{C}/S29942_sAML1_D/S29942_sAML1_D.hard-filtered.vcf.gz', tum=None, p=0.67,
               clonal={2, 3, 4, 5, 7, 9, 10, 11, 12, 13, 14}, kind={11: 'hi'}),
}
for s, d in S.items():
    if s in MAF_OVERRIDE: d['maf'] = MAF_OVERRIDE[s]


def bed_targets(bed):
    out = []
    for i, l in enumerate(open(bed)):
        f = l.rstrip('\r\n').split('\t')
        out.append(dict(target_id=f'T{i+1}', idx=i + 1, chrom=f[0], pos=int(f[1]), ref=f[3], alt=f[4], gene=f[5] if len(f) > 5 else ''))
    return out


def maf_key(t):
    """Target -> MAF (chrom, start, ref, alt) under the MAF indel convention."""
    a = t['alt']
    if a.startswith('+'): return (t['chrom'], t['pos'], '-', a[1:])
    if a.startswith('-'): return (t['chrom'], t['pos'], a[1:], '-')
    return (t['chrom'], t['pos'], t['ref'], a)


def vcf_key(t):
    a = t['alt']
    if a.startswith('+'): return (t['pos'], t['ref'], t['ref'] + a[1:])
    if a.startswith('-'): return None  # anchor base unknown from the BED; matched by position below
    return (t['pos'], t['ref'], a)


def read_maf(path):
    op = gzip.open if path.endswith('.gz') else open
    rows = [l.rstrip('\n').split('\t') for l in op(path, 'rt') if not l.startswith('#')]
    h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:]]


def read_pyclone(path):
    if not path or not os.path.exists(path): return None
    out = {}
    for r in csv.DictReader(open(path), delimiter='\t'):
        loc, ref, alt = r['mutation_id'].split('.')[:3]
        c, rng = loc.split(':')
        out[(c, int(rng.split('-')[0]), ref, alt)] = r
    # PyClone input (counts and copy state it was fed), next to the output in pyclone/
    inp = os.path.join(os.path.dirname(path), 'pyclone', os.path.basename(path).replace('.output.tsv', '.tsv'))
    if os.path.exists(inp):
        for r in csv.DictReader(open(inp), delimiter='\t'):
            loc, ref, alt = r['mutation_id'].split('.')[:3]
            c, rng = loc.split(':')
            k = (c, int(rng.split('-')[0]), ref, alt)
            if k in out: out[k]['_in'] = r
    return out


_TXT = {}


def _text_records(path, tum):
    """Plain-gzip VCF (not bgzf, no seek): scan once into (chrom,pos,ref,alt) -> (filter, refAD, altAD)."""
    if path not in _TXT:
        rec, samples = {}, None
        for l in gzip.open(path, 'rt'):
            if l.startswith('##'): continue
            x = l.rstrip('\n').split('\t')
            if l.startswith('#'): samples = x[9:]; continue
            fmt_ = x[8].split(':')
            sm = dict(zip(fmt_, x[9 + samples.index(tum)].split(':')))
            ad = [int(a) for a in sm['AD'].split(',')]
            rec[(x[0], int(x[1]), x[3], x[4].split(',')[0])] = (x[6].split(';'), ad[0], ad[1])
        _TXT[path] = rec
    return _TXT[path]


def _hit(k, t, pos, ref, alt):
    if k is not None: return (pos, ref, alt) == k
    # deletion: VCF anchor is pos-1, deleted bases follow
    return pos == t['pos'] - 1 and ref[1:] == t['alt'][1:] and alt == ref[0]


def vcf_counts(d, t):
    k = vcf_key(t)
    try:
        v = pysam.VariantFile(d['vcf'])
        tum = d['tum'] or list(v.header.samples)[-1]
        for r in v.fetch(t['chrom'], max(0, t['pos'] - 2), t['pos'] + 1):
            if _hit(k, t, r.pos, r.ref, r.alts[0]):
                ad = r.samples[tum]['AD']
                return list(r.filter), ad[0], ad[1]
        return None, None, None
    except NotImplementedError:
        for (c, pos, ref, alt), val in _text_records(d['vcf'], d['tum']).items():
            if c == t['chrom'] and abs(pos - t['pos']) <= 2 and _hit(k, t, pos, ref, alt):
                return val
        return None, None, None


def fallback_ccf(kind, vaf, p):
    if kind == 'NA' or vaf is None: return None
    if kind == 'X': return vaf / p
    if kind == 'L1': return vaf * (p + 2 * (1 - p)) / p
    return 2 * vaf / p


COLS = ['target_id', 'chrom', 'pos', 'ref', 'alt', 'gene', 'maf_matched', 'maf_variant_type', 't_ref_count', 't_alt_count',
        'vaf', 'vaf_x2', 'pyclone_cp', 'pyclone_cp_std', 'pyclone_cluster', 'pyclone_tumour_content', 'pyclone_in_ref', 'pyclone_in_alt', 'pyclone_in_major_minor', 'wes_filter', 'copy_state', 'purity',
        'copy_aware_ccf', 'ccf', 'ccf_std', 'ccf_source', 'clonal_frozen', 'pyclone_below_0.8']


def fmt(x, n=4):
    if x is None: return 'NA'
    if isinstance(x, bool): return 'TRUE' if x else 'FALSE'
    if isinstance(x, float): return f'{x:.{n}f}'
    return str(x)


os.makedirs('out', exist_ok=True)
summ = []
for s, d in S.items():
    T = bed_targets(d['bed'])
    maf = {}
    for r in read_maf(d['maf']):
        maf.setdefault((r['Chromosome'], int(r['Start_Position']), r['Reference_Allele'], r['Tumor_Seq_Allele2']), r)
    pyc = read_pyclone(d['pyc'])
    rows = []
    for t in T:
        m = maf.get(maf_key(t))
        kind = d['kind'].get(t['idx'], 'cn')
        flt, rc, ac = vcf_counts(d, t)
        vcf_vaf = ac / (rc + ac) if ac is not None and rc + ac else None
        if flt != ['PASS']: kind = 'NA' if kind == 'cn' else kind
        cac = fallback_ccf(kind, vcf_vaf, d['p']) if flt == ['PASS'] else None
        tr = int(m['t_ref_count']) if m else None
        ta = int(m['t_alt_count']) if m else None
        vaf = ta / (tr + ta) if m and tr + ta else None
        pc = pyc.get(maf_key(t)) if pyc is not None else None
        if pc:
            ccf, sd, src = float(pc['cellular_prevalence']), float(pc['cellular_prevalence_std']), 'pyclone'
        elif cac is not None:
            ccf, sd, src = cac, None, 'copy_aware'
        else:
            ccf, sd, src = None, None, 'none'
        clonal = t['idx'] in d['clonal']
        rows.append(dict(target_id=t['target_id'], chrom=t['chrom'], pos=t['pos'], ref=t['ref'], alt=t['alt'], gene=t['gene'],
                         maf_matched=bool(m), maf_variant_type=m['Variant_Type'] if m else None, t_ref_count=tr, t_alt_count=ta,
                         vaf=vaf, vaf_x2=2 * vaf if vaf is not None else None,
                         pyclone_cp=float(pc['cellular_prevalence']) if pc else None,
                         pyclone_cp_std=float(pc['cellular_prevalence_std']) if pc else None,
                         pyclone_cluster=pc['cluster_id'] if pc else None,
                         pyclone_tumour_content=float(pc['_in']['tumour_content']) if pc and '_in' in pc else None,
                         pyclone_in_ref=pc['_in']['ref_counts'] if pc and '_in' in pc else None,
                         pyclone_in_alt=pc['_in']['alt_counts'] if pc and '_in' in pc else None,
                         pyclone_in_major_minor=f"{pc['_in']['major_cn']}/{pc['_in']['minor_cn']}" if pc and '_in' in pc else None,
                         wes_filter=';'.join(flt) if flt else 'absent', copy_state=kind, purity=d['p'],
                         copy_aware_ccf=cac, ccf=ccf, ccf_std=sd, ccf_source=src, clonal_frozen=clonal,
                         pyclone_below_0_8=(clonal and pc is not None and float(pc['cellular_prevalence']) < 0.8)))
    with open(f'out/{s}_wes.tsv', 'w') as fh:
        fh.write('\t'.join(COLS) + '\n')
        for r in rows:
            fh.write('\t'.join(fmt(r[c.replace('.', '_')]) for c in COLS) + '\n')
    # frozen clonal set must be reproduced by the recomputed copy-aware CCF
    rep = sorted(r['target_id'] for r in rows if r['copy_aware_ccf'] is not None and r['copy_aware_ccf'] >= 0.8)
    exp = sorted(f'T{i}' for i in d['clonal'])
    summ.append(dict(sample=s, maf_file=d['maf'], pyclone_file=d['pyc'] or 'none', n=len(rows),
                     maf_matched=sum(r['maf_matched'] for r in rows),
                     pyclone=sum(r['ccf_source'] == 'pyclone' for r in rows),
                     copy_aware=sum(r['ccf_source'] == 'copy_aware' for r in rows),
                     none=sum(r['ccf_source'] == 'none' for r in rows),
                     clonal=len(d['clonal']),
                     clonal_pyclone=sum(r['clonal_frozen'] and r['ccf_source'] == 'pyclone' for r in rows),
                     flagged=sum(r['pyclone_below_0_8'] for r in rows),
                     flagged_ids=','.join(r['target_id'] for r in rows if r['pyclone_below_0_8']) or '-',
                     unmatched_ids=','.join(r['target_id'] for r in rows if not r['maf_matched']) or '-',
                     clonal_reproduced=rep == exp))

with open('out/summary.txt', 'w') as fh:
    keys = list(summ[0].keys())
    fh.write('\t'.join(keys) + '\n')
    for r in summ: fh.write('\t'.join(str(r[k]) for k in keys) + '\n')
print(open('out/summary.txt').read())
for s in S: print('#####', s); print(open(f'out/{s}_wes.tsv').read())
