"""Ticket 105 (map 92): per-patient WES table for PALM07_E and PALM21_E.

Writes out/<S>_wes.tsv for the two patients only (the six ticket-95 tables are untouched) and out/summary105.txt.
Columns = the ticket-95 columns, plus purity/ploidy sources, copy calls, the propagated 95 % Clopper-Pearson CCF
interval and the ticket-104 tier and flags.

Purity ('purity' column) = the frozen q77/q87 rule: sort the VAFs of the copy-neutral autosomal PASS targets,
split at the largest gap, p = 2 x median of the upper cluster. Copy-neutral:
  PALM07_E: ASCAT 1/1 at the target;
  PALM21_E: no diploid segment at any target (DRAGEN ploidy 2.97), so the rule uses targets at DRAGEN CN 3 (= rounded
            ploidy) without LOH. This is recorded in 'purity_rule' and is descriptive only: the patient is tiered
            'unresolved: non-diploid' and gets no copy-aware CCF (mutation multiplicity unknown, no ASCAT).
"""
import csv, os, statistics as st
import pysam
from scipy.stats import beta

P = '/hpcnfs/scratch/P_DIMA_PALM/wes'
B = '/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/nanogen_results/bed_files'
BIO7 = f'{P}/231004_palm/annotations/variant_biomarkers/240322/biomarkers/BADAMI_BM'
S = {
 'PALM07_E': dict(bed=f'{B}/PALM07_E.bed', vcf=f'{P}/231004_palm/BADAMI_BM/BADAMI_BM.hard-filtered.vcf.gz',
                  cnv=f'{P}/231004_palm/BADAMI_BM/BADAMI_BM.cnv.vcf.gz', tum='BADAMI_BM',
                  maf=f'{BIO7}/BADAMI_BM.maf', pyc=f'{BIO7}/BADAMI_BM.pyclone.output.tsv',
                  ascat=f'{BIO7}/ASCAT/tumor_vs_normal.cnvs.txt', ascat_pp=f'{BIO7}/ASCAT/tumor_vs_normal.purityploidy.txt',
                  diploid=True),
 'PALM21_E': dict(bed=f'{B}/PALM21_E.bed', vcf=f'{P}/251124_palm_dragen4.4.4/PALM04EP2U-1TAD104/PALM04EP2U-1TAD104.hard-filtered.vcf.gz',
                  cnv=f'{P}/251124_palm_dragen4.4.4/PALM04EP2U-1TAD104/PALM04EP2U-1TAD104.cnv.vcf.gz', tum='PALM04EP2U-1TAD104',
                  maf=f'{P}/251124_palm_dragen4.4.4/annotations/variant_annotations/251125/annotation/somatic/PALM04EP2U-1TAD104/PALM04EP2U-1TAD104.maf',
                  pyc=None, ascat=None, ascat_pp=None, diploid=False),
}


def bed_targets(bed):
    out = []
    for i, l in enumerate(open(bed)):
        f = l.rstrip('\r\n').split('\t')
        out.append(dict(target_id=f'T{i+1}', idx=i + 1, chrom=f[0], pos=int(f[1]), ref=f[3], alt=f[4], gene=f[5] if len(f) > 5 else ''))
    return out


def maf_key(t):
    a = t['alt']
    if a.startswith('+'): return (t['chrom'], t['pos'], '-', a[1:])
    if a.startswith('-'): return (t['chrom'], t['pos'], a[1:], '-')
    return (t['chrom'], t['pos'], t['ref'], a)


def vcf_key(t):
    a = t['alt']
    if a.startswith('+'): return (t['pos'], t['ref'], t['ref'] + a[1:])
    if a.startswith('-'): return None
    return (t['pos'], t['ref'], a)


def _hit(k, t, pos, ref, alt):
    if k is not None: return (pos, ref, alt) == k
    return pos == t['pos'] - 1 and ref[1:] == t['alt'][1:] and alt == ref[0]


def read_maf(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path) if not l.startswith('#')]
    h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:]]


def read_pyclone(path):
    if not path or not os.path.exists(path): return None
    out = {}
    for r in csv.DictReader(open(path), delimiter='\t'):
        loc, ref, alt = r['mutation_id'].split('.')[:3]
        c, rng = loc.split(':')
        out[(c, int(rng.split('-')[0]), ref, alt)] = r
    inp = os.path.join(os.path.dirname(path), 'pyclone', os.path.basename(path).replace('.output.tsv', '.tsv'))
    if os.path.exists(inp):
        for r in csv.DictReader(open(inp), delimiter='\t'):
            loc, ref, alt = r['mutation_id'].split('.')[:3]
            c, rng = loc.split(':')
            k = (c, int(rng.split('-')[0]), ref, alt)
            if k in out: out[k]['_in'] = r
    return out


def vcf_counts(d, t):
    k = vcf_key(t)
    v = pysam.VariantFile(d['vcf'])
    for r in v.fetch(t['chrom'], max(0, t['pos'] - 2), t['pos'] + 1):
        if _hit(k, t, r.pos, r.ref, r.alts[0]):
            ad = r.samples[d['tum']]['AD']
            return list(r.filter), ad[0], ad[1]
    return None, None, None


def dragen_hdr(path):
    h = {}
    for l in str(pysam.VariantFile(path).header).splitlines():
        if l.startswith('##EstimatedTumorPurity='): h['purity'] = float(l.split('=')[1])
        if l.startswith('##OverallPloidy='): h['ploidy'] = float(l.split('=')[1])
    return h


def dragen_cn(path, t):
    v = pysam.VariantFile(path)
    for r in v.fetch(t['chrom'], t['pos'] - 1, t['pos']):
        sm = r.samples[list(r.samples)[0]]
        return sm.get('CN'), sm.get('MCN'), ';'.join(r.filter), r.alts[0]
    return None, None, None, None


def ascat_seg(path, t):
    if not path: return None
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'chr': continue
        if f[0] == t['chrom'].replace('chr', '') and int(f[1]) <= t['pos'] <= int(f[2]): return (int(f[3]), int(f[4]))
    return None


def frozen_purity(vafs):
    v = sorted(vafs)
    if len(v) < 2: return None, ''
    g, i = max((v[j + 1] - v[j], j) for j in range(len(v) - 1))
    top = v[i + 1:]
    return 2 * st.median(top), f'n={len(v)}, largest gap {g:.3f} above {v[i]:.3f}, top n={len(top)} median {st.median(top):.4f}'


def cp(x, n):
    lo = 0.0 if x == 0 else beta.ppf(0.025, x, n - x + 1)
    hi = 1.0 if x == n else beta.ppf(0.975, x + 1, n - x)
    return lo, hi


COLS = ['target_id', 'chrom', 'pos', 'ref', 'alt', 'gene', 'maf_matched', 'maf_variant_type', 't_ref_count', 't_alt_count',
        'vaf', 'vaf_x2', 'pyclone_cp', 'pyclone_cp_std', 'pyclone_cluster', 'pyclone_tumour_content', 'pyclone_in_ref', 'pyclone_in_alt', 'pyclone_in_major_minor', 'wes_filter', 'copy_state', 'purity',
        'copy_aware_ccf', 'ccf', 'ccf_std', 'ccf_source', 'clonal_frozen', 'pyclone_below_0.8',
        # ticket 105 additions
        'purity_rule', 'purity_ascat', 'ploidy_ascat', 'purity_dragen', 'ploidy_dragen', 'ascat_major_minor', 'dragen_cn', 'dragen_mcn', 'dragen_cnv_filter',
        'ccf_lo', 'ccf_hi', 'tier', 'tier_reason', 'flag_borderline', 'flag_ccf_gt1', 'flag_vaf_gt_purity']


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
    dh = dragen_hdr(d['cnv'])
    a_pur = a_plo = None
    if d['ascat_pp']:
        L = open(d['ascat_pp']).read().split('\n')[1].split('\t'); a_pur, a_plo = float(L[0]), float(L[1])
    rows = []
    for t in T:
        m = maf.get(maf_key(t))
        flt, rc, ac = vcf_counts(d, t)
        tr = int(m['t_ref_count']) if m else None
        ta = int(m['t_alt_count']) if m else None
        vaf = ta / (tr + ta) if m and tr + ta else None
        vcf_vaf = ac / (rc + ac) if ac is not None and rc + ac else None
        seg = ascat_seg(d['ascat'], t)
        cn, mcn, cflt, calt = dragen_cn(d['cnv'], t)
        pc = pyc.get(maf_key(t)) if pyc is not None else None
        rows.append(dict(t=t, m=m, flt=flt, tr=tr, ta=ta, vaf=vaf, vcf_vaf=vcf_vaf, seg=seg, cn=cn, mcn=mcn, cflt=cflt, pc=pc))
    # copy state per target
    for r in rows:
        if r['flt'] != ['PASS'] or r['t']['chrom'] in ('chrX', 'chrY'): r['kind'] = 'NA'
        elif d['diploid']:
            r['kind'] = 'cn' if r['seg'] == (1, 1) else (f"ascat_{r['seg'][0]}/{r['seg'][1]}" if r['seg'] else 'no_ascat_segment')
        else:
            r['kind'] = f"nondiploid_dragen_CN{r['cn']}" + ('_LOH' if r['mcn'] == 0 else '')
    if d['diploid']:
        pool = [r['vcf_vaf'] for r in rows if r['kind'] == 'cn']
        pool_txt = 'ASCAT 1/1 PASS autosomal'
    else:
        rp = round(dh['ploidy'])
        pool = [r['vcf_vaf'] for r in rows if r['kind'] != 'NA' and r['cn'] == rp and r['mcn'] != 0]
        pool_txt = f'DRAGEN CN {rp} (= rounded ploidy) non-LOH PASS autosomal; descriptive only'
    p, ptxt = frozen_purity(pool)
    for r in rows:
        t, m, pc = r['t'], r['m'], r['pc']
        cac = 2 * r['vcf_vaf'] / p if (d['diploid'] and r['kind'] == 'cn' and p) else None
        lo = hi = None
        if cac is not None and r['vaf']:
            k = cac / r['vaf']; a, b = cp(r['ta'], r['ta'] + r['tr']); lo, hi = a * k, b * k
        if not d['diploid']:
            tier, why = 'untiered', f"unresolved: non-diploid (DRAGEN ploidy {dh['ploidy']:.2f}, no ASCAT)"
        elif cac is None:
            tier, why = 'untiered', ('no WES call' if r['kind'] == 'NA' else f"copy state {r['kind']} not handled")
        elif cac >= 0.8: tier, why = 'trunk', 'copy-aware CCF >= 0.8'
        else: tier, why = 'subclonal', 'copy-aware CCF < 0.8'
        if pc: ccf, sd, src = float(pc['cellular_prevalence']), float(pc['cellular_prevalence_std']), 'pyclone'
        elif cac is not None: ccf, sd, src = cac, None, 'copy_aware'
        else: ccf, sd, src = None, None, 'none'
        r['out'] = dict(target_id=t['target_id'], chrom=t['chrom'], pos=t['pos'], ref=t['ref'], alt=t['alt'], gene=t['gene'],
            maf_matched=bool(m), maf_variant_type=m['Variant_Type'] if m else None, t_ref_count=r['tr'], t_alt_count=r['ta'],
            vaf=r['vaf'], vaf_x2=2 * r['vaf'] if r['vaf'] is not None else None,
            pyclone_cp=float(pc['cellular_prevalence']) if pc else None,
            pyclone_cp_std=float(pc['cellular_prevalence_std']) if pc else None,
            pyclone_cluster=pc['cluster_id'] if pc else None,
            pyclone_tumour_content=float(pc['_in']['tumour_content']) if pc and '_in' in pc else None,
            pyclone_in_ref=pc['_in']['ref_counts'] if pc and '_in' in pc else None,
            pyclone_in_alt=pc['_in']['alt_counts'] if pc and '_in' in pc else None,
            pyclone_in_major_minor=f"{pc['_in']['major_cn']}/{pc['_in']['minor_cn']}" if pc and '_in' in pc else None,
            wes_filter=';'.join(r['flt']) if r['flt'] else 'absent', copy_state=r['kind'], purity=p,
            copy_aware_ccf=cac, ccf=ccf, ccf_std=sd, ccf_source=src, clonal_frozen=False, pyclone_below_0_8=False,
            purity_rule=f'frozen 2x median-VAF rule on {pool_txt}: {ptxt}', purity_ascat=a_pur, ploidy_ascat=a_plo,
            purity_dragen=dh.get('purity'), ploidy_dragen=dh.get('ploidy'),
            ascat_major_minor=f"{r['seg'][0]}/{r['seg'][1]}" if r['seg'] else None, dragen_cn=r['cn'], dragen_mcn=r['mcn'], dragen_cnv_filter=r['cflt'],
            ccf_lo=lo, ccf_hi=hi, tier=tier, tier_reason=why,
            flag_borderline=bool(lo is not None and lo <= 0.8 <= hi), flag_ccf_gt1=bool(lo is not None and lo > 1),
            flag_vaf_gt_purity=(r['vaf'] is not None and p is not None and r['vaf'] > p))
    with open(f'out/{s}_wes.tsv', 'w') as fh:
        fh.write('\t'.join(COLS) + '\n')
        for r in rows: fh.write('\t'.join(fmt(r['out'][c.replace('.', '_')]) for c in COLS) + '\n')
    O = [r['out'] for r in rows]
    summ.append(dict(sample=s, n=len(O), maf_matched=sum(o['maf_matched'] for o in O), pass_somatic=sum(o['wes_filter'] == 'PASS' for o in O),
        maf_eq_vcf=all(r['ta'] == (vcf_counts(d, r['t'])[2]) for r in rows),
        purity_frozen_rule=fmt(p, 3), purity_pool_n=len(pool), purity_ascat=fmt(a_pur, 3), ploidy_ascat=fmt(a_plo, 3),
        purity_dragen=fmt(dh.get('purity'), 3), ploidy_dragen=fmt(dh.get('ploidy'), 3),
        trunk=','.join(o['target_id'] for o in O if o['tier'] == 'trunk') or '-',
        subclonal=','.join(o['target_id'] for o in O if o['tier'] == 'subclonal') or '-',
        untiered=','.join(o['target_id'] for o in O if o['tier'] == 'untiered') or '-',
        borderline=','.join(o['target_id'] for o in O if o['flag_borderline']) or '-',
        ccf_gt1=','.join(o['target_id'] for o in O if o['flag_ccf_gt1']) or '-',
        vaf_gt_purity=','.join(o['target_id'] for o in O if o['flag_vaf_gt_purity']) or '-',
        copy_states=','.join(sorted(set(o['copy_state'] for o in O)))))

with open('out/summary105.txt', 'w') as fh:
    keys = list(summ[0].keys())
    fh.write('\t'.join(keys) + '\n')
    for r in summ: fh.write('\t'.join(str(r[k]) for k in keys) + '\n')
print(open('out/summary105.txt').read())
for s in S:
    print('#####', s)
    for l in open(f'out/{s}_wes.tsv'):
        f = l.rstrip('\n').split('\t'); print('\t'.join(f[:1] + f[6:12] + f[19:28] + f[31:]))
