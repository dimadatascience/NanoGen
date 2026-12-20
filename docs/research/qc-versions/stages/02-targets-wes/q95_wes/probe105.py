"""Ticket 105 probe: per-target WES evidence for PALM07_E and PALM21_E (stdout -> logs, patient data on HPC only)."""
import gzip, glob, os
import pysam

P = '/hpcnfs/scratch/P_DIMA_PALM/wes'
B = '/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/nanogen_results/bed_files'
S = {
 'PALM07_E': dict(bed=f'{B}/PALM07_E.bed', d=f'{P}/231004_palm/BADAMI_BM', tum='BADAMI_BM',
                  maf=f'{P}/231004_palm/annotations/variant_biomarkers/240322/biomarkers/BADAMI_BM/BADAMI_BM.maf',
                  ascat=f'{P}/231004_palm/annotations/variant_biomarkers/240322/biomarkers/BADAMI_BM/ASCAT/tumor_vs_normal.cnvs.txt'),
 'PALM21_E': dict(bed=f'{B}/PALM21_E.bed', d=f'{P}/251124_palm_dragen4.4.4/PALM04EP2U-1TAD104', tum='PALM04EP2U-1TAD104',
                  maf=f'{P}/251124_palm_dragen4.4.4/annotations/variant_annotations/251125/annotation/somatic/PALM04EP2U-1TAD104/PALM04EP2U-1TAD104.maf',
                  ascat=None),
}
for s, x in S.items():
    print('#####', s)
    for f in ['ploidy_estimation_metrics.csv', 'cnv.purity.coverage.models.tsv', 'cnv_metrics.csv']:
        for p in glob.glob(f"{x['d']}/*{f}"):
            print('--', os.path.basename(p)); print(''.join(open(p).readlines()[:15]))
    v = pysam.VariantFile(glob.glob(f"{x['d']}/*.hard-filtered.vcf.gz")[0]); print('vcf samples', list(v.header.samples))
    cv = pysam.VariantFile(glob.glob(f"{x['d']}/*.cnv.vcf.gz")[0])
    for l in str(cv.header).splitlines():
        if 'Purity' in l or 'Ploidy' in l or 'ploidy' in l or 'purity' in l: print('cnvhdr', l)
    rows = [l.rstrip('\n').split('\t') for l in open(x['maf']) if not l.startswith('#')]
    h = rows[0]; maf = [dict(zip(h, r)) for r in rows[1:]]
    print('maf n', len(maf), 'chrom style', maf[0]['Chromosome'])
    asc = []
    if x['ascat']:
        L = [l.rstrip('\n').split('\t') for l in open(x['ascat'])]
        print('ascat header', L[0], L[1:3]); asc = L[1:]
        print('ascat non-1/1 segments:', sum(1 for r in asc if (r[-2], r[-1]) != ('1', '1')), 'of', len(asc))
    for i, l in enumerate(open(x['bed'])):
        f = l.rstrip('\r\n').split('\t'); c, pos = f[0], int(f[1])
        print(f'T{i+1}', f[0], f[1], f[3], f[4])
        for r in v.fetch(c, max(0, pos - 6), pos + 5):
            sm = r.samples[x['tum']]
            print('   VCF', r.pos, r.ref, r.alts, list(r.filter), 'AD', sm.get('AD'), 'AF', sm.get('AF'))
        for m in maf:
            if m['Chromosome'] in (c, c.replace('chr', '')) and abs(int(m['Start_Position']) - pos) <= 5:
                print('   MAF', m['Start_Position'], m['Reference_Allele'], m['Tumor_Seq_Allele2'], m['Variant_Type'],
                      'ref', m['t_ref_count'], 'alt', m['t_alt_count'], 'FILTER', m.get('FILTER', '?'))
        for r in cv.fetch(c, pos - 1, pos + 1):
            sm = r.samples[list(r.samples)[0]]
            print('   DRAGEN_CNV', r.pos, r.stop, r.alts, list(r.filter), {k: sm.get(k) for k in ('CN', 'MCN', 'SM', 'CNF') if k in sm})
        for r in asc:
            if r[1] in (c, c.replace('chr', '')) and int(r[2]) <= pos <= int(r[3]):
                print('   ASCAT', r)
