import pysam, glob, os, sys, csv, gzip
W='/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/wes/zhan_analysis'
O='/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/nanogen_results/bed_files'
Z='/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/zhan_analysis'
S={'PALM08_E':(f'{W}/240126_palm/PALM_08_E',f'{Z}/panel2025/nested/PALM08E/target.bed'),
   'PALM11_E':(f'{W}/240513_palm/PALM_11_E',f'{O}/PALM11_E.bed'),
   'PALM14_E':(f'{W}/240513_palm/PALM_14_E',f'{Z}/panel2026/PALM14E/target.bed')}
for s,(d,bed) in S.items():
    print('#####',s)
    vcf=glob.glob(f'{d}/*.hard-filtered.vcf.gz'); print('vcf',vcf)
    for f in ['ploidy_estimation_metrics.csv','cnv.purity.coverage.models.tsv']:
        p=glob.glob(f'{d}/*{f}')
        if p:
            print('--',f); 
            with open(p[0]) as fh: print(''.join(fh.readlines()[:12]))
    seg=glob.glob(f'{d}/*.seg'); segs=[]
    if seg:
        with open(seg[0]) as fh:
            hdr=fh.readline().rstrip().split('\t'); print('seg header',hdr)
            for l in fh: segs.append(l.rstrip().split('\t'))
    v=pysam.VariantFile(vcf[0]); print('samples',list(v.header.samples))
    cn=glob.glob(f'{d}/*.cnv.vcf.gz'); cv=pysam.VariantFile(cn[0]) if cn else None
    for i,l in enumerate(open(bed)):
        f=l.rstrip().split('\t'); c,st,en=f[0],int(f[1]),int(f[2])
        print(f'T{i+1}', '\t'.join(f))
        hit=False
        for r in v.fetch(c,max(0,st-10),en+10):
            hit=True
            fm={smp:{k:r.samples[smp].get(k) for k in ('AF','AD','DP','GT')} for smp in r.samples}
            print('   VCF',r.pos,r.ref,r.alts,list(r.filter),fm)
        if not hit: print('   VCF none')
        if cv:
            for r in cv.fetch(c,st,en+1):
                print('   CNV',r.pos,r.stop,r.alts,list(r.filter),{smp:dict(r.samples[smp].items()) for smp in r.samples})
