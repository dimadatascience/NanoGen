import gzip
d='/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/wes/zhan_analysis/240513_palm/PALM_14_E'
bed='/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/zhan_analysis/panel2026/PALM14E/target.bed'
T=[l.rstrip().split('\t') for l in open(bed)]
pos={}
for i,f in enumerate(T): pos.setdefault(f[0],[]).append((int(f[1]),i+1,f))
for i,f in enumerate(T): print(f'T{i+1}','\t'.join(f))
samples=None
for l in gzip.open(f'{d}/PALM_14_E.hard-filtered.vcf.gz','rt'):
    if l.startswith('##'): continue
    x=l.rstrip().split('\t')
    if l.startswith('#'): samples=x[9:]; print('samples',samples); continue
    if x[0] in pos:
        p=int(x[1])
        for q,t,f in pos[x[0]]:
            if abs(p-q)<=10:
                fmt=x[8].split(':')
                print(f'T{t}',x[1],x[3],x[4],x[6],{s:dict(zip(fmt,v.split(':'))) for s,v in zip(samples,x[9:])})
m='/hpcnfs/scratch/P_DIMA_SCMSEQ/softwares/phenotype_genotype/data/PALM_14_E.maf'
L=open(m).read().splitlines(); h=L[0].split('\t') if not L[0].startswith('#') else None
L=[l for l in L if not l.startswith('#')]; h=L[0].split('\t'); print('MAF cols',h[:12], [c for c in h if 'vaf' in c.lower() or 'af'==c.lower() or 'count' in c.lower()][:10])
ci=h.index('Chromosome'); si=h.index('Start_Position')
for l in L[1:]:
    x=l.split('\t')
    for q,t,f in pos.get(x[ci],[]):
        if abs(int(x[si])-q)<=10: print('MAF',f'T{t}',{h[k]:x[k] for k in range(len(h)) if any(s in h[k].lower() for s in ('vaf','t_alt','t_ref','t_depth','variant_type','hugo'))})
