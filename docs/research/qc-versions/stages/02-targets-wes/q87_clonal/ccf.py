import math, statistics as st
def wil(k,n,z=1.96):
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return c-h,c+h
# (target, ref AD, alt AD, kind) kind: cn=copy-neutral autosomal, X=chrX male/hemi, L1=clonal CN1 loss, hi=VAF>p/2 no CNV call, NA=not PASS/absent
D={'AML4':[('T1',11,23,'X'),('T2',114,76,'cn'),('T3',96,49,'cn'),('T4',66,32,'cn'),('T5',75,21,'cn'),('T6',6,23,'X'),('T7',32,20,'cn'),('T8',98,77,'cn'),('T9',36,21,'cn'),('T10',23,17,'cn'),('T11',39,9,'cn')],
'AML5':[('T1',10,38,'hi'),('T2',24,19,'cn'),('T3',70,56,'cn'),('T4',18,16,'L1'),('T5',17,12,'cn'),('T6',8,26,'L1'),('T7',30,29,'cn'),('T8',35,17,'cn'),('T9',22,14,'cn'),('T10',27,21,'cn'),('T11',36,18,'cn'),('T12',12,11,'cn'),('T13',0,0,'NA'),('T14',32,13,'NA'),('T15',0,0,'NA'),('T16',37,7,'X')],
'sAML1':[('T1',97,20,'cn'),('T2',157,92,'cn'),('T3',104,57,'cn'),('T4',223,133,'cn'),('T5',169,85,'cn'),('T6',474,110,'cn'),('T7',129,64,'cn'),('T8',212,46,'cn'),('T9',251,145,'cn'),('T10',243,116,'cn'),('T11',69,154,'hi'),('T12',126,49,'cn'),('T13',118,59,'cn'),('T14',179,84,'cn'),('T15',367,69,'cn'),('T16',102,13,'cn')]}
for s,L in D.items():
    v=sorted((a/(r+a),t) for t,r,a,k in L if k=='cn')
    gaps=[(v[i+1][0]-v[i][0],i) for i in range(len(v)-1)]; g,i=max(gaps)
    top=[x for x,_ in v[i+1:]]; p=2*st.median(top)
    print(f'## {s}: cn VAFs {[round(x,2) for x,_ in v]}; largest gap {g:.2f} above {v[i][0]:.2f}; top n={len(top)} median {st.median(top):.3f} -> p={p:.2f}')
    for t,r,a,k in L:
        if k=='NA': print(f'  {t} NA (not PASS somatic / absent)'); continue
        n=r+a; f=a/n; lo,hi=wil(a,n); lit=2*f/p
        if k=='X': cn=f/p; clo,chi=lo/p,hi/p
        elif k=='L1': cn=f*(p+2*(1-p))/p; clo,chi=lo*(p+2*(1-p))/p,hi*(p+2*(1-p))/p
        else: cn=lit; clo,chi=2*lo/p,2*hi/p
        tag='CLONAL' if cn>=0.8 else 'sub'
        print(f'  {t} {k:2} DP{n:4} VAF {f:.2f} [{lo:.2f},{hi:.2f}]  literal 2VAF/p {lit:.2f}  CN-aware {cn:.2f} [{clo:.2f},{chi:.2f}]  {tag}{"  <-- rules differ" if (lit>=0.8)!=(cn>=0.8) else ""}')
