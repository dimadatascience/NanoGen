import sys; sys.argv=["x"]
sys.path.insert(0, "/beegfs/scratch/ieo6129/scmseq/q112_umiqc/code")
import numpy as np, umiqc112 as Q
D = Q.Data("PALM08_E", "PALM08_E_mock150")
U = Q.Units(D, "v2")
negc = D.cells.values == "neg"
mr = np.array([D.cls[t] == "MR" for t in D.targets])
n = U.sr + U.sa + U.so
print("neg clusters", negc[U.ci].sum(), "MR clusters", mr[U.ti].sum(), "neg&MR", (negc[U.ci] & mr[U.ti]).sum())
print("n>=3", (n >= 3).sum(), "usable>=3", (U.usable >= 3).sum(), "tol n>=3", ((U.tr+U.ta+U.to) >= 3).sum())
x = negc[U.ci] & mr[U.ti]
print("neg&MR n dist", np.bincount(n[x].astype(int))[:10], "usable", np.bincount(U.usable[x].astype(int))[:10])
d = D.d
print(d.loc[d.v2_in & (d.compartment=="negative-control"), ["T","usable","allele_tol","allele_strict","bq_site","in_pileup"]].value_counts().head(20))
