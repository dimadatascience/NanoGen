import pandas as pd, sys
K=["cell","T","qname_hash","flag","ref_start"]
A=pd.read_parquet(sys.argv[1], columns=K+["v1_unit_n","v1_unit","bx","ub"]); B=pd.read_parquet(sys.argv[2], columns=K+["v1_unit_n","v1_unit","bx"])
print("dup keys A", A.duplicated(K).sum(), "B", B.duplicated(K).sum())
print(A.dtypes.to_dict())
j=A.drop_duplicates(K).merge(B.drop_duplicates(K),on=K,suffixes=("_a","_b"))
print("rows", len(j), "unit_n differ", (j.v1_unit_n_a!=j.v1_unit_n_b).sum(), "bx differ", (j.bx_a.fillna("")!=j.bx_b.fillna("")).sum())
print("v1_unit_n quantiles", A.v1_unit_n.quantile([.5,.9,.99]).to_dict())
print("bx==ub share among v1 rows", (A.bx==A.ub).mean())
