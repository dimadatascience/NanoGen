# 07: Call-layer QC: how MUT / WT / NA calls change v1 → v3 → v3-ub; k_min

This stage runs the frozen catalogue `docs/research/qc-catalogue.md` @ `f10195c` (amendment `70a71bd`), for checks C1–C12 and the k_min inputs D1–D5. The summary is `docs/research/call-qc.md` @ `550414a` on `research/113-call-qc`.

| Folder | Ticket | What it does | HPC folder |
|---|---|---|---|
| [`q113_callqc/`](q113_callqc/) | 113 | C1–C12 per patient (`callqc113.py`), collected by `collect113.py`, plus the sealed k_min tables D1–D5 | `/beegfs/scratch/ieo6129/scmseq/q113_callqc/` |
| [`q114_kmin/`](q114_kmin/) | 114 | Applies the pre-registered k_min rule to the sealed tables. Result: k_min = 3 | `/beegfs/scratch/ieo6129/scmseq/q114_kmin/` |
| [`q158_survivors/`](q158_survivors/) | 158 | Het-exclusion survivor count: how many WT calls made by “p ≥ 0.9” with m ≥ 1 pass the v4 test | `/beegfs/scratch/ieo6129/scmseq/q149_report/kmin_survivors/` |

## Inputs

- **v1:** `q109_v1canon/runs/main_<S>/results/<S>/<S>.csv`, plus `main_PALM14_E_rep2` for δ_noise.
- **v3:** `q79_full/runs/v3_<S>/`, read through `common89.load` (QC cells; tumour = Leukemic, negative = T/B/NK list, ambiguous = Ambiguous).
- **v3-ub:** `q94_v3ub/out/<S>_v3ub.csv`, re-called with `call(P_null_ub)` and asserted equal.
- **Annotation:** clonal sets from `common89.CLONAL`, the class key from q116, WES from q95.

## How to run

```bash
cd /beegfs/scratch/ieo6129/scmseq/q113_callqc
sbatch --mem=4G --time=0:20:00 -J q113_prep code/run113.sbatch prep out/full           # pooled MR negative MUT rate (epool.json)
sbatch --mem=6G --time=2:00:00 --array=0-7 -J q113_full code/run113.sbatch one out/full 1000
sbatch code/collect113.sbatch out/full   # out/full/collect/{alarms,flags,noise_floor,c7_table,metrics_all,c1_matrix_all,kmin_*}.tsv

cd /beegfs/scratch/ieo6129/scmseq/q114_kmin && sbatch code/kmin114.sbatch                # out/kmin114_decision.md
cd /beegfs/scratch/ieo6129/scmseq/q149_report/kmin_survivors && sbatch --mem=6G --time=0:15:00 code/run158.sbatch all out/full
```

Everything runs in the nanogen image, on `short`: under 1 min and 1 GB per patient for q113, seconds for q114 and q158.

## Results (headline)

- **C1 tumour MUT→WT, v1→v3:** over the limit in 4/5 patients.
- **C1 selectivity, v1→v3:** over the limit in 3/5.
- **v3→v3-ub:** no headline check over the limit (0 everywhere).
- **C2:** 0/4. **C7:** 0/3, with little power.
- **k_min:** 3, for SNVs and indels.
- **Het-exclusion survivors:**
  - tumour SNV: 0/148 (v3) and 0/171 (v3-ub);
  - tumour indel at a_ref 0.102: 0/1 and 0/7;
  - tumour indel at a_ref 0.347: 0/1 and 5/7.
