# 02: Target annotation: clonal sets, WES CCF, target classes

These stages annotate each target T with three things:
- whether it is **clonal** (used by C1, C2, C3, C7, D1–D5);
- its **WES cancer cell fraction**, which is C7's reference;
- its **target class**, lymphoid-plausible (LP) or myeloid-restricted (MR), used by U3, C6, C10, C11 and C12.

| Folder | Ticket | What it made | HPC folder |
|---|---|---|---|
| [`q77_clonal/`](q77_clonal/) | 77 | Clonal sets for PALM08E, PALM11E, PALM14E from bulk WES (CCF = 2·VAF/p, clonal iff ≥ 0.8) | `/beegfs/scratch/ieo6129/scmseq/q77_clonal/` |
| [`q87_clonal/`](q87_clonal/) | 87 | Clonal sets for AML4, AML5, sAML1, with copy-aware CCF | `/beegfs/scratch/ieo6129/scmseq/q87_clonal/` |
| [`q95_wes/`](q95_wes/) | 95, 105 | Per-patient WES table: counts, VAF, PyClone, `copy_aware_ccf`, `clonal_frozen`, CCF CI | `/beegfs/scratch/ieo6129/scmseq/q95_wes/` |
| [`q116_classkey/`](q116_classkey/) | 116 | Target-class key (catalogue `qc-catalogue.md` @ f10195c §1) | `/beegfs/scratch/ieo6129/scmseq/q116_classkey/` |

**Outputs read by the QC stages.** These hold gene names, so they stay on HPC only.
- `/beegfs/scratch/ieo6129/scmseq/q95_wes/out/<S>_wes.tsv`: `copy_aware_ccf`, `ccf_source`, `clonal_frozen`.
- `/beegfs/scratch/ieo6129/scmseq/q116_classkey/target_class_key.tsv`: sha256 `1f55a033030afcc3641c108db88297f890a86dadc411212c46348b328bc934bf`. Every QC stage asserts this hash.
- The frozen clonal sets live in `q89_score/code/common89.py` (`CLONAL`).

## Rules

- **Clonal:** PASS somatic and CCF ≥ 0.8, with p = 2 × the median VAF of the top cluster of copy-neutral autosomal targets.
  - The CCF is copy-aware where the copy number is known.
  - PALM07E and PALM21E have no frozen clonal set.
- **LP class:** a target is LP if its gene is in a fixed CH epigenetic-regulator list (3 genes, fixed before any pool target list was read), or its `copy_aware_ccf` ≥ 0.9, or there is documented clinical CH (none was found). Every other target is MR.
- **Variant class:** indel if the BED alt is `+seq`/`-seq`, or if ref and alt differ in length.

## How to run

```bash
cd /beegfs/scratch/ieo6129/scmseq/q95_wes && sbatch build_wes.sbatch      # 6 patients (ticket 95)
sbatch build_wes105.sbatch                                                 # PALM07E, PALM21E (ticket 105)
cd ../q116_classkey && sbatch build_key.sbatch                             # -> target_class_key.tsv, summary.txt
```

All three run in the nanogen image (see `../../ENV.md`), and each takes under 1 minute.

The WES sources, per patient, are listed in the docstrings of `build_wes.py` and `build_wes105.py`:
- the DRAGEN MAFs/VCFs under `/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/wes/zhan_analysis/`;
- the AML samples under `/hpcnfs/scratch/DIMA/zhan/dragen/231006_aml_caprioli/`.
