# 06: UMI-layer QC: does grouping put reads into molecules correctly? (v1 vs v2)

This stage runs the frozen catalogue `docs/research/qc-catalogue.md` @ `f10195c` §1–2 (amendment `70a71bd`) on the read-level dump from `05-read-dump`. The summary is `docs/research/umi-qc.md` @ `20d0f27` on `research/112-umi-qc`.

| Folder | Ticket | What it does | HPC folder |
|---|---|---|---|
| [`q108_anchor/`](q108_anchor/) | 108 | Short-read anchor feasibility: long-read UB against 10x short-read UMIs of the same cell × gene (`lr_dump.py` in the acox1 image, `anchor.py` in the scanpy image) | `/beegfs/scratch/ieo6129/scmseq/q108_anchor/` |
| [`q112_umiqc/`](q112_umiqc/) | 112 | The UMI checks U1–U9 and C6 (`umiqc112.py`), collected by `collect112.py`; `sr_export.py` writes the short-read UMIs per QC cell × target for U2 | `/beegfs/scratch/ieo6129/scmseq/q112_umiqc/` |
| [`q157_u3ref/`](q157_u3ref/) | 157 | Per-target U3 reference arm (leave-one-out over MR targets), for report (A) | `/beegfs/scratch/ieo6129/scmseq/q149_report/u3_ref/` |

**Short-read inputs.** These are the Cell Ranger `molecule_info.h5` files listed in [`q108_anchor/sheet.tsv`](q108_anchor/sheet.tsv), under `/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/scrnaseq/`. PALM07E uses library 2. The PALM patients are the only ones with short reads, so U2 covers 5 patients.

## The checks (the catalogue has the exact definitions and limits)

- **U1 over-split:** the share of UMIs whose nearest UMI in the same cell × target is 1–2 edits away, minus a size-matched cross-cell null (200 draws). The limit is 0.02.
- **U2 short-read anchor:** over-split is the share of short-read UMIs hit by ≥ 2 v2 clusters (limit 0.10). Over-merge is the share of v2 clusters holding ≥ 2 short-read molecules, minus v1 (limit 0.02).
- **U3 allele purity:** within-cluster REF/ALT mixing, against the negative-control × MR reference.
- **U4–U9 and C6:** see the catalogue. U6 (cluster diameter) is computed but left out of report (A).

## How to run

```bash
cd /beegfs/scratch/ieo6129/scmseq/q112_umiqc
sbatch code/sr_export.sbatch                                         # out/sr/<S>.tsv.gz (scanpy image)
sbatch -c 8 --mem=22G -t 6:00:00 code/run112.sbatch out/full <S> 1000 # one job per patient; PALM14_E adds --noise PALM14_E_h1
sbatch code/collect112.sbatch out/full                               # out/full/collect/{alarms,flags,noise_floor,metrics_all}.tsv, checks.json

cd /beegfs/scratch/ieo6129/scmseq/q149_report/u3_ref
sbatch -c 4 --mem=12G -t 1:00:00 code/run157.sbatch out/full <S> 1000 # S = PALM07_E, PALM21_E
```

`run112.sbatch` uses the acox1 image with `PYTHONPATH=q112 pylib (rapidfuzz 3.14.5):q110 pylib (pyarrow)` and `LD_LIBRARY_PATH=/mambaforge/lib`.

Resources: PALM08E 2 h 51 min and 13.3 GB; the others ≤ 1 h 46 min. The U1/U6 null draws run serially, so parallelise them for any re-run.

## Checks inside the run

- The v2 class re-derived equals the dump.
- `cluster_fast` equals `umi_grouping.cluster_umis` in 1,500 / 1,500 cases.
- The v1 consensus re-run equals the dump's v1 class.
- The class-key sha256 is asserted.
