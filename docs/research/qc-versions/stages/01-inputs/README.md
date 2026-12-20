# 01: Inputs (canonical tagged BAMs, cell lists, the frozen 8-patient pool)

Every later stage reads the same per-patient inputs. They are listed in one sheet:

`/beegfs/scratch/ieo6129/scmseq/q79_full/sheets/inputs.tsv` (copy: [`q79_sheets/inputs.tsv`](q79_sheets/inputs.tsv)), one row per patient, with columns `sample`, `bam`, `bed`, `negatives` and `qc`.

The samplesheets in [`q79_sheets/full_<S>.csv`](q79_sheets/) point the pipeline at the same BAMs.

Patients (S): `PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1`. Targets are named T1…Tn in BED order. The T → gene key stays on HPC only (see Privacy in the top README).

| Folder | Ticket | What it made | HPC folder |
|---|---|---|---|
| [`q82_knownbc/`](q82_knownbc/) | 82 | BLAZE with the short-read QC list as known-barcode list (`--known-bc-list`); PALM14E pilot; adopted | `/beegfs/scratch/ieo6129/scmseq/q82_knownbc/` |
| [`q84_restart/`](q84_restart/) | 84 | AML4, AML5, sAML1 re-tagged from FASTQ with the known list; LF copies of their BEDs; tumour/ambiguous labels | `/beegfs/scratch/ieo6129/scmseq/q84_restart/` |
| [`q85_regen/`](q85_regen/) | 85 | PALM08E, PALM11E, PALM14E, PALM21E tagged BAMs regenerated with the known list (`regen.nf`: BLAZE → MERGE_READS → MINIMAP2 → FIXTAGS → sort + index) | `/beegfs/scratch/ieo6129/scmseq/q85_regen/` |
| [`q88_lib2/`](q88_lib2/) | 88 | PALM07E switched to 10x library 2: BAM, QC list, negatives and labels derived for library 2 | `/beegfs/scratch/ieo6129/scmseq/q88_lib2/` |
| [`q86_pool/`](q86_pool/) | 86 | Final pool frozen: 8 patients, 57 targets with expected power at c = 1 % | `/beegfs/scratch/ieo6129/scmseq/q86_pool/` |
| [`q79_sheets/`](q79_sheets/) | 79 | The input sheet and samplesheets used by every run below | `/beegfs/scratch/ieo6129/scmseq/q79_full/sheets/` |

## Canonical inputs (absolute paths)

| S | Tagged BAM |
|---|---|
| PALM07_E | `/beegfs/scratch/ieo6129/scmseq/q88_lib2/bams/PALM07_E_lib2_knownbc_CB_UB.bam` |
| PALM08_E, PALM11_E, PALM14_E, PALM21_E | `/beegfs/scratch/ieo6129/scmseq/q85_regen/bams/<S>_knownbc_CB_UB.bam` |
| AML4, AML5, sAML1 | `/beegfs/scratch/ieo6129/scmseq/q84_restart/runs/full_<S>/results/bams/<S>_knownbc_CB_UB.bam` |

The other inputs are as follows:
- **Cell lists** (QC universe and T/B/NK negative controls): `/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/seu_objects/<S>_qc_10x_barcodes.txt` and `<S>_T_B_barcodes.csv`. PALM07_E uses the library-2 derived lists in `q88_lib2/derived/` instead.
- **Tumour/ambiguous labels:** from the Seurat annotation, with `Leukemic` → tumour and `Ambiguous` → ambiguous. The rule is in `q89_score/code/common89.py::load`: negative control > Leukemic > Ambiguous > other.
- **BEDs:** the `bed` column of `inputs.tsv`.

## How to run

These stages already ran. Re-running them regenerates BAMs from FASTQ: hours per patient, run on the `medium` queue.

```bash
cd /beegfs/scratch/ieo6129/scmseq/q85_regen          # same pattern in q82_knownbc (run_pilot.sh) and q84_restart (run_regen84.sh)
source scripts/full_common.env; source scripts/full_<S>.env
sbatch -p medium --time=24:00:00 --chdir=runs/full_<S> scripts/run_regen.sh sheets/full_<S>.csv
sbatch scripts/cov85.sbatch                           # coverage gate vs the previous BAM (power_check.py @ 9a2d94f, ticket 76)
```

- **PALM07E library 2:** run `sbatch q88_lib2/scripts/derive.sbatch` (lists and labels), then the q85 driver with `full_PALM07_E_lib2.env`.
- **Pool:** `sbatch q86_pool/scripts/sum86.sbatch` gives `q86_pool/out/pool86.tsv`. A copy is in `../04-v3-vs-v3ub/q89_score/pool86.tsv`.

Driver code: `NanoGen` prototype `aa30310` (branch `prototype/known-bc-list`) plus `regen.nf`, snapshot at `q85_regen/code/NanoGen-proto/`.

Branch write-ups: `research/82-known-bc-list`, `research/84-fastq-restart`, `research/85-regen-bams`, `research/86-final-pool`, `research/88-palm07e-lib2`.
