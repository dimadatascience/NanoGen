# QC of the UMI-collapse and genotyping versions (v1 → v2 → v3 → v3-ub): code, runs and how to reproduce

This branch (`research/qc-versions`) collects in one place every piece of code behind the version QC (map #106). For each stage it gives:
- the absolute HPC folder;
- how the stage was run;
- what it produced and checked;
- the environment it ran in.

It is a throwaway research branch: no PR, never merged.

- **Report:** `/beegfs/scratch/ieo6129/scmseq/q149_report/out/report_A.html`, build `b34161c`; its aggregate summary is `docs/research/report-a.md` on `research/149-report-a`.
- **Environment:** [`ENV.md`](ENV.md).
- **Stage folders:** [`stages/`](stages/). Each has a README, and the code is copied verbatim from HPC on 2026-12-20.

## The versions compared

| Version | Code | Grouping (UMI layer) | Caller (call layer) |
|---|---|---|---|
| **v1** | `main` @ `9fe147a` | umi_tools per exact start (edit distance 1) → BX × chr × ⌊POS/100⌋ windows; every record counted, supplementary included | null = error rate per cell |
| **v2** | `genotype-v2` @ `9c233de` | per cell × target bundle; Levenshtein ≤ 2 hybrid merge; primary reads, MAPQ ≥ 20 | null P_s = error rate per target (OTH-based, floor 10⁻⁴) |
| **v3** | `genotype-v3` @ `61d8809` | as v2 | null = P_s + c, where c = mutant share of negative-control (T/B/NK) molecules at the target |
| **v3-ub** | re-call (`q94`); strict mode in v3.1 (`e657b4f`) | as v2 | null = P_s + the one-sided 95 % Clopper–Pearson upper bound of c |

Decision rule, all versions: MUT if p < 0.1; WT if p ≥ 0.9, or if m = 0 and k ≥ 2; NA otherwise. The full definitions are in `docs/versions.md` on `main`.

## Paths

- **Work root:** `W=/beegfs/scratch/ieo6129/scmseq`. Every `qNNN_*` folder below is under `W`. Its log, with one section per ticket, is `$W/README.md`.
- **Raw data** (read-only):
  - nanopore: `/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/nanopore_enrichment/ozay_analysis/`, with `seu_objects/`, `nanogen_results/bed_files/` and `bam_files/`;
  - 10x short reads: `/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/scrnaseq/`;
  - WES: `/hpcnfs/scratch/P_DIMA_SCMSEQ/analysis/wes/` and `/hpcnfs/scratch/DIMA/zhan/dragen/`.
- **Patients:** `PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1` (the frozen pool, ticket 86).

## Stages, in the order they must run

```
01-inputs ─┬─> 03-runs (v1 q109 · v3 q79 · v3.1 q145 · v2@MAPQ q165) ─┬─> 04-v3-vs-v3ub (q89 · q91 · q94) ─┐
02-targets-wes ─────────────────────────────────────────────────────────┼─> 05-read-dump (q110) ─> 06-umi-qc (q108 · q112 · q157) ─┤
                                                                        └──────────────────────> 07-call-qc (q113 · q114 · q158) ──┴─> 08-report-a (q149)
```

| Stage | What it answers | Tickets | README |
|---|---|---|---|
| 01 inputs | Canonical tagged BAMs, cell lists, labels, frozen pool | 82, 84, 85, 86, 88 | [stages/01-inputs](stages/01-inputs/README.md) |
| 02 targets | Clonal sets, WES CCF, target classes (LP / MR) | 77, 87, 95, 105, 116 | [stages/02-targets-wes](stages/02-targets-wes/README.md) |
| 03 runs | Each version on the same 8 BAMs; v2 at MAPQ 15 / 10 | 79, 109, 145, 165 | [stages/03-runs](stages/03-runs/README.md) |
| 04 v3 vs v3-ub | Pre-registered calibration / FDR scoring; per-cell v3-ub calls | 89, 91, 94 | [stages/04-v3-vs-v3ub](stages/04-v3-vs-v3ub/README.md) |
| 05 read dump | Per-read molecule assignment under v1 and v2 | 110 | [stages/05-read-dump](stages/05-read-dump/README.md) |
| 06 UMI QC | Does grouping split or merge molecules? (U1–U9, C6; short-read anchor) | 108, 112, 157 | [stages/06-umi-qc](stages/06-umi-qc/README.md) |
| 07 call QC | How calls move v1 → v3 → v3-ub (C1–C12); k_min | 113, 114, 158 | [stages/07-call-qc](stages/07-call-qc/README.md) |
| 08 report | HTML report + assertions against the frozen summaries | 149, 159 | [stages/08-report-a](stages/08-report-a/README.md) |

## How to reproduce

Every stage writes its own outputs under its HPC folder and checks itself against the stage before. To reproduce:
1. Check the environment (`ENV.md`): the four images present with the sha256 values listed, and the two pylib directories.
2. **To re-derive the findings from existing runs** (minutes to hours), start at stage 04. Stages 01–03 have their outputs on HPC, and every later stage reads them through the paths in `q79_full/sheets/inputs.tsv` and the run folders.
3. **To redo everything**, run 01 → 08 in order, using each stage README's "How to run" block. Mocks come first, where they exist (`launch.sh mock …`). Expected cost: the BAM regeneration and the three pipeline versions are queue-bound at about 12 h each; the QC stages take minutes to about 3 h per patient.
4. **Confirm each stage's built-in checks:**

| Stage | Check |
|---|---|
| q79 | `check79.py`: all 16 runs pass |
| q94 | 0 re-call differences |
| q110 | dump = bam-readcount, and v2 = q79 counts |
| q112 | v2 class and clustering re-derived |
| q113 | v3-ub re-call = q94 |
| q145 | `compare145.json`: all pass |
| q165 | MAPQ 20 = q79 in all 426,718 rows |
| q149 | `assertions: 133/133 hold`, and two builds byte-identical |

5. **Determinism:**
   - v2, v3 and v3-ub are deterministic.
   - v1 is not, because umi_tools hashes UMIs with a random seed. Two identical v1 runs differ in about 1,000 count rows and about 40 calls on PALM14E; the report shows this noise as δ_noise.

## Where each finding lives

| Finding | Document |
|---|---|
| The pre-registered QC checks and limits | `docs/research/qc-catalogue.md` @ `f10195c` + `70a71bd` (`research/qc-catalogue`) |
| UMI layer, v1 vs v2 | `docs/research/umi-qc.md` @ `20d0f27` (`research/112-umi-qc`) |
| Call layer, v1 → v3 → v3-ub | `docs/research/call-qc.md` @ `550414a` (`research/113-call-qc`) |
| v3 vs v3-ub confirmation: neither confirmed, v3 provisional | `docs/research/confirmation-score.md` (`research/89-confirmation-score`); `confirmation-verdict.md` @ `c637110` (`research/90-verdict`); prereg `e6f629f` |
| k_min = 3, het-exclusion test (planned for v4) | `docs/versions.md` §17 on `main`; `research/114-kmin`; `research/158-kmin-survivors` |
| MAPQ 15 / 10: immaterial except PALM11E T1 | `docs/research/mapq-limit.md` @ `c462fe8` (`research/165-mapq-limit`); T1 re-call in report (A) |
| All of the above, read together | report (A): HTML on HPC; summary `docs/research/report-a.md` (`research/149-report-a`) |

## Privacy

Patient data never leaves HPC. On GitHub, this branch and every summary contain:
- targets as T1…Tn only, with no gene symbols, coordinates, cell barcodes or UMIs;
- aggregate numbers only.

The T → gene key (`q116_classkey/target_class_key.tsv`), the WES tables, the per-cell tables and the HTML report stay on HPC. Before any commit, scan the diff for gene symbols, `chr` coordinates and 16-letter barcodes.
