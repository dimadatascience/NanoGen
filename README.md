
# 📡 Long Reads Single-Cell RNA-seq Pipeline (Nanopore)

This **Nextflow pipeline** performs an end-to-end analysis of **single-cell RNA sequencing (scRNA-seq) data generated with Oxford Nanopore Technologies**, focused on targeted/enriched transcript regions. The workflow includes demultiplexing, alignment, consensus generation, and genotyping.

## 🔄 Workflow Overview

```nextflow
workflow long_reads {
    take:
        ch_input 

    main:
        BLAZE → MERGE_READS → MINIMAP2 → FIXTAGS → SPLIT_BAM
              → CONSENSUS → COLLAPSE → GENOTYPING

    emit:
        results = GENOTYPING.out.genotypes
}
```

## 🧬 Pipeline Steps

1. **BLAZE**: Barcode-aware filtering and demultiplexing of long reads.
2. **MERGE_READS**: Merges filtered reads per sample.
3. **MINIMAP2**: Aligns reads to the reference genome using `minimap2`.
4. **FIXTAGS**: Writes the cell barcode and UMI into the `CB` and `UB` tags.
5. **SPLIT_BAM**: Splits BAMs by cell barcode and reports on-target reads.
6. **CONSENSUS**: Groups reads per cell × target into consensus UMIs and labels each WT, MUT or OTH.
7. **COLLAPSE**: Gathers the consensus UMI counts of all cells of a sample.
8. **GENOTYPING**: Estimates the error rate and the contamination rate of each target and calls each cell × target MUT, WT or NA, under the null of the run's genotyping mode (`relaxed` or `strict`).

## 🧮 Genotyping model

The model is specified in [`docs/genotyping/genotyping.pdf`](docs/genotyping/genotyping.pdf) (source `genotyping.tex`); this is a summary.
Within each cell, the reads covering a target are grouped by UMI, merging UMIs that differ only by sequencing errors, so each group stands for one molecule.
A group with enough reads, most of them agreeing, becomes a consensus UMI labelled WT (reference allele), MUT (alternative allele) or OTH (any other allele); groups with too few reads are counted but not used.
OTH UMIs can only arise from errors, so the error rate `P_s` of each target is estimated from its OTH UMIs pooled over all cells, with a lower floor.
A MUT UMI in a cell without the mutation can also come from contamination (ambient RNA, a PCR chimera, barcode swapping), which gives a clean MUT consensus that `P_s` cannot see. With `--negative_cells`, a list of cells that cannot carry the mutations (T and B cells), the contamination rate `c_s` of each target is the MUT fraction of those cells' WT+MUT UMIs; without the file `c_s` = 0.
For each cell × target, a binomial tail with the null MUT probability `P_null` gives the probability of seeing at least the observed MUT UMIs if the cell were WT. The genotyping mode sets `P_null`: `P_s` + `c_s` in relaxed mode (the default), or `P_s` + `c_ub` in strict mode, where `c_ub` is an upper bound on `c_s` (see Genotyping modes below).
A cell is called MUT when that probability is small, WT when it has no MUT UMI and at least two WT UMIs or when the MUT UMIs are well explained by error and contamination, and gets an NA call otherwise.
So a single MUT UMI is accepted in a cell with few WT UMIs and rejected in a cell with many, without a cell-type-specific threshold: at `c_s` = 0.03 in relaxed mode, one MUT UMI next to 0–2 WT UMIs is MUT and next to 3 or more is an NA call.
A target whose `P_null` reaches 1 is uninformative: no count of MUT UMIs can reject the null there, so every cell at that target is an NA call, never WT.
Single-UMI MUT calls, MUT calls left in negative-control cells and the chance of missing a heterozygous cell are reported alongside the calls.

## 🎚️ Genotyping modes

`--genotyping_mode` chooses the caller's null for the whole run. Both modes use the same counts, the same binomial tail and the same decision rule; only the contamination term in `P_null` differs. A run has one mode, and every output records it. This is release **genotype-v3.1**: relaxed mode is the v3 rule, and strict mode is the v3-ub rule that had been run only as a research re-call.

> **Post-hoc label.** The two modes were offered *after* the confirmation scores were seen ([confirmation verdict](https://github.com/dimadatascience/NanoGen/blob/c637110/docs/research/confirmation-verdict.md), §5). That is not an outcome of the pre-registered rule. The pre-registered verdict is rule 4: neither mode is confirmed, and relaxed mode (v3) stays the **provisional setting**. There is no rule for choosing a mode: the choice is yours.

| | **`relaxed` = v3** (default) | **`strict` = v3-ub** (opt-in) |
|---|---|---|
| **Null** | Point-estimate null: `P_null` = min(1, `P_s` + `c_s`), with `c_s` = `n_neg_mut` / `n_neg_umis` over all negative-control cells (0 if `n_neg_umis` = 0) | Upper-bound null: `P_null` = min(1, `P_s` + `c_ub`), with `c_ub` = Beta⁻¹(0.95; x + 1, n − x) the one-sided 95 % Clopper–Pearson upper bound on the contamination rate (x = `n_neg_mut`, n = `n_neg_umis`; `c_ub` = 1 if n = 0 or x = n). The 0.95 is fixed |
| **Status** | **Provisional** setting (verdict rule 4) | Passed the pre-registered pooled calibration test out of sample. The rule itself was chosen in-sample, on PALM09E T3 |
| **Guarantee** | Per-target precision gate (FDR ≤ 0.2; max 0.17) at the gated loci | Pooled calibration (O/E 0.63) plus the per-target precision gate (max FDR 0.09) at the gated loci |
| **Precision scope** | 8 loci in 4 patients, plus the §9 supplementary arm of 2 loci in 1 patient | the same |
| **Measured cost** | Null under-estimated ≈ 1.66× on average (pooled O/E 1.66, p 0.0002; leave-one-patient-out 1.52–1.85): more false MUT calls in non-tumour cells than the model expects | Over-corrects (O/E 0.63). **11.2 %** fewer gated tumour calls (≈ 27 % at PALM14E and AML5, up to 79 % at single thin-null targets); −22 % tumour calls and 7 targets silenced outside the gated set |
| **Thin-null caveat** | Weak-null pass at PALM14E {T3–T5}: precision there holds only under the point-estimate null | Calls at thin nulls are largely suppressed |
| **Needs** | Nothing extra; without `--negative_cells`, `c_s` = 0 and the calls equal genotype-v2 | `--negative_cells`: without them every target would be uninformative, so the run stops |

A **thin null** is a target with so few negative-control UMIs that `c_s` is poorly estimated (it may sit at 0 by chance) and `c_ub` lies far above it. A **gated locus** is a tumour-evaluable, unflagged locus with a detectable mutant signal, where the precision gate was tested.

**Limits that apply to both modes:**

- **Per-target calibration** can't be confirmed on this census. The calibration test is pooled over every target and patient: a pass says nothing about any one target.
- **The blind spot**, quoted verbatim from the verdict: "On this census, neither the pooled test nor the site screen can rule out a single-site miss the size of PALM09E T3's (O/E ≈ 1.7). A pooled pass therefore means 'no average miss ≥ 1.5× and no gross site miss on well-covered targets', **not** 'no T3-like site misses'."
- **No guarantee at flagged-type targets.** The pre-registered outlier flag (in-sample `c_s` ≥ 0.25, or ≥ half the MUT fraction of the tumour cells' WT+MUT UMIs) excluded 20 of 57 pool targets from every test, including all of sAML1's tumour-evaluable targets, so the tumour-side claim doesn't reach sAML1. A target like these, for example a variant really present in the negative-control cells (germline, clonal haematopoiesis, lymphoid involvement), is covered by neither mode's guarantee: treat a high `c_s` with suspicion.
- **Validated use only:** per-target clone fractions from high-prevalence clonal calls. Not multi-target "any MUT" labels, and not low-burden or MRD questions.
- **Strict mode silences more where negatives are sparse.** `c_ub` grows as `n_neg_umis` shrinks (≈ 0.26 at 10 UMIs, ≈ 0.095 at 30, with no MUT among them), so a sample with few negative-control UMIs loses more MUT calls in strict mode, and targets without any become uninformative.
- **WES.** The precision scope counts the patients with a WES-derived clonal set. PALM07E has WES and forms the §9 supplementary arm; PALM21E has WES but no copy-neutral target, so it has no clonal set.

**How the figures were measured:**

- **Calibration** was measured on a held-out split of the negative-control cells: half A estimated the contamination rate, half B tested it. **Precision and loss** were measured in-sample.
- **A production run has no split:** it estimates `c_s` and `c_ub` from all negative-control cells. The figures describe the procedure, not your sample, and a run's own `n_MUT_neg` is an in-sample count, **not a calibration test**.
- **The 10.7 % loss** of the main and §9 arms combined is supplementary only. Strict mode's stated cost is **11.2 %**.

**The uninformative-target guard (both modes).** A target whose `P_null` equals 1 gets an NA call in every cell, including cells with no MUT UMI and two or more WT UMIs. Its `null_status` says why: `all_negatives_mut` (every negative-control UMI there is MUT, both modes), `no_negatives` (no negative-control UMI there: strict mode only, since relaxed mode then uses `P_null` = `P_s`), or `ok` when the sum reaches 1 for another reason. This is the one intended difference from the scored rules, which called those cells WT; MUT calls are unaffected, so the guarantees above still hold.

## 📥 Input

The pipeline expects an input file with header

| sample         | lane              | fastq          |
| -------------- | ----------------- | -------------- |
| sample1        | l1                | path2/fastq.gz |
| .....          | .....             | .....          |

### Starting from a tagged BAM

With `--input_type tagged_bam` the run skips BLAZE, MERGE_READS, MINIMAP2 and FIXTAGS and starts at SPLIT_BAM. The samplesheet has one row per sample:

| sample         | bam                  |
| -------------- | -------------------- |
| sample1        | /path2/sample1.bam   |
| .....          | .....                |

Each BAM holds one sample's reads aligned to `--minimap2_input_genome`, with the cell barcode in the `CB` tag and the UMI in the `UB` tag, as FIXTAGS emits it (`CB_UB.bam` in its work directory). It need not be sorted or indexed. `--minimap2_mindex` is not needed, and `blaze.log` is not written. Two runs from the same tagged BAM see identical reads, without BLAZE run-to-run noise.



## 📤 Output Structure

The output structure:

```
params.outdir
|-- sample
|   |-- sample.csv
|   |-- sample_targets.csv
|   |-- logs
|       |-- blaze.log
|       |-- genotype.log
|       |-- target.log
```

- sample.csv contains the genotyping results for the targeted region, one row per cell × target, written without an index column:

| Column | Meaning |
| ------ | ------- |
| `cell` | Cell barcode |
| `target_id` | Target as `chr:start:ref>alt`: the 1-based bam-readcount position, with `ref` and `alt` as written in the BED (e.g. `chr4:54733160:GAT>-GAT`) |
| `gene` | Gene name from the BED |
| `type` | `SNV`, or `INDEL` for a `+`/`-` alt |
| `WT` | Number of UMIs with consensus label WT |
| `MUT` | Number of UMIs with consensus label MUT |
| `OTH` | Number of UMIs with consensus label OTH (third allele) |
| `P_s` | Error rate of the target, as in `sample_targets.csv` |
| `c_s` | Contamination rate of the target, as in `sample_targets.csv`; 0 without `--negative_cells` |
| `P_null` | The null actually used for the call, as in `sample_targets.csv`: `P_s` + `c_s` in relaxed mode, `P_s` + `c_ub` in strict mode, capped at 1. So `p` can be recomputed from the row |
| `p` | Binomial upper tail P(X ≥ MUT), X ~ Bin(MUT + WT, `P_null`): the probability of at least this many MUT UMIs if the cell is WT. Empty (NaN) when MUT + WT = 0 |
| `genotype` | Call: `MUT` if MUT ≥ `min_mut_umis` and p < 0.1; `WT` if MUT = 0 and WT ≥ 2, or MUT ≥ `min_mut_umis` and p ≥ 0.9; otherwise an NA call (empty): when the UMIs don't decide, and at every cell of an uninformative target (`P_null` = 1), where no cell is WT |
| `het_detect_lb` | For WT calls, 1 − 0.5^WT: a lower bound on the probability that a heterozygous cell would have shown a MUT UMI. Empty otherwise |
| `negative_control` | `True` for a cell listed in `--negative_cells`; such cells are called like any other |

- sample_targets.csv contains the error estimate and the limitations of each target, pooled over cells, one row per target, written without an index column:

| Column | Meaning |
| ------ | ------- |
| `target_id` | Target, as in `sample.csv` |
| `gene` | Gene name from the BED |
| `type` | `SNV` or `INDEL` |
| `N` | Labelled (WT, MUT or OTH) UMIs over all cells; discarded and sub-n_min clusters are not counted |
| `w` | OTH UMIs over all cells |
| `d` | Error channels: 2 for an SNV, 1 for an indel |
| `q_hat` | Estimated error rate w / (d · N); empty (NaN) when N = 0 |
| `eps` | Error floor, `--error_floor` |
| `P_s` | Error rate used for the calls, max(`q_hat`, `eps`) |
| `floor_applied` | `True` when `P_s` is the floor, i.e. `q_hat` < `eps` or N = 0 |
| `n_neg_cells` | Negative-control cells with at least one WT or MUT UMI at the target |
| `n_neg_umis` | WT + MUT UMIs of the negative-control cells at the target |
| `n_neg_mut` | MUT UMIs of the negative-control cells at the target |
| `c_s` | Contamination rate `n_neg_mut` / `n_neg_umis`; 0 when `n_neg_umis` = 0, including without `--negative_cells`. A 0 from few negative UMIs is a weak estimate, not evidence of no contamination |
| `c_ub` | One-sided 95 % Clopper–Pearson upper bound on the contamination rate, Beta⁻¹(0.95; `n_neg_mut` + 1, `n_neg_umis` − `n_neg_mut`); 1 when `n_neg_umis` = 0 or `n_neg_mut` = `n_neg_umis`. Never below `c_s`. Reported in both modes, so you can see how far the two modes would differ at each target |
| `P_null` | The null of the run's mode, capped at 1: `P_s` + `c_s` (relaxed) or `P_s` + `c_ub` (strict) |
| `mode` | The genotyping mode of the run: `relaxed` or `strict` |
| `null_status` | Why the null may reach 1, the same in both modes: `no_negatives` (`n_neg_umis` = 0), `all_negatives_mut` (`n_neg_mut` = `n_neg_umis` > 0) or `ok`. A target with `P_null` = 1 is uninformative: every call there is NA. In relaxed mode a `no_negatives` target keeps `P_null` = `P_s` and stays informative |
| `min_base_qual` | Base-quality filter applied to the target's reads: `--snv_min_base_quality` at an SNV, 0 at an indel |
| `wt_reads` | Usable reads of the WT-labelled clusters over all cells. Indel diagnostic: empty (NaN) for an SNV |
| `wt_altlike_reads` | ALT-like reads: of `wt_reads`, the reads matching the alt by the tolerant match, showing WT→ALT leakage at a repeat. Empty for an SNV |
| `wt_altlike_frac` | `wt_altlike_reads` / `wt_reads`; empty for an SNV or when `wt_reads` = 0 |
| `mixed_discarded` | Mixed discarded clusters: discarded clusters (≥ n_min usable reads, no allele reaching n_min and f_min) with both REF and ALT usable reads |
| `subnmin_umis` | Sub-n_min clusters: clusters covering the target with fewer than n_min usable reads, never labelled |
| `subnmin_reads` | Usable reads of the sub-n_min clusters |
| `n_MUT` | Cells called MUT |
| `n_WT` | Cells called WT |
| `n_undet` | Cells with an NA call, including cells with no UMI at the target (the column keeps its older name) |
| `n_MUT_single_umi` | MUT calls resting on a single MUT UMI (MUT = 1), the calls most exposed to contamination |
| `n_MUT_neg` | MUT calls in negative-control cells: contamination the caller still lets through |
| `one_umi_mut_frac_neg` | The one-UMI test: among negative-control cells with exactly one WT or MUT UMI at the target, the fraction whose UMI is MUT (an independent view of `c_s`). Empty without such cells |
| `one_umi_mut_frac_other` | The same fraction among the other cells. A single MUT UMI carries information at this target only where this is well above `one_umi_mut_frac_neg`; when the two are close, single-UMI calls are contamination whatever the threshold |

- blaze.log: contains the statistics of the experiments, e.g. number of reads, high quality reads, number of cells and reads in polyT

- genotype.log: contains statistics of genotyping. It opens with the genotyping mode (`Genotyping mode: relaxed` or `strict`), then any warnings (`Warning: …`), then, with `--negative_cells`, how many of the cells listed for the sample have counts at the targets (`Negative-control cells with counts: M of L listed for sample S`). The next lines report the number of cells, the total and median UMIs per cell, the median number of genes covered per cell and the fraction of cells with UMIs. The lines after them summarise the calls and their limitations:
  - the MUT, WT and NA call totals (the NA total is logged as `Undetermined calls`)
  - the number of MUT calls with a single MUT UMI (m = 1), and their fraction of MUT calls
  - the number of WT calls with k = 2, k = 3 and k ≥ 4 WT UMIs
  - the median and minimum `het_detect_lb` over WT calls
  - the targets at the error floor ε, their number out of all targets and their IDs
  - the `min_mut_umis` value used
  - the number of negative-control cells, the targets with `c_s` > 0 and their `c_s`, the uninformative targets (`P_null` = 1, every call NA) with their `null_status`, and the MUT calls left in negative-control cells

  A statistic over no calls is reported as `nan`.

- target.log: contains the enrichment efficiency

## ⚙️ Parameters

`nextflow_schema.json` is the source of truth for parameters. They are validated before any process runs, so a mistyped value fails in seconds. The visible parameters are:

| Parameter | Default | Spec symbol | Meaning |
| --------- | ------- | ----------- | ------- |
| `--input` | — | — | Samplesheet CSV: sample, lane, fastq; or sample, bam with `--input_type tagged_bam` |
| `--input_type` | `fastq` | — | `fastq`, or `tagged_bam` to start from tagged, aligned BAMs at SPLIT_BAM (see Input) |
| `--outdir` | `results` | — | Directory where results are saved |
| `--minimap2_input_genome` | — | — | Reference genome FASTA |
| `--minimap2_mindex` | — | — | minimap2 index of the reference genome; required with `--input_type fastq` |
| `--bedfile` | — | — | Tab-separated target file: chr, start, end, ref, alt, gene |
| `--negative_cells` | — | c_s | CSV of negative-control cells (sample, cell), e.g. T and B cells; their MUT UMIs give the contamination rate c_s per target. Omit it to keep c_s = 0. Barcodes and sample names must match exactly: if no listed cell of a sample has counts at the targets, strict mode stops with an error and relaxed mode warns and keeps c_s = 0 |
| `--min_mapping_quality` | `20` | — | Minimum MAPQ for a primary mapped read to enter UMI grouping |
| `--min_reads` | `3` | n_min | Minimum usable reads supporting an allele to label a UMI cluster |
| `--min_fraction` | `0.6` | f_min | Minimum fraction of usable reads supporting an allele to label a UMI cluster, in (0.5, 1] |
| `--snv_min_base_quality` | `20` | — | Minimum base quality (Phred) for a read to be usable at an SNV target |
| `--error_floor` | `0.0001` | ε | Lower bound on the per-target error rate, in (0, 1) |
| `--min_mut_umis` | `1` | m_min | Minimum number of MUT UMIs for a MUT call; set `2` to check results don't rest on single-UMI MUT calls |
| `--genotyping_mode` | `relaxed` | P_null | The caller's null: `relaxed` is the point-estimate null P_s + c_s (v3, the provisional setting); `strict` is the upper-bound null P_s + c_ub, with c_ub the one-sided 95 % Clopper–Pearson upper bound on the contamination rate (v3-ub), and calls fewer cells MUT. Offered post hoc; one mode per run. Strict mode needs `--negative_cells` (without them every target's null would be 1) and warns with `--min_mut_umis` > 1, a combination never measured |

Hidden parameters are listed by `--help --show_hidden_params`. They include the UMI grouping rule's thresholds `--umi_max_ld` (`2`), `--umi_ratio` (`2`) and `--umi_small_reads` (`3`), and the BLAZE options `--blaze_expect_cells` and `--blaze_edit_distance`.

Retired parameters still run but log a warning and are ignored: `--baseline_error` is now `--error_floor`, `--min_base_quality` is now `--snv_min_base_quality`, and `--window_width` and `--min_dist_umi_collapsing` are no longer parameters.

## 🔁 Changes in genotype-v3.1

genotype-v3.1 adds the genotyping modes (see Genotyping modes, including the post-hoc label) and closes the `P_null` = 1 hole:

- **`--genotyping_mode`** (`relaxed` | `strict`, default `relaxed`). Relaxed mode keeps genotype-v3's MUT calls unchanged; strict mode gives the MUT calls of the v3-ub re-call that was scored. Strict mode needs `--negative_cells`: it stops at start-up without the file, and stops for a sample where no listed cell has counts at the targets. In relaxed mode the second case is a warning and `c_s` stays 0.
- **Migration: WT → NA at uninformative targets.** At a target whose `P_null` is 1, genotype-v3 called every cell with no MUT UMI and two or more WT UMIs (or with any MUT UMI, p = 1) WT, which reads as "mutation absent" although the target can't detect it. These cells are now NA calls, in both modes. In relaxed mode this happens only where every negative-control UMI at the target is MUT; in strict mode also where the target has no negative-control UMI. MUT calls never change because of it. Expect some `n_WT` to move to `n_undet` at the targets the log lists as uninformative.
- **New columns.** `c_ub`, `mode` and `null_status` in `sample_targets.csv`, after `c_s`, `P_null`. The column set is the same in both modes. In `sample.csv` the columns are unchanged, and `P_null` holds the null of the run's mode.
- **New log lines.** `genotype.log` opens with `Genotyping mode: <mode>`, then any warnings, then, with `--negative_cells`, the matched negative-control cell count. The contamination block adds `Uninformative targets (P_null = 1): n of N: …` with each target's `null_status`. Strict mode with `--min_mut_umis` > 1 logs a warning: that combination was never measured.

## 🔁 Changes in genotype-v3

genotype-v3 adds contamination to the caller's null and changes nothing else:

- **`--negative_cells`.** A CSV (`sample`, `cell`) of cells that cannot carry the targeted mutations, typically T and B cells from the short-read annotation. Per target, the MUT fraction of their WT+MUT UMIs is the contamination rate `c_s`, and the call uses `P_null` = `P_s` + `c_s` instead of `P_s`. Without the file `c_s` = 0 and the calls are identical to genotype-v2.
- **Why.** `P_s` is estimated from third-allele UMIs and sits near its floor; a contaminating molecule gives a clean MUT consensus, so a single MUT UMI was always significant, in T cells as in blasts. Requiring two MUT UMIs removed the T-cell calls but also most blast calls, because at 2–5 UMIs per cell a heterozygous cell shows two MUT UMIs less than half the time. With `c_s` in the null, a lone MUT UMI is accepted when the cell has few WT UMIs and rejected when it has many.
- **New columns.** `c_s`, `P_null` and `negative_control` in `sample.csv`; `n_neg_cells`, `n_neg_umis`, `n_neg_mut`, `c_s`, `P_null`, `n_MUT_neg`, `one_umi_mut_frac_neg` and `one_umi_mut_frac_other` in `sample_targets.csv`; three lines at the end of `genotype.log`. Column positions after `P_s` shift accordingly.
- **The one-UMI test.** `one_umi_mut_frac_other` against `one_umi_mut_frac_neg` says, per patient and target, whether single-UMI calls carry information before any threshold is chosen.

## 🔁 Changes in genotype-v2

For users of `main`, genotype-v2 changes the outputs, the parameters and the calls:

- **MIS → OTH.** The third-allele UMI count column is renamed from `MIS` to `OTH`.
- **`target_id`.** A target is identified by one `target_id` column (`chr:start:ref>alt`) instead of `chr`, `start`, `end`, `ref` and `alt`, next to `gene` and a new `type`; `sample.csv` no longer has an index column.
- **New `sample_targets.csv`.** The error rate is estimated per target, pooled over cells, instead of per cell, pooled over targets; this file reports it with each target's limitations (see Output Structure).
- **Parameters.** `--baseline_error` is now `--error_floor`, `--min_base_quality` is now `--snv_min_base_quality`, and `--window_width` and `--min_dist_umi_collapsing` are retired; `--min_mut_umis` is new. Retired names still run with a warning. See Parameters.
- **Tagged-BAM entry point.** `--input_type tagged_bam` starts a run from aligned BAMs with `CB`/`UB` tags (see Input).
- **Calls differ from `main`.** UMIs are grouped per cell × target instead of per 100 bp window, so a molecule is counted once; indel alleles use the same consensus rule as SNVs; the error rate is per target. On PALM14E (4,947 cells, both runs from the same tagged BAM), MUT calls drop from 2,289 to 1,393 and 1,073 cells change at least one call; 174 calls flip MUT → WT and 5 WT → MUT. Each change is attributed to its cause, and genotype-v2 is checked against the spec, in [`docs/research/regression-palm14e.md`](docs/research/regression-palm14e.md).

## 🚀 Running the Pipeline

```bash
nextflow run path2/main.nf -c nextflow.config -profile singularity -entry LONG_READS  --input samples.csv --bedfile target.tsv
```

To model contamination, add `--negative_cells negative_cells.csv`, a CSV with a header `sample,cell` listing, per sample, the barcodes of cells that cannot carry the targeted mutations (T and B cells). Samples absent from the file run with `c_s` = 0 in relaxed mode.

To call with the upper-bound null, add `--genotyping_mode strict` to a run with `--negative_cells`; read Genotyping modes first for what it guarantees and costs.

It requires the target file which is a tab-separated value file containing
chr, start position of target mutation, end position of target mutation, reference allele, alternative allele, gene associated

To be noted, start and end position are the same for SNP

### Container

Every process runs in one pinned image, `ghcr.io/dimadatascience/nanogen`, referenced by digest through `params.container` in `nextflow.config`. Use `-profile docker` or `-profile singularity`. The image is built from `docker/` by the `docker` GitHub workflow, which reports the new digest; bump `params.container` (and its default in `nextflow_schema.json`) in a PR to adopt it.

## 👥 Authors

Andrea Cossa, Yinxiu Zhan

This pipeline was developed for high-throughput, single-cell transcriptomic analysis using Nanopore long reads and targeted region enrichment.