# v2 at a lower MAPQ limit (≥ 15, ≥ 10) against MAPQ ≥ 20

Ticket: [v2 at a lower MAPQ limit (≥ 15, ≥ 10): what changes against MAPQ ≥ 20](https://github.com/dimadatascience/NanoGen/issues/165), map [UMI-collapse and genotyping QC report](https://github.com/dimadatascience/NanoGen/issues/106). Throwaway branch, never merged. Aggregate numbers only; targets as T1…Tn (key on the HPC).

## Verdict

**Lowering the limit changes v2 materially at one target only: PALM11E T1, the clonal indel.** Everywhere else it is immaterial.

- **PALM11E T1.** The extra reads are many: +16.7 % at MAPQ ≥ 15 and +39.9 % at MAPQ ≥ 10. They are also ALT-rich: 54 % / 69 % ALT, against 24 % among the reads kept at MAPQ 20. They join molecules that already exist and turn them from WT into MUT.
  - Tumour MUT goes 938 → 1,297 → 2,363 and tumour WT goes 2,412 → 1,981 → 1,034 (4,655 tumour rows).
  - Negative-control MUT goes 0 → 2 → 3 (293 rows).
  - Read for the report: at this locus the MAPQ 20 filter removes reads carrying the insertion, which looks like a reference bias. Lowering the limit does not let noise in.
- **Every other patient × variant class:** ≤ 0.6 % extra reads, and 0 to 15 call changes per patient.
  - PALM14E: 4 / 11 tumour and 2 / 4 negative-control calls change (MAPQ ≥ 15 / ≥ 10).
  - PALM21E: 2 tumour and 1 negative-control NA → MUT.
  - PALM07E, PALM08E, AML4, AML5 and sAML1: no call changes at either limit.
- **The extra reads are noisier than the kept ones.** Within the same clusters they disagree with the cluster's label about 1.5–4× as often (for example PALM14E SNV: 12.5 % / 16.9 % against 6.5 % / 7.2 %). Molecules made only of extra reads are almost all sub-n_min, so they don't reach a call.

v2 grouping and counting are deterministic, so every difference below comes from the MAPQ limit. v3 and v3-ub share v2's grouping and counts, so the count-level findings (items 1, 2 and 4) hold for them too. Their calls were not re-run.

## How it was run

- **Code:** `genotype-v2` @ `9c233de`, its own functions throughout. HPC snapshot `q165_mapq/code/NanoGen-v2`; `umi_grouping.py` and `genotyping.py` md5 match git.
- **Inputs:** the 8 canonical BAMs of report (A) (`q79_full/sheets/inputs.tsv`), with v2's defaults throughout. Only `--min_mapq` changes: 20 (reference), 15 and 10.
- **Pipeline steps, per patient** ([`mapq-limit/mapq165.py`](mapq-limit/mapq165.py)):
  - SPLIT: padded on-target superset, then `samtools split -d CB`.
  - CONSENSUS: per cell × limit, `group_reads` (imported), bam-readcount SNV pass (-b 20) then indel pass (-b 0), then `count_targets` (imported). bam-readcount runs once per pass for 20 cells × 3 limits, and its output is split back per cell and limit. That batching was checked: tables identical to the per-cell `consensus.nf` path in 1,071 / 1,071 rows at each limit (153-cell PALM14E mock, [`tables/mock_PALM14_E_validate.json`](mapq-limit/tables/mock_PALM14_E_validate.json)).
  - COLLAPSE, then v2's `genotyping.py`.
- **Read level:** every primary, UB-tagged record × bundle, at any MAPQ, with its cluster under each limit and its allele from #110's validated read-level bam-readcount emulation. Cluster labels rebuilt from per-read alleles match the real tables in all rows but 1 (PALM08E) and 8 (PALM21E) of 426,718 per limit.
- **MAPQ 20 reproduces v3 exactly** ([`tables/check_m20/`](mapq-limit/tables/check_m20)):
  - WT / MUT / OTH are identical to the q79 genotype-v3 run in all 426,718 matched cell × target rows.
  - The pooled target columns are identical (N, w, q_hat, P_s, wt_reads, mixed_discarded, sub-n_min).
  - The 18,786 q79 rows of cells with no on-target read are all zero.
- **Compartments** as #113: QC cells; tumour = Leukemic; negative control = T/B/NK; WES-clonal sets from `common89.CLONAL` (none for PALM07E or PALM21E).
- **Compute:** 8 jobs, 16 cores each, on `short`, niced. 5–46 min, ≤ 19.8 GB.

## 1. Reads entering grouping

Primary, UB-tagged record × bundle pairs; all cells. Full table: [`tables/reads.tsv`](mapq-limit/tables/reads.tsv), per target: [`tables/reads_by_target.tsv`](mapq-limit/tables/reads_by_target.tsv).

| patient | class | MAPQ ≥ 20 | extra at ≥ 15 | extra at ≥ 10 | of which MAPQ 10–14 |
|---|---|---:|---:|---:|---:|
| PALM07E | SNV | 3,142,617 | 342 (0.01 %) | 615 (0.02 %) | 273 |
| PALM08E | SNV | 10,015,080 | 190 (0.00 %) | 374 (0.00 %) | 184 |
| PALM08E | indel | 9,518,602 | 309 (0.00 %) | 488 (0.01 %) | 179 |
| PALM11E | SNV | 7,814,123 | 981 (0.01 %) | 1,815 (0.02 %) | 834 |
| **PALM11E** | **indel** | **506,754** | **84,716 (16.7 %)** | **202,064 (39.9 %)** | **117,348** |
| PALM14E | SNV | 6,630,269 | 23,037 (0.35 %) | 38,840 (0.59 %) | 15,803 |
| PALM14E | indel | 563,889 | 1,901 (0.34 %) | 2,335 (0.41 %) | 434 |
| PALM21E | SNV | 2,138,156 | 661 (0.03 %) | 1,178 (0.06 %) | 517 |
| PALM21E | indel | 1,742,710 | 372 (0.02 %) | 678 (0.04 %) | 306 |
| AML4 | SNV | 2,985,802 | 19 | 42 | 23 |
| AML5 | SNV | 1,423,437 | 21 | 32 | 11 |
| AML5 | indel | 8,021 | 0 | 0 | 0 |
| sAML1 | SNV | 4,676,255 | 84 | 136 | 52 |
| sAML1 | indel | 1,800,721 | 8 | 13 | 5 |

The extra reads concentrate on a few targets:

- PALM11E T1 holds all of PALM11E's indel extras, and 117,647 more of its records sit below MAPQ 10.
- PALM14E T7 holds 33,456 of PALM14E's 41,175 extras at MAPQ ≥ 10 (+2.8 % on T7). The phased locus T3–T5 holds 2,335 (+0.4 %).

## 2. Molecules and counts

QC cells only; covered means n = WT + MUT ≥ 1. Full table: [`tables/molecules.tsv`](mapq-limit/tables/molecules.tsv), pooled P_s: [`tables/ps.tsv`](mapq-limit/tables/ps.tsv).

- **PALM11E indel (T1):**
  - Labelled UMIs: 20,633 → 19,171 → 19,071.
  - Share of rows covered: 0.835 → 0.826 → 0.822.
  - UMIs per covered row: 4.63 → 4.35 → 4.35.
  - n changes in 2,052 / 2,817 rows.
  - OTH UMIs (w) fall 19 → 11 → 5, so pooled P_s falls to 0.62× / 0.29×.
  - At the cluster level, MUT clusters go 1,147 → 1,754 → 4,397, WT clusters 19,467 → 17,406 → 14,669, and discarded 10,299 → 12,442 → 13,329.
- **PALM14E SNV:** n changes in 35 / 63 rows; coverage share 0.0690 → 0.0692 → 0.0694.
- **Everywhere else:** n changes in ≤ 14 rows per patient; coverage share and UMIs per covered row are unchanged to the third decimal. P_s is unchanged except at one PALM21E SNV target (0.93× / 0.91×) and one PALM08E indel target (no call change).

## 3. Calls against MAPQ 20

Transitions per patient × variant class × compartment, at clonal and at all targets: [`tables/calls.tsv`](mapq-limit/tables/calls.tsv). Only the patient × class strata with any change are listed here. All other strata have 0 changes, including every PALM07E, PALM08E, AML4, AML5 and sAML1 stratum.

| patient · class · compartment (clonal = all here) | limit | MUT 20 → m | WT 20 → m | WT→MUT | MUT→WT | NA→MUT | →NA | changed / rows |
|---|---|---|---|---:|---:|---:|---:|---|
| PALM11E indel · tumour | ≥ 15 | 938 → 1,297 | 2,412 → 1,981 | 399 | 84 | 62 | 151 | 713 / 4,655 |
| PALM11E indel · tumour | ≥ 10 | 938 → 2,363 | 2,412 → 1,034 | 1,230 | 19 | 225 | 187 | 1,670 / 4,655 |
| PALM11E indel · neg. control | ≥ 15 | 0 → 2 | 167 → 162 | 2 | 0 | 0 | 3 | 5 / 293 |
| PALM11E indel · neg. control | ≥ 10 | 0 → 3 | 167 → 153 | 2 | 0 | 1 | 12 | 15 / 293 |
| PALM14E SNV · tumour | ≥ 15 / ≥ 10 | 1,010 → 1,012 / 1,016 | 333 → 333 / 334 | 0 | 0 | 2 / 7 | 1 / 2 | 4 / 11 of 21,864 |
| PALM14E SNV · neg. control | ≥ 15 / ≥ 10 | 46 → 44 / 46 | 89 → 90 | 0 | 1 | 0 / 2 | 1 | 2 / 4 of 6,276 |
| PALM21E SNV · tumour | ≥ 15 = ≥ 10 | 281 → 283 | 330 | 0 | 0 | 2 | 0 | 2 / 38,538 |
| PALM21E SNV · neg. control | ≥ 15 = ≥ 10 | 28 → 29 | 140 | 0 | 0 | 1 | 0 | 1 / 39,780 |

PALM11E's only clonal target is T1, so its clonal rows are T1's rows. The same target carries the map's earlier flag: v1 MUT 44 → 2,453 between BAMs, while v3 calls it NA everywhere.

## 4. Are the extra reads clean?

Usable reads (the allele bam-readcount counts under v2's rule) by band: kept = MAPQ ≥ 20; extra = limit ≤ MAPQ < 20. "Discordant" means the read's allele differs from its cluster's label (WT→REF, MUT→ALT, OTH→OTH), among labelled clusters. The like-for-like comparator is the kept reads of the same clusters that took extra reads. Full table: [`tables/clean.tsv`](mapq-limit/tables/clean.tsv).

| patient · class | limit | extra usable | extra OTH | kept OTH | extra discordant | kept discordant, same clusters | molecules of extra reads only (≥ n_min) |
|---|---|---:|---:|---:|---:|---:|---|
| PALM11E indel | ≥ 15 | 83,318 | 12.2 % | 8.7 % | 45.0 % | 19.8 % | 5,067 (8) |
| PALM11E indel | ≥ 10 | 199,212 | 7.8 % | 8.7 % | 44.1 % | 22.1 % | 11,284 (82) |
| PALM14E SNV | ≥ 15 | 18,205 | 0.11 % | 0.04 % | 12.5 % | 6.5 % | 452 (10) |
| PALM14E SNV | ≥ 10 | 29,267 | 0.12 % | 0.04 % | 16.9 % | 7.2 % | 752 (11) |
| PALM14E indel | ≥ 10 | 1,314 | 5.0 % | 1.5 % | 9.2 % | 9.0 % | 30 (0) |
| PALM21E SNV | ≥ 10 | 778 | 0.13 % | 0.04 % | 11.7 % | 3.0 % | 320 (0) |
| PALM21E indel | ≥ 10 | 658 | 9.6 % | 3.1 % | 15.5 % | 10.0 % | 61 (0) |
| PALM08E indel | ≥ 10 | 486 | 3.9 % | 1.0 % | 15.2 % | 6.2 % | 46 (0) |
| PALM08E SNV | ≥ 10 | 276 | 0.36 % | 0.03 % | 4.0 % | 1.2 % | 33 (0) |
| PALM07E SNV | ≥ 10 | 196 | 1.5 % | 0.08 % | 11.2 % | 12.1 % | 40 (0) |
| PALM11E SNV | ≥ 10 | 492 | 0.20 % | 0.03 % | 0.6 % | 0.3 % | 61 (0) |

AML4, AML5 and sAML1 have ≤ 80 extra usable reads in total.

**Reading.**

- **Outside PALM11E T1**, the extra reads carry more OTH and more off-label alleles than the kept reads of the same molecules. They are lower-quality evidence, but too few to move counts, and the molecules they form alone stay below n_min.
- **At PALM11E T1:**
  - The extra reads are mostly ALT (54 % at ≥ 15, 69 % at ≥ 10, against 24 % kept). Their OTH share matches the kept reads' (7.8–12.2 % against 8.7 %).
  - The kept reads of those same molecules are already 20–22 % discordant.
  - At MAPQ 20, molecules carrying the insertion are seen mainly through their high-MAPQ reads, which show REF. Their low-MAPQ reads carry the insertion.
  - Lowering the limit re-labels those molecules MUT, in tumour cells far more than in negative controls (WT→MUT 1,230 of 4,655 against 2 of 293).
  - This fits a mapping-quality bias against the ALT allele at this locus, not noise entering grouping. It is a post-hoc reading; no pass bar was set.

## For report (A)

The report describes v2 (and v3, v3-ub) at MAPQ 20.

- **What it should say:** the MAPQ limit is immaterial at 7 of 8 patients and at every SNV target, but at **PALM11E T1** MAPQ 20 removes ALT-rich reads (+40 % reads at MAPQ ≥ 10), and v2's tumour MUT calls there rise 2.5×.
- **Why it matters:** this target is already flagged in the report: v1 MUT 2,453, v3 NA everywhere.
- **A possible follow-up, not decided here:** a per-target MAPQ setting, or a re-call of PALM11E T1 at MAPQ ≥ 10 under v3 / v3-ub. That is pipeline work, out of scope for this map.

## Where things are

- **HPC:** `/beegfs/scratch/ieo6129/scmseq/q165_mapq/`. Patient data stays there.
  - `out/<S>/`: `counts_m<m>.csv.gz`, `<S>_m<m>.csv`, `<S>_m<m>_targets.csv`, `reads/part-*.pkl.gz`, `summary.json`, `check_m20.json`.
  - `out/collect/`: aggregate tables.
  - `logs/`
- **Jobs:** mocks 10014565, 10015606, 10020789 (validation); full runs 10022350–57; collect 10025066.
- **Scripts:** [`mapq-limit/`](mapq-limit/) (`mapq165.py`, `mapq165.sbatch`, `check165.py`, `compare165.py`, `collect165.sbatch`).
