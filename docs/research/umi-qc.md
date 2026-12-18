# UMI-layer QC: frozen catalogue metrics (#112, map #106)

Aggregate numbers only; targets as T1…Tn. Definitions: [`qc-catalogue.md` @ f10195c](https://github.com/dimadatascience/NanoGen/blob/f10195c718603dee0dfb5a403933ac0650201549/docs/research/qc-catalogue.md) §1–§2 and C6 of §3, amended at `70a71bd` (target-class key, SHA-256 checked at run time).

- **Code:** `docs/research/umi-qc/` on this branch, run at `8926076` (scripts md5-identical on the HPC). Implementation choices are listed in its [README](umi-qc/README.md).
- **Outputs:** HPC `q112_umiqc/out/full/<S>/` per patient, and `out/full/collect/` (alarms, flags, noise floor, checks). README section "ticket 112".

## Inputs and checks

- **Input:** the read-level dump of #110, all 8 pool patients. v1 = ladder S0 units (BX × chr × 100 bp window, units below `min_reads` kept and flagged). v2 = genotype-v3 grouping, shared by v2, v3 and v3-ub.
- **Short-read anchor (U2):** short-read UMIs exported from `molecule_info.h5` for the 5 PALM patients (#108).
- **Compartments:** QC cells (tumour, negative-control, ambiguous), as in #113.
- **CIs:** paired cell bootstrap, B = 1000, cells resampled within patient × compartment. Cross-cell nulls use 200 draws for the point estimate and are redrawn once inside each resample.
- **Fixed weights:** each target's v1-covered pairs, as #113.
- **Self-checks** (asserted at run time, all 8 patients):
  - v2 class re-derived from per-read counts = the dump's `v2_class` in every cluster (e.g. PALM08E 310,938 / 310,938).
  - The U6 re-clustering code = `umi_grouping.cluster_umis` in 1,500 / 1,500 sampled bundles per patient.
  - main's `consensus_on_umi` re-run on each unit = the dump's v1 class (PALM08E 125,961 / 125,961).
- **δ_noise for v1:** PALM14E dumps with umi_tools hash seed 0 and seed 1, same resamples. Values:
  - U8 reads per molecule: 0.04 (SNV) and 0.22 (indel).
  - U2 v1 over-merge: < 0.0001.
  - C6 (all-target negative-control cells): 0.
  - U3 cannot be measured (PALM14E has no myeloid-restricted target), so its v1 alarm uses δ_stated 0.02.
  - v2 is identical between the seed dumps (δ_noise 0).

## Headline flags (fired in ≥ 2 evaluable patients, or in PALM14E alone)

| Alarm | Version | Fired / evaluable | Flag |
|---|---|---|---|
| U1 over-split: v2 excess over the cross-cell null > 0.02 | v2 | 0/8 | no |
| U2 over-split: v2 fraction > 0.10 | v2 | 0/5 | no |
| U2 over-merge: (v2 − v1) − allowance > 0.02 | v2 vs v1 | 0/5 | no |
| U3 allele purity at SNVs: excess over reference > 0.02 | v1 | 2/4 (PALM11E, PALM21E) | **yes** |
| U3 allele purity at SNVs | v2 | 1/1 (PALM21E) | no |
| U6 cluster diameter > 4: v2 excess over chance > 0.01, headline strata | v2 | 4/4 (AML4, AML5, PALM14E indel, sAML1) | **yes** |
| C6 indel own-ALT − strict-ALT > 0.02 | v1 | 0/2 | no |
| C6 | v2 | 0/0 (no patient has ≥ 1,000 negative-control v2 molecules at myeloid-restricted indels) | not evaluable |

**No over-merge guard evaluable:** AML5 indel (110 v2 clusters).

### Per-metric outcome against the pre-stated expectation

| Metric | Expected | Outcome |
|---|---|---|
| **U1** (headline) | v1 excess over the null; v2 excess ≈ 0 | **As expected.** v2 excess −0.001 to 0.012 in every evaluable stratum, all CIs below 0.02. v1 excess 0.28 to 0.63 (cross-bundle duplicates). The deficit (lower bound on the chance-merge cost) is positive in one stratum only: PALM11E indel, 0.0012 [0.0003, 0.0022]. |
| **U2** (headline, PALM) | Over-split v2 < v1; over-merge v2 ≥ v1 | **As expected.** v2 over-split 0.001 to 0.022 against v1 0.79 to 0.93. v2 over-merge 0.0008 to 0.016 against v1 ≈ 0; the allowance is ≤ 0.002. The highest is PALM08E SNV, (v2 − v1) − allowance = 0.025 [0.016, 0.034]: CI not wholly above 0.02, so no alarm. Unique-match rate: v2 0.011 to 0.49, v1 0.046 to 0.52. |
| **U3** (headline SNV, supporting indel) | At or near the reference, both versions | **Alarm** (v1 flagged; v2 fires in its only evaluable patient). Read next to two facts, below. |
| **U6** (headline where U2's over-merge arm is not evaluable) | v2 ≈ chance | **Alarm.** Observed v2 clusters with diameter > 4: 0.009 to 0.064. The chance-collision rate is ≤ 0.01. The supporting strata (where U2 reaches) fire too (7/8). v1's maximum diameter is 2 everywhere, as built. |
| U9 (supporting, emulation check) | Clearly > 0 | **As expected.** 0.055 to 0.48 of v2 clusters span ≥ 2 v1 units (0/13). |
| U8 (supporting) | v2 reads per molecule ≥ v1 | **As expected.** v2 − v1 = +3 to +151 reads per molecule (0/13). |
| U4, U7, U5 | Exploratory | U4: within-cluster SD of 3′ ends is larger for v2 than for v1 in every stratum (the comparison is biased, as the catalogue notes). U7: 1 to 6 % of raw UBs at a target occur in ≥ 2 cells; strand-mixed clusters v1 4–20 %, v2 4–36 %. U5 (PALM14E): v2 molecules per bundle 2.72 / 3.00 / 3.32 / 3.63 at 25 / 50 / 75 / 100 % of reads, so not saturated. |
| **C6** (headline, indels) | Own − strict ≈ 0 | **As expected** where evaluable: v1 0.000 in PALM08E and PALM21E. Tumour cells, all indel targets: v1 0.000 everywhere, v2 ≤ 0.0004. The tolerant ALT definitions add no MUT labels beyond strict ALT. |

## Reading the two flags (descriptive; no verdict)

**U3.** The excess allele mixing in cells carrying both alleles is about the same under v1 and v2 wherever both are computed:

| Stratum | v1 | v2 |
|---|---|---|
| PALM08E SNV | 0.131 | 0.132 |
| PALM11E SNV | 0.128 | 0.110 |
| PALM21E SNV | 0.238 | 0.247 |

v1 units cannot join UMIs more than one edit apart. Equal mixing under both groupings therefore points to a source upstream of UMI grouping, such as chimeric or barcode-swapped reads, not to v2 over-merging.

The reference arm is also not error-only in two patients. Negative-control clusters at myeloid-restricted SNV targets are mixed in 0.26–0.36 of clusters in PALM21E and 0.58–0.71 in PALM07E, against ≤ 0.13 elsewhere. That breaks the catalogue's assumption that only errors mix alleles there. The likely causes are a target present in negative-control cells, or a site artefact. Worth a look per target before U3 enters report (A).

**U6.** The observed side counts every wide v2 cluster, including a single molecule whose ONT UMI errors chain past 4 edits. The chance side counts only collisions between different molecules. Where the short-read anchor can see over-merging (U2, 5 PALM patients), it finds almost none: v2 over-merge ≤ 0.016, all alarms quiet. So the U6 excess, which runs from 1 to 6 points of clusters, most plausibly reflects within-molecule error chains. In AML4, AML5 and sAML1 U6 is the only over-merge guard, so the question stays open there.

## Not evaluable, and why

- PALM14E has no myeloid-restricted target, so there is no U3 reference arm and no C6 stratum.
- U2 is PALM-only.
- C6 needs ≥ 1,000 negative-control molecules at myeloid-restricted indels. Only PALM08E and PALM21E reach this, and only for v1: in those two strata v2 has 8–11× fewer molecules than v1.
- U3 indel: only PALM08E and PALM21E have myeloid-restricted indel references.
- **v1 U1 bootstrap CIs sit below their point estimates.** Resampled donor pools concentrate v1's split duplicates and inflate the null. There is no v1 alarm on U1, and v2's CIs cover their point estimates.

## Resources

- **Mocks** (150 cells): ≤ 1.7 GB, ≤ 2 min.
- **Full-size timing runs** (B = 50): PALM08E 14.3 GB, 29 min.
- **Full runs:** `short` partition, niced, 1 job per patient.

| Patient | Wall time | Peak memory |
|---|---|---|
| PALM08E | 2 h 51 min | 13.3 GB |
| PALM11E | 1 h 46 min | 7.2 GB |
| sAML1 | 52 min | 4.7 GB |
| AML4 | 43 min | 2.9 GB |
| PALM14E (including the seed-pair pass and U5) | 42 min | 8.6 GB |
| PALM21E | 20 min | 4.1 GB |
| PALM07E | 16 min | 3.3 GB |
| AML5 | 8 min | 2.0 GB |

The time goes to the cross-cell nulls (1,200 draws each, serial). Parallelising them over targets and resample blocks is the obvious speed-up for any re-run.
