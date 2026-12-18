# Non-clonal driver mutations: genotype–phenotype in tumour cells — summary

Design: [`design.md`](design.md), committed in `15d3fba` before any DE result existed. Aggregate tables:
[`tables/`](tables) and [`elig.tsv`](elig.tsv). Gene-level results, set names per run and plots stay on HPC
(`qgp_nonclonal/private/`, mode 750). Targets appear as T-ids only.

## In short

- **No target meets the pre-specified bar.** The bar is WT = m = 0 and k ≥ 9, with ≥ 30 cells per group.
  The largest WT group at k ≥ 9 is 24 cells (sAML1 T8). The confirmatory analysis had nothing to test.
- **The declared exploratory tier** (WT at k ≥ 5) ran on PALM11E T3, sAML1 T8 and sAML1 T1.
  - **DE:** 0 genes at empirical FDR ≤ 0.10 in every run: primary, v3-ub, depth-matched, and MAST (BH ≤ 0.10).
  - **Enrichment:** the few fgsea hits are no more frequent than in random splits of the same cells.
- **Replication of PALM11E T3 vs sAML1 T8:** none. Spearman ρ of the gene statistics is −0.005 (permutation
  p 0.76), and no set is significant in both.
- **Every target is underpowered.** A 2-fold change in a well-expressed gene is detected with 41 %
  (PALM11E T3), 8 % (sAML1 T8) and 6 % (sAML1 T1) power. Absence of DEGs is therefore uninformative.
- **The one robust difference is composition.** MUT and WT cells sit in different clusters at every target
  (permutation p ≤ 0.0002). It is confounded with the depth needed for a WT call; in PALM11E it survives
  depth matching (p 0.0075).

## 1. Eligibility and group sizes (stage 1, v3, tumour cells)

| target | type | CCF (source) | v3 null | MUT | WT k≥2 | k≥3 | k≥5 | k≥9 | eligible (k≥9) | exploratory (k≥5) |
|---|---|---|---|---|---|---|---|---|---|---|
| PALM11E T3 | SNV | 0.51 (copy-aware) | flagged: 12 negative molecules | 125 | 328 | 216 | 84 | 18 | no | yes |
| sAML1 T8 | SNV | 0.53 (copy-aware) | flagged: c_s 0.27 | 78 | 595 | 332 | 122 | 24 | no | yes |
| sAML1 T1 | SNV | 0.51 (copy-aware) | c_s 0.05 | 131 | 152 | 92 | 30 | 1 | no | yes (WT = 30) |
| PALM21E T7 | indel | 1.13 (descriptive) | c_s 0.02 | 72 | 54 | 30 | 11 | 0 | no | no: indel, WT 11 |
| PALM07E T3 | SNV | 0.91 [0.72, 1.12] | c_s 0.04 | 81 | 33 | 10 | 2 | 0 | no | no: WT 2 |

Where each CCF comes from:

- **Copy-aware:** the WES table (`q95`).
- **PALM21E: descriptive only.** It has no copy-aware CCF, and the lab sheet records only a tetraploid
  karyotype. The value 1.13 uses VAF, DRAGEN purity and DRAGEN CN 3 with multiplicity 1, which doesn't
  support non-clonality.
- **PALM07E and PALM21E `clonal_frozen`:** FALSE at every target only because both were frozen as "no WES".

**v3-ub sensitivity, MUT counts:** PALM11E T3 60, sAML1 T8 47, sAML1 T1 54. WT groups are unchanged.

No other non-clonal driver target has ≥ 30 MUT tumour cells. All 84 target rows are in `elig.tsv`.

**Why the WT group is so small.** MUT cells carry a median of 1–3 target molecules. A confident WT call
needs many WT molecules, so at most 1.7 % of covered tumour cells are WT at k ≥ 9. The rule also selects
cells for high target-gene expression: the median target depth is 3 / 3 / 1 molecules in MUT vs 6 in WT
at k ≥ 5.

## 2. Power (stage 2, before DE)

Power is the fraction of spiked genes recovered at empirical q ≤ 0.10. Labels were permuted within
cluster × depth bin, spikes were added by binomial thinning, and each figure is the mean of 3 replicates.
Source: `tables/agg_power_sim.tsv`.

| target | MUT / WT | log2FC 1: high / mid / low tier | log2FC 1.58: high / mid / low |
|---|---|---|---|
| PALM11E T3 | 125 / 84 | 0.41 / 0.04 / 0.01 | 0.79 / 0.20 / 0.05 |
| sAML1 T8 | 78 / 122 | 0.08 / 0.01 / 0.00 | 0.34 / 0.03 / 0.01 |
| sAML1 T1 | 131 / 30 | 0.06 / 0.00 / 0.00 | 0.16 / 0.00 / 0.00 |

**Underpowered: all three.** Only PALM11E T3 reaches ≈ 80 %, and only for a 3-fold change in the top
expression tertile. The depth covariate inflates the genotype variance 1.8× / 3.5× / 2.3×. At the
k ≥ 9 bar, the targets that were dropped would have had far less power still.

## 3. Balance and composition (exploratory tier)

Source: `tables/agg_de_summary.tsv` and `tables/agg_composition.tsv`.

| target | SMD log nCount | SMD CDR | SMD target expr | SMD log depth | cluster χ² p (perm) | max cluster share diff | cell-type p | depth-matched cluster p |
|---|---|---|---|---|---|---|---|---|
| PALM11E T3 | 0.02 | −0.03 | 0.12 | −1.60 | 0.0002 | 0.12 | 0.81 | 0.0075 (36 / 84) |
| sAML1 T8 | 0.00 | 0.03 | −0.95 | −1.52 | 0.0001 | 0.43 | 0.002 (0.23 shift HSC_MPP ↔ early myeloid) | not run (22 MUT) |
| sAML1 T1 | 0.07 | −0.04 | 0.33 | −2.88 | 0.0001 | 0.44 | 1.0 | not run (13 MUT) |

- **Library size and detected genes are balanced** (|SMD| < 0.1). The pre-specified nCount-matched
  sensitivity was therefore not triggered.
- **Nanopore depth is not balanced, by construction.** In sAML1 T8, MUT cells also express the target gene
  much less in short reads (SMD −0.95).
- **Reading the composition difference.** It is a real feature of the groups, but at k ≥ 5 it can't be
  separated from "cells that express the target highly". Only PALM11E keeps a difference after depth
  matching.

## 4. Differential expression (exploratory tier)

| target · run | MUT / WT | DEG q ≤ 0.10 | min q | van Elteren DEG | MAST BH ≤ 0.10 | ρ(t, MAST z) | GO BP padj ≤ 0.05 | Hallmark padj ≤ 0.05 |
|---|---|---|---|---|---|---|---|---|
| PALM11E T3 primary | 125 / 84 | 0 | 0.62 | 1 | 0 | 0.60 | 0 | 1 |
| PALM11E T3 v3-ub | 60 / 84 | 0 | 0.56 | 0 | – | – | 1 | 0 |
| PALM11E T3 depth-matched | 36 / 84 | 0 | 0.97 | 0 | – | – | 0 | 0 |
| sAML1 T8 primary | 78 / 122 | 0 | 0.30 | 5 | 0 | 0.61 | 2 | 0 |
| sAML1 T8 v3-ub | 47 / 122 | 0 | 0.33 | 0 | – | – | 1 | 0 |
| sAML1 T1 primary | 131 / 30 | 0 | 0.87 | 0 | 0 | 0.57 | 0 | 0 |
| sAML1 T1 v3-ub | 54 / 30 | 0 | 0.47 | 0 | – | – | 0 | 0 |
| **Random splits, 15 runs (5 per target)** | same sizes | 0 in all | 0.19–0.99 | 0 in all | – | – | **0–9** | **0–3** |

- **ORA was not run.** No target reached 20 DEGs.
- **The van Elteren hits are not adjusted.** The 5 hits at sAML1 T8 come from the secondary test, which has
  no depth or target-expression adjustment. They are not supported by the primary test or by MAST.
- **The primary and MAST statistics agree only moderately** (ρ 0.57–0.61; top-100 overlap 3–20). That is
  what tests at the noise floor look like.

**Enrichment hits.** These are the sets at fgsea padj ≤ 0.05, with the label-permutation p in brackets:

- **PALM11E T3:** HALLMARK_PEROXISOME, down (0.006). Under v3-ub instead: "neuron migration", up (0.001).
  Neither appears in the other call version.
- **sAML1 T8:** "cytoplasmic translation" (GO:0002181), up, NES 2.7, padj 10⁻¹¹ (0.001; v3-ub 0.004). Also
  "regulation of actin filament polymerization", down (0.001).

**Post hoc, the sAML1 T8 ribosomal set does not clear the negative control** (`tables/posthoc_go0002181.tsv`):

- The same set is the top set in 4 of the 15 random splits. Its fgsea padj there reaches 10⁻¹⁴, and in one
  split (sAML1 T1 #4) its label-permutation p is 0.001.
- Every negative-control run has some GO BP set at a label-permutation p ≤ 0.002 (the floor is 0.001).
- fgsea's padj is therefore not usable for this co-expressed module. The label-permutation p is better
  calibrated but uncorrected for ≈ 3,200 sets.
- In sAML1 T8 the set lines up with the HSC_MPP ↔ early-myeloid composition shift, the lower target
  expression of MUT cells, and a flagged null (c_s 0.27).
- **Status: a hypothesis at most,** not a finding.

## 5. Replication: PALM11E T3 vs sAML1 T8

Source: `tables/agg_replication_*.tsv`.

- **Gene statistics:** Spearman ρ = −0.005 over 6,637 shared genes. The permutation p is 0.76 (null SD 0.017).
- **Sign concordance, top 100 genes:** 0.58 in PALM11E's top 100 (permutation p 0.09) and 0.45 in sAML1's.
- **Sets:** none is significant in both patients.
  - GO BP: the top-20 lists share 0 sets (0.13 expected). The NES correlation over 3,142 sets is 0.06.
  - Hallmark: the top-20 lists share 10 of 45 sets (8.9 expected by chance). The NES correlation is 0.29,
    with no permutation null computed.
- **No replication.** Both arms are underpowered (§2), so this doesn't rule out a shared effect.

## 6. What would make this testable

- **WT depth.** Doubling enrichment depth at these targets, or genotyping from short-read and nanopore
  reads together, would raise the WT group at k ≥ 9 above 30.
- **Patients.** Several patients with the same non-clonal driver would allow pseudobulk with patient
  replicates. Single-cell tests within one patient can't separate genotype from subclone-specific state.
- **Calls.** Per-cell MUT labels at flagged-null targets (PALM11E T3, sAML1 T8) are outside v3's validated
  use (clone fractions from clonal calls). A grouping variable needs per-cell precision, which hasn't been
  established there.

## Provenance

- **Commits.** The design was committed (`15d3fba`) before DE was run. After that commit, the only code change
  was a bug fix in `enrich` (gene sets restricted to each run's own gene universe): the first DE job
  failed at its second run. The primary runs gave identical numbers in both jobs.
- **HPC folder:** `qgp_nonclonal/`. Scripts: `elig.py` (v3 image), `cluster.R`, `power.R`, `de.R` and
  `collect.R` (report image R 4.3.1 / Bioc 3.17, plus a side library with MAST and msigdbr).
- **Jobs:** 10024425 (eligibility), 10024817 (clusters), 10025007 (power), 10025313 (DE),
  and the collect job.
- **Seeds:** clustering 20261218; permutations 1 (primary) and 5001–5005 (negative controls); power 1001–1003.
