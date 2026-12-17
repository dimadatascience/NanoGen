# QC catalogue: UMI collapse and genotyping (frozen before any number is computed)

Ticket: dimadatascience/NanoGen#107, map #106. Status: **FROZEN** (grilling rounds 1–5 settled on 2026-12-16, each round checked by three independent reviewers). Once frozen, this file is cited by commit SHA and never edited; any later change is a new, dated amendment section with its own SHA.

Privacy: aggregates only, targets as T1…Tn, no gene names, barcodes, UMI sequences or patient paths. The T# → target-class and T# → variant-class keys live only in the HPC README; their SHA-256 is cited below.

## 1. Rules that apply to every metric

**Tiers.**

- **Headline**: pre-stated direction, reference, effect size δ and alarm. Shown in the report summary.
- **Supporting**: pre-stated direction. Alarm when the 95 % CI lies wholly on the reversed side of zero (or of the reference). Shown in the body.
- **Exploratory**: no alarm. Appendix only.
- **Decision input**: defined and computed for the k_min ticket (#114). No direction, no alarm.

Every alarm is a **flag to investigate, not a verdict**. This catalogue sets no pass bar and does not re-adjudicate the frozen confirmation verdict.

No headline or supporting metric is defined conditional on k_min. Where an object is both a decision input and a metric (for example C4), its alarm does not depend on k.

**References.** Every numeric alarm compares against a reference, never a bare absolute: (a) a null, (b) the other version (better direction stated here), or (c) an external truth. Metrics without one are supporting or exploratory.

**CI method.** A paired cluster bootstrap, 1 000 resamples, resampling **cells** within a patient × stratum, with compartment as a stratum. Versions are compared on the same resample. Fixed weights are taken once from the full data, never re-estimated per resample. Where a metric uses the cross-cell null, the null is redrawn once inside each resample from the resampled cells, excluding bootstrap copies of the focal cell from the donor pool; the 200-draw null gives the point estimate only. Ratio CIs are built on the log scale. Two-sided 95 % percentile intervals; one-sided alarms use the corresponding 97.5 % bound.

**Base quality.** U3 and C6 apply one rule to both versions: base quality ≥ 20 at the site, or at the indel anchor base (v1 ran bam-readcount with `-b 20` at indels, v3 with `-b 0`).

**Effect size.** An alarm fires when the CI lies wholly past δ. The δ used is max(δ_stated, δ_noise), where δ_noise is the run-to-run noise floor for that quantity. **UMI layer**: δ_noise = 0, because grouping is deterministic on a fixed BAM, unless a repeat dump shows non-determinism. **Call layer**: the PALM14E run-to-run drift starts in BLAZE, upstream of the canonical BAMs, and then passes through v1's umi_tools grouping; v2 grouping is deterministic and v3-ub is a deterministic re-call. So δ_noise is **measured, not converted**: v1 (`main`) is run **twice** on the PALM14E canonical BAM (#109), every call-layer metric is computed on that run pair as if the two runs were two versions, per compartment × class, and its 97.5 % bound is δ_noise for comparisons involving v1. Comparisons between v3 and v3-ub use δ_noise = 0. Ratio alarms (C1 selectivity, C2, C10 a) use δ_stated only.

**Unit and strata.** The counting unit is the patient. Within a patient, metrics are computed per **variant class** (SNV, indel), and call-layer metrics also per **clonal / non-clonal** target. Within a stratum, the estimate is target-stratified with **fixed weights** (each target's v1 coverage), computed on cell × target pairs covered in **both** versions compared. The unrestricted (natural-weight, all-covered) estimate is shown as supporting. Per-target tables are produced for every patient (supporting / appendix). No pooling across patients, except a forest display.

**Evaluability.** Each metric states a minimum. Below it the patient × stratum is **not evaluable**, which is distinct from "no alarm".

**Flag rule.** A headline metric is flagged in the summary when its alarm fires in ≥ 2 of the n evaluable patients, or in PALM14E alone (labelled "PALM14E-only"). Counts are shown as fired / evaluable. Each named alarm of a metric (for example U2 over-split vs over-merge, C1 MUT→WT vs selectivity, and each version transition) is counted separately. Per-target alarms are shown but do not count.

**Target classes.** Fixed now, before per-target rates are seen:

- **Lymphoid-plausible**: a target in the canonical clonal-haematopoiesis epigenetic-regulator gene class, or whose mutation is placed early (WES CCF ≥ 0.9, or documented clinical evidence of clonal haematopoiesis).
- **Myeloid-restricted**: every other target.

False-MUT metrics in negative-control cells use myeloid-restricted targets only; the lymphoid-plausible equivalent is exploratory.

The key file (T# → target class, T# → variant class, and the enumerated gene list of the clonal-haematopoiesis epigenetic-regulator class) is built mechanically from this rule on the HPC **before any metric is computed**, by the task "Target-class key for the QC catalogue". Its SHA-256 is then recorded here in a dated amendment, the only amendment this freeze anticipates. No per-target rate may be looked at before that amendment exists.

**Versions.** UMI layer: v1 (ladder S0 emulation, rebuilt from read level: BX × chr × 100 bp window, all q ≥ 20 records, `min_reads` = 2 as in `main:nextflow.config`; units with fewer records are kept and flagged, not deleted) against v2 grouping (shared by v2, v3, v3-ub). Call layer: v1 (real `main` runs on the canonical BAMs), v3 (q79), v3-ub (q94, a re-call from the q79 v3 counts).

**Clonal target.** The WES-clonal set frozen for the confirmation (bulk WES CCF ≥ 0.8, from #77 / #87; criterion in `e6f629f` §6.1): exactly the 41 targets of the `CLONAL` dict in `c637110:docs/research/confirmation-score/common89.py`, across 6 patients, including targets outside the calibration pool. PALM07E and PALM21E have none (their WES arrived after the freeze), so their clonal-target metrics are not evaluable; any later analysis of them is exploratory. AML4's clonal targets are under-covered (≤ 19 covered tumour cells), so they fail the evaluability minimums below.

**Frozen numbers are quoted, never recomputed** (confirmation verdict, `c637110`): pooled held-out O/E for v3 **1.66** (fail, p 0.0002) and v3-ub **0.63** (pass, p 1.00), seed medians over the 20 pre-registered seeds, on the verdict's own target set; v3-ub tumour-call loss 11.2 %.

## 2. UMI layer

| ID | Tier | Definition | Reference | Expected direction | δ / alarm | Evaluable when |
|---|---|---|---|---|---|---|
| U1 | Headline (over-split only) | A UMI is a cluster representative: the v1 unit's BX, or the v2 seed UB. For each UMI, the Levenshtein distance (0–4, ≥ 5 pooled) to its nearest other UMI in the same cell × target, split into substitution-only vs shift edits. Statistic: fraction of UMIs whose nearest neighbour is at LD 1–2. | **Size-matched cross-cell null**: per cell, the same number of UMIs drawn from other cells at the same target; LD-0 cross-cell matches excluded (they belong to U7). 200 draws. | v1: excess over the null (cross-bundle duplicates). v2: excess close to 0. v2 can leave LD ≤ 2 pairs unmerged (the absorb rule needs n_a ≥ 2·n_b − 1, or n_b ≤ 3 with n_a ≥ n_b), so the excess is informative. | **Over-split**: v2 excess > 0.02. The deficit (null − observed) is **not alarmed**: it is reported as a **lower bound on the chance-merge cost** (chance pairs merged minus error pairs left unmerged). | ≥ 50 cells with ≥ 5 UMIs at the target, per patient × class |
| U2 | Headline (PALM only) | Long-read clusters mapped to short-read UMIs of the same cell × gene, unique matches only. **Over-split**: fraction of matched short-read UMIs hit by ≥ 2 clusters. **Over-merge**: fraction of clusters spanning ≥ 2 short-read UMIs. Computed on the **same set** of short-read UMIs for both versions; each version's unique-match rate reported. | External truth (short-read anchor) and the other version | Over-split: v2 < v1. Over-merge: v2 ≥ v1. | **Over-split**: v2 over-split > 0.10. **Over-merge** (one-sided): (v2 − v1) − allowance > 0.02, where the allowance is the fraction of clusters spanning ≥ 2 short-read UMIs after applying v2's own merge rule (LD ≤ 2 plus the absorb ratio) to the uniquely matched short-read UMIs of each cell × target bundle. | ≥ 200 uniquely matched short-read UMIs per patient × class; over-merge arm only at targets with median ≥ 2 short-read UMIs per cell × gene (#108 table) |
| U3 | Headline at SNVs; supporting at indels | Among clusters with ≥ 3 usable reads at the site, the fraction whose minority-allele read fraction min(r, a) / (r + a + o) is ≥ 0.2, with r, a, o counted by **strict match** (`entry == alt`, insertion reads on the anchor handled as in `count_consensus.allele_counts`; a new function, since `allele_counts` has no strict mode) on both versions' units, with the tolerant v3 rule as a sensitivity column, by cluster-size bin (3–4, 5–9, ≥ 10 reads). All such clusters, labelled or discarded (mixed or not); sub-n_min clusters (r + a + o < 3) are excluded by construction. **Cell set**: cells with ≥ 2 REF and ≥ 2 ALT reads at the target (read-level, grouping-independent), the same cells for both versions. | Same statistic in clusters from **all covered negative-control cells** (no allele requirement) at myeloid-restricted targets (only errors mix alleles there), **reweighted to the test arm's exact cluster-size distribution**; sizes above 20 reads, or any size with < 20 reference clusters, pooled | At or near the reference for both versions | Excess over reference > 0.02 | ≥ 1 000 clusters in each arm, per patient × class |
| U6 | Headline **wherever U2's over-merge arm is not evaluable** for the patient × class, and on the targets that arm does not reach; otherwise supporting. A stratum where neither is evaluable prints "no over-merge guard evaluable", never a blank | Cluster diameter (maximum pairwise LD within a cluster). Statistic: fraction of clusters with diameter > 4 (= 2 × the v2 merge radius, so it needs transitive chaining; v1 diameter ≤ 2 by construction). Giant clusters are descriptive only. | Chance-collision rate: the same statistic after clustering the size-matched cross-cell null at the same UMI density | v2 close to the chance rate | Excess over chance > 0.01 | ≥ 500 clusters per patient × class |
| U9 | Supporting (labelled "v1 double-count / emulation check") | Fraction of v2 clusters whose reads fall in ≥ 2 v1 units. Secondary and supplementary records included as v1 counts them. | — | Clearly > 0 | CI wholly ≤ 0 | ≥ 500 clusters |
| U4 | Exploratory | 3′-end coherence: within-cluster SD of read 3′ ends; v2 against v1 units. No direction: v1's 100 bp window and per-position UMI correction both censor its spread, so the cross-version comparison is biased | — | — | — | — |
| U7 | Exploratory | Same UMI at the same target in ≥ 2 cells (barcode swap / chimera rate), and strand-mixed clusters. Fixed before grouping, so equal across versions by design | — | — | — | — |
| U8 | Supporting | Reads per molecule and the class split, all on one definition (usable reads at the site). v2 classes: WT / MUT / OTH / discarded (with mixed flag) / sub-n_min / in bundle but absent from the site pileup. v1 classes: WT / MUT / MIS / unlabelled / below `min_reads` | Other version | v2 reads per molecule ≥ v1 | CI wholly reversed | ≥ 500 clusters |
| U5 | Exploratory (PALM14E only) | Depth saturation: molecules per cell × target after downsampling reads to 25 / 50 / 75 % | — | — | — | — |

## 3. Call layer

| ID | Tier | Definition | Reference | Expected direction | δ / alarm | Evaluable when |
|---|---|---|---|---|---|---|
| C1 | Headline | Transition matrix v1→v3→v3-ub per compartment (tumour, negative-control, ambiguous), MUT→WT kept separate from MUT→NA. **Removal rate** = MUT→(WT or NA) ÷ the earlier version's MUT calls, per compartment, for each of v1→v3 and v3→v3-ub. **Removal selectivity**: negative-control removal rate ÷ tumour removal rate. | Other version | Removal concentrated in negative-control cells; tumour MUT→WT at clonal targets small, largest under v3-ub | **Tumour MUT→WT at clonal targets** (one-sided): rate > 0.02 of the earlier version's tumour MUT calls. **Selectivity**: CI wholly < 2 | ≥ 100 tumour MUT calls at clonal targets in the earlier version, per patient × class; selectivity arm also ≥ 30 negative-control MUT calls in the earlier version |
| C2 | Headline | **Cross-target odds ratio**: for tumour MUT calls at a clonal target, lost vs retained between two versions, the odds of being MUT vs WT at another clonal target of the same cell. Restricted to cells with a non-NA call at that other target, its call fixed at v1. Mantel–Haenszel across bins of n = m + k **at the other target** (1, 2, 3–4, ≥ 5) | Internal truth: retained calls | OR ≤ 1 | MH OR CI wholly > 1.5 | ≥ 2 clonal targets and ≥ 30 lost calls with a non-NA call at the other target, per patient |
| C6 | Headline, **indels only** (at SNVs both versions' own rule already is a strict match, so the metric is 0 by construction) | In negative-control cells at myeloid-restricted indel targets: the rate of molecules labelled MUT by the version's **own ALT definition and label rule** (v1: substring match, max entry, count shortcuts; v3: tolerant `indel_matches`), minus the rate when **strict ALT** (`entry == alt`) is fed through the same version's label rule. Tumour distribution shown alongside. Raw indel ALT fractions are never compared across versions. | Strict-ALT rate under the same label rule | Own − strict close to 0 | Own − strict > 0.02 | ≥ 1 000 negative-control molecules per patient |
| C7 | Headline | **Mixture ML clone fraction π** (k-free) per clonal target, on per-cell (m, n = m + k) in tumour cells, each version's counts. Mutant component: beta-binomial with mean a_t; WT component: Bin(n, ε_t). π and a_t (with its overdispersion) are fitted **jointly** by ML. ε_t is fixed from negative-control cells at **myeloid-restricted** targets (MUT ÷ (WT + MUT)); at lymphoid-plausible targets it is P_s plus the pooled myeloid c_s, with the negatives-based ε as a sensitivity column. π is **not identifiable** when its profile-likelihood 95 % CI is wider than 0.3. PALM14E T3–T5 flagged unstable (6–9 negative UMIs). | External truth (WES) | Tracks CCF | π CI wholly outside [CCF_lo − 0.15, CCF_hi + 0.15] | WES exists, CCF CI half-width < 0.15, ≥ 100 covered tumour cells, π identifiable |
| C10 | Headline | (a) Per class, (Σ negative-cell MUT UMIs ÷ Σ negative-cell UMIs) ÷ (Σ tumour-cell MUT UMIs ÷ Σ tumour-cell UMIs), ratios of pooled sums over the class's targets, from each version's own counts; then the lymphoid-plausible ÷ myeloid-restricted class ratio. Zero convention: 0 in the denominator with a positive numerator gives ∞; 0/0 gives 1. c_s quoted for v3/v3-ub only. (b) Tumour MUT→WT/NA rate v3→v3-ub, lymphoid-plausible minus myeloid-restricted. | Target-class contrast | No excess at lymphoid-plausible targets | (a) class ratio CI wholly > 2; (b) excess > 0.05 | ≥ 1 target in each class, ≥ 200 negative-control UMIs per class, ≥ 50 tumour MUT calls per class |
| C3 | Supporting | Model-based sensitivity at clonal targets: P(MUT call \| het cell, n) under the fitted a, averaged over observed n | — | v3 ≥ v3-ub | CI wholly reversed | ≥ 100 covered tumour cells at clonal targets |
| C4 | Supporting (also a decision input) | Per-target allele fraction a_t: **the a_t of the C7 joint fit** (mutant cells only, not all tumour cells), on n = m + k UMIs (OTH excluded), each version's counts (v3 = v3-ub); k-free. The same a_t feeds C3, D2 and the tolerance referent | — | Near 0.5 for heterozygous targets | CI wholly outside 0.25–0.75 (flag allelic imbalance) | ≥ 100 tumour cells with ≥ 3 UMIs |
| C5 | Supporting | NA decomposition, reasons shared by v1 and v3: (i) no covering unit; (ii) covered but m + k = 0 (sub-n_min, discarded, OTH/MIS-only); (iii) m = 0, k = 1; (iv) 0.1 ≤ p < 0.9. Per version | Other version | v3-ub NA ≥ v3 NA | CI wholly reversed | ≥ 500 cell × target pairs |
| C7s | Supporting | Call-based clone fraction under each version's own coded WT rule, against WES CCF; downward bias from the asymmetric MUT/WT thresholds stated | External truth | Below CCF | CI wholly above CCF | As C7 |
| C1u | Supporting | All-target tumour MUT→WT rate, v1→v3 and v3→v3-ub, for the patients with no evaluable clonal target (PALM07E, PALM21E, AML4) | Other version | Small | CI wholly reversed (rate > 0) | ≥ 100 tumour MUT calls in the earlier version |
| C8 | Supporting | Coverage per target: UMIs per covered cell, fraction of cells covered | Other version | v2-family ≤ v1 UMI counts (v1 double-counts) | CI wholly reversed | — |
| C9 | Exploratory (labelled "blind to contamination") | ε from OTH reads per target. No direction | — | — | — | — |
| C11 | Supporting | Coverage-matched empirical FDR, myeloid-restricted targets on both sides: FDR = Σ_b (negative-control MUT-call rate_b × tumour covered pairs_b) ÷ tumour MUT calls, over n = m + k bins 1 / 2 / 3–4 / 5–9 / ≥ 10. A bin with < 50 negative-control pairs is merged into its lower neighbour; the merges are fixed once on the full v1 data and reused for every version and resample | Other version | v3-ub ≤ v3 ≤ v1 | CI wholly reversed | ≥ 200 negative-control covered pairs |
| C12 | Supporting | Plain false-MUT rate (MUT calls ÷ covered pairs in negative-control cells) for v1, v3, v3-ub, on the B halves of the 20 pre-registered seeds (confirmation pre-registration §4), as seed median and 5–95 % range, and again on the myeloid-restricted subset; shown **beside**, not compared with, the quoted O/E | — | v3-ub ≤ v3 ≤ v1 | CI wholly reversed | Patient has negative-control cells in the 20 seed B halves |

## 4. Decision inputs for k_min (#114)

No direction, no alarm. Per patient × class, tumour compartment, clonal targets:

- D1: WT-call rate by k (k = 2…8) in tumour cells at WES-clonal targets, with the plateau fit.
- D2: P(het cell reads WT \| k) under the fitted a (C4).
- D3: coverage cost (WT → NA) per k_min ∈ {2, 3, 4, 5}, per compartment. **Denominator frozen here**: cell × target pairs covered at k = 2.
- D4: clone-fraction shift per k_min ∈ {2, 3, 4, 5} (call-based clone fraction at n ≥ k_min), per compartment.
- D5: count of WT calls from the `m ≥ min_mut_umis & p ≥ 0.9 → WT` clause in tumour cells at clonal targets, per version.

**Tolerance referent frozen here**: α is evaluated at the 10th percentile (numpy `percentile`, linear) of the point estimates of a from **v3 counts**, pooled over all **C4-evaluable** clonal targets of all patients, with the PALM14E phased locus (T3–T5) counted once, computed **separately per variant class** (SNV, indel); the number of targets entering each is reported; coverage cost uses the D3 denominator. The numeric α and maximum cost are set in #114, which must state them before opening D1–D5.

## 5. Fields the read-level dump (#110) must emit

One row per alignment record × target reached, per patient (v1 counts secondary and supplementary records separately; v2 places a read in every bundle it reaches, and cluster IDs restart per target). The v1 allele is not stored per read: v1 takes the max over indel entries, applies shortcuts at unit level and filters indels at `-b 20`, so it is recomputed per unit from the raw site entries.

| Field | Needed by |
|---|---|
| cell barcode (HPC only), compartment (tumour / negative-control / ambiguous) | all |
| T#, target class, variant class | all (strata) |
| raw UB (12-mer) | U1, U2, U6, U7 |
| read name (hashed) | U8, U9 |
| BX tag; v1 unit ID; v1 below-`min_reads` flag; v1 class | U1–U4, U6, U8, U9 |
| v2 cluster ID, seed UB, v2 class (as U8) | U1–U4, U6, U8, U9 |
| read start, 3′ end, strand | U4, U7, U9 |
| flag: primary / secondary / supplementary; MAPQ | U8, U9 |
| raw site entry as bam-readcount gives it (base or ±seq); allele at the site under the v3 tolerant rule and under strict match | U3, C6 |
| base quality at the site, or at the indel anchor base | U3, C6 |
| usable-at-site flag (one definition for both versions) | U3, U8 |

Joined later, not in the dump: short-read UMI per cell × gene (U2, from #108), calls per version (C-metrics), WES CCF (C7).

## Amendment 2026-12-17: target-class key (#116)

The only amendment the freeze anticipates (§1 "Target classes"). Built mechanically from the §1 rule on the HPC, before any metric was computed or any per-target rate looked at, from the canonical BEDs, the per-patient WES tables and the gene list only; no genotype output was read. Key and gene list stay on the HPC (folder `q116_classkey/`, README section "ticket 116").

- **Key file** (T# → target class, T# → variant class, 83 targets of the 8 pool patients): SHA-256 `1f55a033030afcc3641c108db88297f890a86dadc411212c46348b328bc934bf`.
- **Gene list** (canonical clonal-haematopoiesis epigenetic-regulator class, 3 genes, fixed before any pool target list was read): SHA-256 `bdfc8beb4f0454c74347ffd0051ab7b4bb8a17a32002600ab66b7285de729333`.
- **Early placement** uses the copy-aware CCF point estimate (the report axis fixed in #101), ≥ 0.9. It is NA for every PALM21E target (non-diploid, multiplicity unknown) and for 3 AML5 targets without a WES call; those targets are not early by CCF.
- **Documented clinical evidence of clonal haematopoiesis**: none found for any pool patient (the lab sheet holds library and sequencing fields only), so this criterion classes no target.
- **Variant class**: indel when the BED alt is an insertion/deletion (±seq) or ref and alt differ in length; SNV otherwise.

Class counts (LP = lymphoid-plausible, MR = myeloid-restricted), all targets / the 57 pool targets of #86:

| Patient | Targets | LP (SNV / indel) | MR (SNV / indel) | Pool targets | Pool LP (SNV / indel) | Pool MR (SNV / indel) |
|---|---|---|---|---|---|---|
| PALM07E | 5 | 3 (3 / 0) | 2 (2 / 0) | 5 | 3 (3 / 0) | 2 (2 / 0) |
| PALM08E | 11 | 4 (3 / 1) | 7 (5 / 2) | 6 | 3 (2 / 1) | 3 (1 / 2) |
| PALM11E | 5 | 1 (0 / 1) | 4 (4 / 0) | 4 | 1 (0 / 1) | 3 (3 / 0) |
| PALM14E | 7 | 7 (6 / 1) | 0 | 7 | 7 (6 / 1) | 0 |
| PALM21E | 12 | 1 (1 / 0) | 11 (8 / 3) | 11 | 1 (1 / 0) | 10 (7 / 3) |
| AML4 | 11 | 7 (7 / 0) | 4 (4 / 0) | 7 | 5 (5 / 0) | 2 (2 / 0) |
| AML5 | 16 | 8 (6 / 2) | 8 (8 / 0) | 8 | 5 (4 / 1) | 3 (3 / 0) |
| sAML1 | 16 | 10 (9 / 1) | 6 (6 / 0) | 9 | 6 (5 / 1) | 3 (3 / 0) |
| **All** | **83** | **41 (35 / 6)** | **42 (37 / 5)** | **57** | **31 (26 / 5)** | **26 (21 / 5)** |

Reasons for LP, all targets: CCF ≥ 0.9 only 38, gene class only 2, both 1, clinical 0.

**Consequence, stated not acted on:** PALM14E (the deep dive) has no myeloid-restricted target, so every metric or reference restricted to myeloid-restricted targets (false-MUT in negative-control cells, the U3 reference, C6, C11, the C12 subset, and the C10 class contrast, which needs ≥ 1 target per class) has no PALM14E stratum of its own. Quantities that pool myeloid-restricted targets across patients are not affected.
