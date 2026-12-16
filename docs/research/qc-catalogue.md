# QC catalogue: UMI collapse and genotyping (frozen before any number is computed)

Ticket: dimadatascience/NanoGen#107, map #106. Status: **DRAFT — numeric δ and evaluability minimums under review (round 3)**. Once frozen, this file is cited by commit SHA and never edited; any later change is a new, dated amendment section with its own SHA.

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

**CI method.** A paired cluster bootstrap, 1 000 resamples, resampling **cells** within a patient × stratum. Versions are compared on the same resample. Two-sided 95 % percentile intervals; one-sided alarms use the corresponding 97.5 % bound.

**Effect size.** An alarm fires when the CI lies wholly past δ. The δ used is max(δ_stated, δ_noise), where δ_noise is the run-to-run noise floor for that quantity. **UMI layer**: δ_noise = 0, because grouping is deterministic on a fixed BAM, unless a repeat dump shows non-determinism. **Call layer**: derived from the PALM14E identical-run difference (about 40 calls); the conversion to each metric's scale is OPEN (round 4).

**Unit and strata.** The counting unit is the patient. Within a patient, metrics are computed per **variant class** (SNV, indel), and call-layer metrics also per **clonal / non-clonal** target. Within a stratum, the estimate is target-stratified with **fixed weights** (each target's v1 coverage), computed on cell × target pairs covered in **both** versions compared. The unrestricted (natural-weight, all-covered) estimate is shown as supporting. Per-target tables are produced for every patient (supporting / appendix). No pooling across patients, except a forest display.

**Evaluability.** Each metric states a minimum. Below it the patient × stratum is **not evaluable**, which is distinct from "no alarm".

**Flag rule.** A headline metric is flagged in the summary when its alarm fires in ≥ 2 of the n evaluable patients, or in PALM14E alone (labelled "PALM14E-only"). Counts are shown as fired / evaluable. Per-target alarms are shown but do not count.

**Target classes.** Fixed now, before per-target rates are seen:

- **Lymphoid-plausible**: a target in the canonical clonal-haematopoiesis epigenetic-regulator gene class, or whose mutation is placed early (WES CCF ≥ 0.9, or documented clinical evidence of clonal haematopoiesis).
- **Myeloid-restricted**: every other target.

False-MUT metrics in negative-control cells use myeloid-restricted targets only; the lymphoid-plausible equivalent is exploratory. Key file SHA-256: `<filled at freeze>`.

**Versions.** UMI layer: v1 (ladder S0 emulation, rebuilt from read level: BX × chr × 100 bp window, all q ≥ 20 records, `min_reads` = 2 as in `main:nextflow.config`; units with fewer records are kept and flagged, not deleted) against v2 grouping (shared by v2, v3, v3-ub). Call layer: v1 (real `main` runs on the canonical BAMs), v3 (q79), v3-ub (q94, a re-call from the q79 v3 counts).

**Clonal target.** The WES-clonal set frozen in the confirmation pre-registration (`e6f629f`, §5; bulk WES CCF ≥ 0.8, from #77 / #87). PALM07E and PALM21E have no clonal targets there, and none here.

**Frozen numbers are quoted, never recomputed** (confirmation verdict, `c637110`): pooled held-out O/E for v3 **1.66** (fail, p 0.0002) and v3-ub **0.63** (pass, p 1.00), seed medians over the 20 pre-registered seeds, on the verdict's own target set; v3-ub tumour-call loss 11.2 %.

## 2. UMI layer

| ID | Tier | Definition | Reference | Expected direction | δ / alarm | Evaluable when |
|---|---|---|---|---|---|---|
| U1 | Headline (two-sided) | A UMI is a cluster representative: the v1 unit's BX, or the v2 seed UB. For each UMI, the Levenshtein distance (0–4, ≥ 5 pooled) to its nearest other UMI in the same cell × target, split into substitution-only vs shift edits. Statistic: fraction of UMIs whose nearest neighbour is at LD 1–2. | **Size-matched cross-cell null**: per cell, the same number of UMIs drawn from other cells at the same target; LD-0 cross-cell matches excluded (they belong to U7). 200 draws. | v1: excess over the null (cross-bundle duplicates). v2: excess close to 0. | **Over-split**: v2 excess > 0.02. **Over-merge**: v2 deficit > 0.02 (null − observed). | ≥ 50 cells with ≥ 5 UMIs at the target, per patient × class |
| U2 | Headline (PALM only) | Long-read clusters mapped to short-read UMIs of the same cell × gene, unique matches only. **Over-split**: fraction of matched short-read UMIs hit by ≥ 2 clusters. **Over-merge**: fraction of clusters spanning ≥ 2 short-read UMIs. Computed on the **same set** of short-read UMIs for both versions; each version's unique-match rate reported. | External truth (short-read anchor) and the other version | Over-split: v2 < v1. Over-merge: v2 ≥ v1. | **Over-split**: v2 over-split > 0.10. **Over-merge** (one-sided): v2 − v1 > 0.02. | ≥ 200 uniquely matched short-read UMIs per patient × class; over-merge arm only at targets with median ≥ 2 short-read UMIs per cell × gene (#108 table) |
| U3 | Headline at SNVs; supporting at indels | Among clusters with ≥ 3 usable reads at the site, the fraction whose minority-allele read fraction min(r, a) / (r + a + o) is ≥ 0.2, with r, a, o from `count_consensus.allele_counts` applied to both versions' units, by cluster-size bin (3–4, 5–9, ≥ 10 reads). All such clusters, labelled or discarded (mixed or not); sub-n_min clusters (r + a + o < 3) are excluded by construction. **Cell set**: cells with ≥ 2 REF and ≥ 2 ALT reads at the target (read-level, grouping-independent), the same cells for both versions. | Same statistic in clusters from **negative-control cells** at myeloid-restricted targets, same size bin (only errors mix alleles there) | At or near the reference for both versions | Size-bin-weighted excess over reference > 0.02 | ≥ 200 clusters in each arm, per patient × class |
| U6 | Headline **only where U2 is not evaluable**; otherwise supporting | Cluster diameter (maximum pairwise LD within a cluster) and giant clusters (size above the 99th percentile expected under the null). Statistic: fraction of clusters with diameter > 4 or giant. | Chance-collision rate: the same statistic after clustering the size-matched cross-cell null at the same UMI density | v2 close to the chance rate | Excess over chance > 0.01 | ≥ 500 clusters per patient × class |
| U9 | Supporting (labelled "v1 double-count / emulation check") | Fraction of v2 clusters whose reads fall in ≥ 2 v1 units. Secondary and supplementary records included as v1 counts them. | — | Clearly > 0 | CI wholly ≤ 0 | ≥ 500 clusters |
| U4 | Supporting | 3′-end coherence: within-cluster SD of read 3′ ends; v2 against v1 units | Other version | v2 close to v1 | CI wholly reversed | ≥ 500 clusters |
| U7 | Supporting | Same UMI at the same target in ≥ 2 cells (barcode swap / chimera rate), and strand-mixed clusters | — | Low; equal across versions | CI wholly reversed | ≥ 500 clusters |
| U8 | Supporting | Reads per molecule and the class split, all on one definition (usable reads at the site). v2 classes: WT / MUT / OTH / discarded (with mixed flag) / sub-n_min / in bundle but absent from the site pileup. v1 classes: WT / MUT / MIS / unlabelled / below `min_reads` | Other version | v2 reads per molecule ≥ v1 | CI wholly reversed | ≥ 500 clusters |
| U5 | Exploratory (PALM14E only) | Depth saturation: molecules per cell × target after downsampling reads to 25 / 50 / 75 % | — | — | — | — |

## 3. Call layer

| ID | Tier | Definition | Reference | Expected direction | δ / alarm | Evaluable when |
|---|---|---|---|---|---|---|
| C1 | Headline | Transition matrix v1→v3→v3-ub per compartment (tumour, negative-control, ambiguous), MUT→WT kept separate from MUT→NA. **Removal selectivity**: ratio of per-compartment MUT-removal rates, negative-control ÷ tumour. | Other version | Removal concentrated in negative-control cells; tumour MUT→WT at clonal targets small, largest under v3-ub | **Tumour MUT→WT at clonal targets** (one-sided): rate > 0.02 of the earlier version's tumour MUT calls. **Selectivity**: CI wholly < 2 | ≥ 100 tumour MUT calls at clonal targets in the earlier version, per patient × class |
| C2 | Headline | **Cross-target enrichment ratio**: among tumour MUT calls lost between two versions, the share in cells that are MUT (at v1) at another clonal target, divided by the same share among retained calls | Internal truth: retained calls | ≤ 1 | Ratio > 1.10 | ≥ 2 clonal targets and ≥ 30 lost calls per patient |
| C6 | Headline at indels; supporting at SNVs | Within-molecule ALT fraction in negative-control cells at myeloid-restricted targets, under **each version's own ALT definition**: the fraction of negative-cell molecules at or above that version's own threshold. Tumour distribution shown alongside. A **strict-match ALT** column is added as a sensitivity check. Raw indel ALT fractions are never compared across versions. | Negative-control distribution vs own threshold | Few negative-cell molecules at or above own threshold | Exceedance rate > 0.02 | ≥ 200 negative-control molecules per patient × class |
| C7 | Headline | **Mixture ML clone fraction** (k-free) per clonal target, against WES CCF | External truth (WES) | Tracks CCF | \|clone fraction − CCF\| > 0.15 | WES exists, CCF CI half-width < 0.15, ≥ 100 covered tumour cells |
| C10 | Headline | (a) Empirical negative-cell MUT-UMI rate from each version's own counts, lymphoid-plausible minus myeloid-restricted targets; c_s quoted for v3/v3-ub only. (b) Tumour MUT→WT/NA rate v3→v3-ub, lymphoid-plausible minus myeloid-restricted. | Target-class contrast | No excess at lymphoid-plausible targets | (a) excess > 0.01; (b) excess > 0.05 | ≥ 1 target in each class, ≥ 200 negative-control UMIs per class, ≥ 50 tumour MUT calls per class |
| C3 | Supporting | Model-based sensitivity at clonal targets: P(MUT call \| het cell, n) under the fitted a, averaged over observed n | — | v3 ≥ v3-ub | CI wholly reversed | ≥ 100 covered tumour cells at clonal targets |
| C4 | Supporting (also a decision input) | Per-target allele fraction a: beta-binomial over tumour cells at clonal targets, on n = m + k UMIs (OTH excluded), each version's counts (v3 = v3-ub); k-free | — | Near 0.5 for heterozygous targets | CI wholly outside 0.25–0.75 (flag allelic imbalance) | ≥ 100 tumour cells with ≥ 3 UMIs |
| C5 | Supporting | NA decomposition, reasons shared by v1 and v3: (i) no covering unit; (ii) covered but m + k = 0 (sub-n_min, discarded, OTH/MIS-only); (iii) m = 0, k = 1; (iv) 0.1 ≤ p < 0.9. Per version | Other version | v3-ub NA ≥ v3 NA | CI wholly reversed | ≥ 500 cell × target pairs |
| C7s | Supporting | Call-based clone fraction under each version's own coded WT rule, against WES CCF; downward bias from the asymmetric MUT/WT thresholds stated | External truth | Below CCF | CI wholly above CCF | As C7 |
| C8 | Supporting | Coverage per target: UMIs per covered cell, fraction of cells covered | Other version | v2-family ≤ v1 UMI counts (v1 double-counts) | CI wholly reversed | — |
| C9 | Supporting (labelled "blind to contamination") | ε from OTH reads per target | — | — | — | — |
| C11 | Supporting | Coverage-matched empirical FDR: negative-control MUT-call rate, myeloid-restricted targets, within coverage bins (n = 1, 2, 3–4, ≥ 5 UMIs), applied to the tumour coverage distribution | Other version | v3-ub ≤ v3 ≤ v1 | CI wholly reversed | ≥ 200 negative-control covered pairs |
| C12 | Supporting | Plain false-MUT rate (MUT calls ÷ covered pairs in negative-control cells) for v1, v3, v3-ub, on the B halves of the 20 pre-registered seeds (confirmation pre-registration §4), as seed median and 5–95 % range, and again on the myeloid-restricted subset; shown **beside**, not compared with, the quoted O/E | — | v3-ub ≤ v3 ≤ v1 | CI wholly reversed | As the frozen held-out half |

## 4. Decision inputs for k_min (#114)

No direction, no alarm. Per patient × class, tumour compartment, clonal targets:

- D1: WT-call rate by k (k = 2…8) in tumour cells at WES-clonal targets, with the plateau fit.
- D2: P(het cell reads WT \| k) under the fitted a (C4).
- D3: coverage cost (WT → NA) per k_min ∈ {2, 3, 4, 5}, per compartment. **Denominator frozen here**: cell × target pairs covered at k = 2.
- D4: clone-fraction shift per k_min ∈ {2, 3, 4, 5} (call-based clone fraction at n ≥ k_min), per compartment.
- D5: count of WT calls from the `m ≥ min_mut_umis & p ≥ 0.9 → WT` clause in tumour cells at clonal targets, per version.

**Tolerance referent frozen here**: α is evaluated at the 10th percentile of a across clonal targets; coverage cost uses the D3 denominator. The numeric α and maximum cost are set in #114, which must state them before opening D1–D5.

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
