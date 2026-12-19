# NanoGen genotyping

Per-cell genotyping of targeted mutations from SCM-seq: 10x single-cell RNA-seq with targeted enrichment, sequenced on Oxford Nanopore.

Decisions behind the terms are in [`docs/adr/`](docs/adr/).

## Language

### Calls and comparing callers

**Call**:
The genotype assigned to one cell × target: MUT, WT or NA.
_Avoid_: genotype (when the per-cell × target result is meant)

**NA call**:
A call that is neither MUT nor WT: the cell's UMIs don't decide between them, the cell has no labelled UMI at the target, or the target is uninformative. In output tables it is an empty `genotype`. The `n_undet` column keeps the older word only as a column name.
_Avoid_: undetermined, no-call, missing

**Hard flip**:
A call that changes between MUT and WT when two pipeline versions are compared.
_Avoid_: discordance, regression

**Soft flip**:
A call that changes to or from NA when two pipeline versions are compared.
_Avoid_: dropout, gain

**Attribution ladder**:
An ordered sequence of pipeline states, each adding one change on top of the previous one. Each step between states is a **rung**, and each rung's flips are attributed to the change it adds.
_Avoid_: ablation (an ablation removes changes one at a time from the final state)

### UMI consensus

**Usable read**:
A read in a UMI cluster that carries an allele at the target site. At an SNV: base quality ≥ 20, not N, and no deletion over the site. At an indel target: any read classified as REF, ALT (tolerant match) or OTH, with no base-quality filter. The usable reads of a cluster are r + a + o.
_Avoid_: cluster read, supporting read (when only reads with a site allele are meant)

**Consensus label**:
The allele (WT, MUT or OTH) assigned to a UMI cluster. A label is assigned when that allele has at least n_min usable reads and a fraction of at least f_min of r + a + o. The rule is the same for SNV and indel targets.
_Avoid_: UMI call

**Sub-n_min cluster**:
A UMI cluster covering the target with fewer than n_min usable reads. It is reported (`subnmin_umis`, `subnmin_reads`) but never labelled.
_Avoid_: small UMI (cluster size alone does not decide it)

**Discarded cluster**:
A UMI cluster with at least n_min usable reads where no allele reaches both n_min and f_min. Every cluster covering a target is exactly one of: sub-n_min, labelled or discarded.
_Avoid_: ambiguous UMI

**Mixed discarded cluster**:
A discarded cluster with both REF and ALT usable reads, counted as `mixed_discarded`.
_Avoid_: conflicting cluster

**ALT-like read**:
A usable read in a WT-labelled cluster at an indel target that matches the alt by the tolerant match. Their count and their fraction of the WT clusters' usable reads (`wt_altlike_reads`, `wt_reads`) show WT→ALT leakage at a repeat.
_Avoid_: leaked read

### UMI collapse

**Over-split**:
One molecule counted as two or more molecules, because its UMI copies were not grouped together.
_Avoid_: duplicate (ambiguous with PCR duplicates of one read)

**Over-merge**:
Two or more distinct molecules counted as one, because their UMIs were grouped together.
_Avoid_: collision (a collision is only the chance similarity that can cause it)

**Cross-cell null**:
The UMI similarity expected by chance, measured between UMIs at the same target in *different* cells, where no two UMIs can come from the same molecule.
_Avoid_: background similarity, random baseline

**Short-read anchor**:
The independent molecule identity given by the 10x short-read UMIs of the same cell and gene, against which long-read molecule grouping is checked.
_Avoid_: ground truth (the short-read UMIs have their own errors)

**Headline metric**:
A quality-control metric whose alarm counts toward a QC flag, fixed when the catalogue was frozen. Other metrics are **supporting** (shown, not counted) or **exploratory** (no alarm). A headline metric keeps that role whatever its result.
_Avoid_: key metric, primary endpoint

**QC alarm**:
A headline metric's pre-stated threshold crossed in one patient × stratum: the estimate's confidence interval lies wholly past the threshold, which is set against a reference with a margin. A patient where the metric lacks the data to be tested is *not evaluable* for it.
_Avoid_: failure, QC flag (a flag counts alarms across patients)

**QC flag**:
A QC alarm that fired in at least 2 evaluable patients, or in PALM14E alone. It is reported as fired / evaluable patients: a prompt to investigate, not a verdict and not a pass bar. Flags are never summed or ranked.
_Avoid_: failure, red flag

### Negative controls

**Negative-control cell**:
A cell listed in `--negative_cells` (columns `sample`, `cell`) because it is assumed not to carry the targeted mutations: a T, B or NK cell from the short-read annotation, or any cell of a healthy-donor sample. The caller reads every MUT UMI it shows as contamination, and still calls it like any other cell. At a lymphoid-plausible target that assumption can fail.
_Avoid_: control cell, normal cell, background cell (a normal myeloid cell is not a negative control: it may be a blast)

**Tumour compartment**:
The cells annotated as leukaemic in a sample. Ambiguous cells belong neither to it nor to the negative-control cells.
_Avoid_: blasts (when the annotated group is meant)

**Clonal target**:
A target whose mutation is carried by essentially every cell of the tumour compartment, so a sensitive caller should call most covered tumour cells MUT.
_Avoid_: driver, truncal, trunk tier (a bulk WES estimate, not this property)

**Clonal set**:
The targets a confirmation scoring pre-registered as clonal targets before scoring, used to measure a caller's sensitivity. Membership records that selection, not a fresh judgement: a target can be clonal yet outside the set, for example when its sample entered the scoring as having no WES.
_Avoid_: clonal (when membership of the set is meant)

**Lymphoid-plausible target**:
A target whose mutation could truly be present in lymphoid cells, because it belongs to the clonal-haematopoiesis gene class or arose early in the clone. Negative-control cells cannot be assumed wild-type there.
_Avoid_: CH target (when the class assignment is meant)

**Myeloid-restricted target**:
Any target that is not lymphoid-plausible. Only at these targets does a MUT call in a negative-control cell count as a false MUT.
_Avoid_: tumour-specific target

**Held-out split**:
A random split of a sample's negative-control cells into two halves: one half (A) estimates the contamination rate, and the other half (B) tests whether the caller's false MUT calls match what that rate predicts. A production run has no split: it estimates c_s from all negative-control cells.
_Avoid_: cross-validation, train/test split

**Pass bar**:
The pre-registered criteria (calibration in negative-control cells, precision and sensitivity in the tumour compartment) a caller must meet on a sample. A target that lacks the data to test a criterion is *not evaluable* for it, which is distinct from failing it.
_Avoid_: threshold, acceptance criteria

### Contamination and the null

**Contamination rate (c_s)**:
Per target, the MUT fraction of the labelled WT+MUT UMIs of the negative-control cells (n_neg_mut / n_neg_umis): the probability that a UMI of a cell without the mutation reads MUT because the molecule came from elsewhere (ambient RNA, a PCR chimera, barcode swapping). Zero without negative-control cells or without their UMIs at the target. The error P_s cannot see it, because a contaminating molecule gives a clean MUT consensus.
_Avoid_: ambient rate (chimeras are not ambient RNA), background error (that is P_s)

**Upper-bound contamination (c_ub)**:
Per target, the one-sided 95 % Clopper–Pearson upper bound on the contamination rate: c_ub = Beta⁻¹(0.95; x + 1, n − x) with x = n_neg_mut and n = n_neg_umis, and c_ub = 1 when n = 0 or x = n. It is never below c_s. The confidence level is fixed at 0.95.
_Avoid_: CPU (the research notes' function name), worst-case contamination, conservative c_s

**Null MUT probability (P_null)**:
The per-UMI probability of reading MUT under the null that the cell is WT, used in the binomial tail: P_s plus a contamination term, capped at 1. The genotyping mode chooses the term: c_s gives the point-estimate null, c_ub the upper-bound null. P_null = P_s in genotype-v2 and whenever the term is 0.
_Avoid_: error rate (when the sum is meant)

**Upper-bound null**:
P_null = min(1, P_s + c_ub): the null of strict mode, named v3-ub in the research notes. The null P_s + c_s is the **point-estimate null** (v3, relaxed mode).
_Avoid_: strict null, calibrated null (the bound is a rule, not a calibration result)

**Thin null**:
A target with so few negative-control UMIs that c_s is poorly estimated and c_ub sits far above it. Where c_s lands at or near 0 by chance, a single ALT UMI can make a MUT call under the point-estimate null; the upper-bound null suppresses most calls there. It has no fixed cut-off: the verdict's example is PALM14E {T3–T5}, with 6–9 negative-control UMIs.
_Avoid_: sparse target, low-coverage target (coverage in the tumour compartment is a different matter)

**Uninformative target**:
A target whose P_null equals 1 in the run's mode, so no count of MUT UMIs can reject the null and no cell there can be called MUT or WT. Every cell at the target is an NA call, never WT. Its `null_status` says why: `all_negatives_mut` (x = n > 0, both modes), `no_negatives` (n = 0: strict mode only, since relaxed mode then uses P_null = P_s), or `ok` when the sum reaches 1 for another reason.
_Avoid_: silenced target (a silenced target lost its MUT calls but may still be informative), WT target, dead target

**One-UMI test**:
Among cells with exactly one labelled WT or MUT UMI at a target, the fraction whose UMI is MUT, in negative-control cells (`one_umi_mut_frac_neg`, an independent view of c_s) and in the other cells (`one_umi_mut_frac_other`). Single-UMI calls carry information at the target only where the second is well above the first.
_Avoid_: single-UMI sensitivity

### Calibration on pooled samples

**Pooled calibration test**:
The calibration test of negative-control calls summed over every target and patient in the census (total observed vs total expected), used when no single target has enough expected calls to be tested alone. A pass says nothing about any one target.
_Avoid_: per-target calibration, aggregate evaluability

**Outlier flag**:
The pre-registered exclusion of a target whose in-sample c_s is ≥ 0.25 or ≥ 0.5 × q_T, where q_T is the MUT fraction of the covered tumour cells' WT+MUT UMIs (c_s = q_T = 0 is unflagged). A flagged target is left out of the pooled calibration test and of every tumour criterion, so neither mode's guarantee covers it.
_Avoid_: site exception (a site exception stays in the pool), QC flag (an alarm, not an exclusion)

**Site exception**:
A target flagged by the pre-registered per-target site screen that runs next to the pooled calibration test. It stays in the pool and doesn't fail the verdict; it is reported alongside it and investigated.
_Avoid_: outlier exclusion, dropped target

**Tumour-evaluable locus**:
A clonal locus with enough covered tumour cells, fixed before scoring from coverage alone, for its tumour-side precision to be tested. A phased group of targets counts as one locus.
_Avoid_: evaluable target (that term is the negative-control evaluability of the earlier pre-registration)

**No-signal target**:
A tumour-evaluable target whose counts show no detectable mutant component in tumour cells, judged from the shared counts before any contender is scored. It is a counts-level failure, not a caller failure.
_Avoid_: failed target, dropout target

**Gated locus**:
A tumour-evaluable locus that is unflagged and not no-signal, at which the pre-registered precision gate (conservative FDR ≤ 0.2 over covered tumour cells) is tested. The verdict gated 8 loci in 4 patients, plus 2 loci in 1 patient in the §9 supplementary arm. A mode's precision is confirmed only at its gated loci.
_Avoid_: validated locus, evaluable target

**Weak-null pass**:
A pass of the precision gate at a thin-null locus that holds under the point-estimate null but fails when c_s is replaced by c_ub. It labels the locus; it doesn't change the verdict. The verdict's case is relaxed mode at PALM14E {T3–T5}.
_Avoid_: thin-null pass, fragile pass (fragility is a property of the pooled test)

**Fragile verdict**:
A verdict whose pass/fail changes when target-seeds with few negative-control UMIs are also left out of the pooled calibration test. The label is reported; it doesn't change the verdict.
_Avoid_: unstable, borderline

### Settings and modes

**Provisional setting**:
The operating default whose pre-registered confirmation failed or was never attempted. It is used with its measured limits stated, not as a confirmed setting.
_Avoid_: unvalidated default, temporary setting

**Genotyping mode**:
The choice of null for a whole run, set by `--genotyping_mode` (`relaxed` or `strict`). Both modes use the same counts, the same binomial tail and the same decision rule; only the contamination term in P_null differs. A run has one mode, recorded in every output.
_Avoid_: caller version (both modes are one caller), per-target mode

**Relaxed mode**:
The default genotyping mode: the point-estimate null, P_null = min(1, P_s + c_s), the v3 rule. It is the provisional setting. Its precision is confirmed at the gated loci, not guaranteed elsewhere, and its negative-control calls exceed the model's expectation on average.
_Avoid_: sensitive mode, lenient mode, guaranteed mode

**Strict mode**:
The opt-in genotyping mode: the upper-bound null, P_null = min(1, P_s + c_ub), the v3-ub rule. It needs negative-control cells, because without them every target is uninformative. It keeps fewer tumour calls than relaxed mode, most of all at thin nulls.
_Avoid_: conservative mode, calibrated mode (calibration is a measured result, not part of the rule)

### Calling WT

**WT UMI threshold (k_min)**:
The minimum number of WT UMIs a cell × target needs before it can be called WT; below it the call is NA. Set per variant class. Distinct from the reads needed per UMI and from the mutant UMIs needed for MUT. Not in genotype-v3.1: it is left to a follow-on spec.
_Avoid_: WT depth threshold, depth, coverage

**Het miss**:
A heterozygous mutant cell whose observed UMIs all, or nearly all, come from the WT allele, so it looks WT. The tolerated probability of a het miss at the reference allele fraction is what k_min is chosen against.
_Avoid_: het dropout, allelic dropout

### Clonal structure in the reports

**Clone fraction**:
At one target in one compartment, the fraction of called cells (MUT or WT) that are called MUT. It is estimated from calls, so it mixes clonality with allelic expression and per-cell detection.
_Avoid_: VAF, allele frequency (those are per-molecule, not per-cell)

**Carrier fraction**:
At one target, the fraction of a cell state's covered tumour-compartment cells that carry the mutation. Unlike the clone fraction it describes prevalence, not detection, and it is never read off calls. It is conditional on coverage, and coverage depends on how strongly the target gene is expressed in each cell state.
_Avoid_: clone fraction, single-cell CF (both are detection), CCF (a bulk DNA estimate)

**Cell state**:
A group of tumour-compartment cells defined from expression alone, never from genotype: an annotated cell type (HSC_MPP, early myeloid, late myeloid) or a genotype-blind cluster.
_Avoid_: cluster (when the annotated cell type is meant), differentiation stage (no trajectory is fitted)

**Subclone**:
The tumour-compartment cells that carry a subclonal locus's mutation. Subclones may be nested or branching, so two subclones can overlap, and several loci can mark the same subclone. With one patient per mutation, a difference between a subclone and the rest of the tumour compartment cannot be attributed to the mutation itself.
_Avoid_: MUT cells (a set of calls, not a group of cells), mutant clone (when the mutation's effect is implied)

**Pre-specified, not blind**:
The label for an analysis fixed in writing before it was run, on data whose relevant pattern had already been seen. It cannot confirm a hypothesis; it can estimate, and it can fail to reproduce a pattern.
_Avoid_: confirmatory, pre-registered (when the data had already been seen)

**Single-cell CF**:
The clone fraction of a patient's tumour compartment at a locus, as the reports name it. It describes detection, not prevalence.
_Avoid_: CCF, clonal fraction, prevalence

**Trunk locus**:
A locus whose WES copy-aware CCF meets the clonal rule, so the mutation is expected in every tumour cell. Trunk loci have no order among themselves.
_Avoid_: founder mutation, first locus

**Subclonal locus**:
A locus with a WES CCF below the clonal rule. It is nested under another locus only when the two loci's CCFs cannot fit in separate cells; otherwise it may sit on a separate branch.
_Avoid_: later locus, descendant

**Untiered locus**:
A locus with no usable WES CCF (no WES call, or a non-diploid sample with no copy multiplicity), so clonal structure isn't inferred for it.
_Avoid_: no-WES patient (patients thought to lack WES turned out to have it)

**Allele-detection contrast**:
A MUT-vs-WT comparison at a trunk locus. Every tumour cell carries the mutation, so the split separates cells where the mutant allele was detected from cells where it wasn't. It is not a genotype comparison.
_Avoid_: genotype contrast (reserved for subclonal loci)

### Bulk WES identity

**Study ID**:
The identifier of a patient sample in the study: PALM-nn for paediatric samples (with a timepoint suffix such as -E or -R), or the WES folder label (AML2, sAML16, …) for adult samples.
_Avoid_: patient number (when a coded WES ID is meant)

**WES ID key**:
The authoritative table that maps each coded WES sequencing ID, tumour or normal, to its study ID. It is the only source for that mapping: a sample's name or folder label never establishes it on its own.
_Avoid_: lab sheet (which holds aliases and coverage, not the mapping)

**Batch prefix**:
The leading `PALM04` of a coded WES ID such as `PALM04xxxx-1TAD104`. It marks the sequencing batch, not the patient: `PALM04xxxx` is not PALM-04. Only the WES ID key turns the code that follows into a study ID.
_Avoid_: patient prefix

### Bulk WES clonality

**WES tier**:
The class bulk WES assigns to a mutation from its copy-number-corrected cancer-cell fraction: **trunk** (point estimate ≥ 0.8), **subclonal** (below 0.8), or **untiered** (no WES call, or no corrected fraction can be computed, as in a non-diploid sample without mutation multiplicity). The single-cell clone fraction never moves a mutation between tiers.
_Avoid_: clonal, truncal (when the trunk tier is meant)

### Output

**Target ID**:
The join key of a target in `<sample>.csv`: `chr:start:ref>alt`, with the 1-based bam-readcount position and `ref` and `alt` as written in the BED (e.g. `chr1:1000:GAT>-GAT`, a made-up target).
_Avoid_: variant ID, site (a site can carry several targets with different alts)
