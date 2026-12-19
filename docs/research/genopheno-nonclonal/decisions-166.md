# Non-clonal subclones by cell state: decisions from the #166 grilling

Decisions reached in the grilling of [#166](https://github.com/dimadatascience/NanoGen/issues/166) on 2026-12-19. Four
independent reviews (statistics, AML single-cell biology, pre-registration methodology, an honest-story scout) were
reconciled with the proposals before the user decided. Terms are as in [`CONTEXT.md`](../../../CONTEXT.md). Targets
appear as T-ids only. Gene symbols, positions and per-cell data stay on HPC.

This note fixes the **design**. It is not yet the full pre-registration. The numbers that need data (the eligible
list, ρ, seeds, checksums) are computed without reading phenotype. They go into a pre-registration addendum committed
before any fit (§8).

## 1. What this is, stated honestly

- **This is an outcome switch.** The pre-registered primary of [`design.md`](design.md) (per-cell MUT-vs-WT DE) had
  nothing eligible. Its exploratory tier found nothing ([`summary.md`](summary.md)). The new primary, the carrier
  fraction by cell state, measures nearly the quantity that showed a signal there: the MUT/WT composition difference.
  The old study supplied the hypothesis for a new one. The new one does not rescue the old.
- **Nothing in the current data is unseen.** The integration pages
  (`docs/15–25_integration_phenotype_genotype_*.html`, 17–22 Nov 2026) showed, for every locus of every patient, the
  MUT/WT cell-type composition and a MUT-vs-WT DE contrast. The composition at PALM11E T3 and sAML1 T8/T1 was also
  tested in `tables/agg_composition.tsv` (Dec 2026).
- **So every result on the current data is *pre-specified, not blind*.** It estimates, and it can fail to reproduce the
  PALM11E pattern once depth and contamination are modelled. It cannot confirm. **A confirmatory claim can only come
  from new data:** re-enrichment at the eligible targets, or new patients.
- **The partition was chosen after seeing the data.** `aggregated_ct` was made primary after it was seen that PALM11E
  differed only by Louvain cluster (cell-type p 0.81).

## 2. Claim scope

Every result is worded: *"In patient P, among the tumour-annotated cells covered at T, the subclone carrying T is
distributed differently across cell states from the rest of the tumour compartment."*

- Never "mutation X shifts differentiation", and never a gene-level or causal reading. That needs several patients
  with the same mutation.
- "The rest of the tumour compartment" may include sibling subclones and non-leukaemic myeloid cells.
- Several loci that mark the same subclone are one piece of evidence, not several.
- The estimand is "carrier fraction not constant across cell states", reported as estimates (carrier fraction per
  state with CIs, and Δ) as well as a test. A flat result is read against a pre-declared equivalence bound.

## 3. Analyses

- **Primary: the carrier fraction by cell state** (issue option 1). Defined in §4–§7.
- **Secondary: signature scores regressed on a soft genotype** (option 2). It runs only if a spike-in before any look
  shows power ≥ 0.8. Otherwise it is dropped, and not run as an exploratory analysis.
- **Retired: per-cell single-gene DE** at these targets. Its power was 0.06–0.41.
- **Partition.** `aggregated_ct` (HSC_MPP / early myeloid / late myeloid) is primary. The existing genotype-blind
  Louvain clusters (seed 20261218, reused, not recomputed) are descriptive only, and their p-values never enter the
  multiplicity correction.
  - A patient with fewer than 2 qualifying states is not fitted.
  - The label file is frozen by checksum.

## 4. Model

Cell i in state s carries the mutation with probability f_s (its carrier fraction).

- **Carrier cells:** molecules read MUT following a beta-binomial with allelic fraction a and dispersion ρ.
- **Non-carrier cells:** molecules read MUT following a binomial at P_s + c.

1. **What the data identify.** With 1–3 molecules per cell, the data identify the per-state MUT molecule rate
   θ_s = f_s·a + (1 − f_s)·c. They do not identify f_s apart from a and ρ.
   - The **tested null is θ_s equal across states.** With a and c shared, θ_s differs exactly when f_s does.
   - f_s is reported as **model-dependent**, under the stated a and ρ.
2. **a:** one value per target, estimated from pooled data (never split by state) and shared across states. That this
   holds is an assumption.
3. **ρ:** fixed from the clonal targets of the *other* patients (held out by patient). Its interquartile values are a
   sensitivity analysis.
4. **c:** the negative-control cells enter the joint likelihood as a state with f = 0, so c is shared and propagated
   through the whole likelihood, not cell by cell.
5. **Sensitivities, which never override the primary:**
   - point c_s;
   - c_ub;
   - c × 1.66 (relaxed mode's pooled under-estimate);
   - c scaled per cell by an ambient proxy tied to nCount;
   - a free per state (identified only by cells with ≥ 3 molecules);
   - carrier fraction relative to a clonal SNV control's carrier fraction in the same state, where the patient has one
     (a dilution control).

   When a sensitivity disagrees with the primary, the result is labelled "not robust to <sensitivity>".

## 5. Test

- **Primary calibration:** permutation of state labels within exact depth n (n capped at ≥ 5), keeping each cell's
  (m, k). It is valid under "m given n independent of state" and assumes no model.
- **Secondary:** a parametric bootstrap under the fitted null that redraws c (and the negative-control counts) and
  refits a on every replicate. Its draws are split into array tasks up front.
- p = (1 + #≥)/(1 + B). Seeds are pinned in the addendum.
- **Multiplicity:** Holm at α 0.05 over the eligible target list committed before any fit, with one test per subclone
  (§7).
- **Profile CIs** at the f = 0 or 1 boundary fall back to the bootstrap percentile.

## 6. Validation gates, all before any fit of an eligible target

Each gate's result is committed in a separate commit that comes before the fit commit.

1. **Simulation** at each target's real depths, Δf ∈ {0, 0.1, 0.2, 0.3}, with ≥ 2,000 simulations per scenario.
   - Scenarios include a misspecified model: ρ × 0.5 and × 2, c × 1.66, c varying by state, and a drifting by state at
     f 0.5.
   - Passes if: type I ≤ 0.06 at Δf 0; coverage of the nominal 95 % intervals ≥ 0.93.
   - After a simulation failure, one documented model revision is allowed.
2. **Clonal positive control,** per patient, on clonal SNV targets with a non-flagged null.
   - Passes if: no rejection, and every per-state CI covers 1.
   - A patient with no such target has no positive control. Its fits are labelled so.
3. **Negative-control pseudo-state,** on a held-out split: upper 95 % bound of f ≤ 0.10.
4. **RNA–DNA detectability.** A target whose mutant allele looks silent is not eligible. This covers 0 or near-0 MUT
   despite deep coverage (e.g. PALM11E T4/T5, PALM08E T5/T7, PALM21E T12), or a tumour-wide f inconsistent with the
   WES CCF interval. The lower bound of (a − c) must be ≥ 0.15.

**On failure of gate 2 or 3 on real data:** stop that patient's fits and report the failure. No model is revised
against the same control targets.

## 7. Targets

- **The driver-only restriction is dropped.** A passenger mutation marks a subclone just as well, and the claim is
  about subclones (§2). Drivers are flagged in the results.
- **Eligibility** is computed from depth, cell state and the negative controls only, never from genotype split by
  state. A target is eligible if all of these hold:
  - non-clonal by `design.md` §2's CCF rule;
  - it passes gate 4;
  - ≥ 2 states each have ≥ 50 covered tumour cells;
  - simulated power ≥ 0.8 for Δf 0.2. Power is simulated from the target's own fitted a and c, its own depths, and a
    baseline f taken from the WES CCF, never from calls by state.
- **Excluded in advance:**
  - **sAML1** (all targets). It has no valid clonal control (its clonal targets are all flagged nulls, c 0.26–0.61).
    T8 (c 0.27) can't reach power, and its contamination pattern is unexplained (§9).
  - **PALM21E.** It has no copy-aware CCF.
  - **PALM07E T3.** Its CCF interval [0.72, 1.12] lies mostly ≥ 0.8.
- **Grouping into subclones.** Eligible targets are grouped into subclones by co-occurrence and WES CCF. One marker per
  subclone (the best powered) is tested. A CCF drop that comes from copy loss or LOH is flagged as a CNV subclone.
- **Expected outcome:** 0–2 eligible targets. PALM07E T5 is the leading candidate. If none qualifies, the report says so
  and moves to the lab request (§10). No threshold is relaxed.

## 8. Pre-registration addendum: must be committed before any fit

- **The seen inventory:** §1, with sources and dates.
- **The frozen eligible list and its subclone grouping**, with the per-target power.
- **Numbers:**
  - ρ, with its held-out source;
  - the equivalence bound;
  - every seed (simulation, held-out split, permutation, bootstrap);
  - the number of permutations and bootstrap draws.
- **Data checksums:**
  - the v3 run;
  - the negative-control lists;
  - the `aggregated_ct` labels;
  - the Louvain labels.
- **A decision table** mapping each gate outcome to an action, including partial failure: scope by target, patient or
  global.
- **The analysis code at a tagged commit.**

## 9. sAML1 contamination investigation: separate, reads no phenotype

sAML1's c_s is at the clonal level at T8 (0.27) but low at T1 (0.05). Ambient RNA would predict T8 near half the
clonal level. The pattern fits T8 and the trunk being present in lymphoid cells (an ancestral or CH clone), with T1 a
myeloid-restricted later event. If so, T8 may not be a tumour subclone.

- **WES normal:** a binomial test against the error rate at T8 and T1, recording the normal tissue.
- **c_s per lineage** (T, B, NK), using the rule-rebuilt list. The misannotation check drops negatives that show
  myeloid markers.
- **Cross-target proportionality:** is c_s,t proportional to each target's tumour pseudobulk MUT fraction, as ambient
  RNA predicts?
- **Overdispersion** in multi-molecule negative cells is reported. A non-rejection is *inconclusive*, never evidence
  of ambient RNA.
- **The outcome** is a statement about sAML1's clonal structure. If it is ambiguous, sorted-fraction DNA (CD3, CD19,
  NK, CD34) joins the lab request.

## 10. Extra data

The lab request is drafted **after** the eligibility and power numbers exist. It names the depth needed at the
eligible targets (a doubling of enrichment depth is the current rough estimate, not a simulation). It also notes that
more patients with the same subclonal mutation are the only route to a mutation-level claim.

## 11. What can honestly be told now

The positive story is about the method and the process, not biology. There is no genotype–phenotype finding.

- **The negative-control error model.** It moved false MUT calls from a 250–1,210× excess (v1) to held-out O/E
  0.91–0.97 (v3 at PALM22E T4/T5). Strict mode passes calibration out of sample.
  - Caveat: relaxed mode fails the pooled test (O/E 1.66), and neither mode is confirmed (ADR-0001).
- **The random-split controls worked.** They caught an apparent pathway hit (sAML1 T8, padj 10⁻¹¹) as noise.
- **The power analysis names the limit and the remedy.** The limit is 1–3 molecules per cell; the remedy is depth or
  patients.
- **One seen lead motivates the new design.** The PALM11E T3 subclone sits differently across Louvain clusters, which
  survives depth matching (p 0.0075). It is not a finding.

**Not to be presented as positive:**
- the composition difference "at every target" (it is confounded with depth);
- the sAML1 T8 cell-type shift;
- any DE gene or set;
- a PALM11E–sAML1 replication.
