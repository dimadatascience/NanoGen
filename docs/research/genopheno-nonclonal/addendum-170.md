# Carrier fraction by cell state: pre-registration addendum (#170, Stage A)

The addendum required by [`decisions-166.md`](decisions-166.md) §8, for
[#170](https://github.com/dimadatascience/NanoGen/issues/170). Terms are as in [`CONTEXT.md`](../../../CONTEXT.md).
Targets appear as T-ids only. Gene symbols, positions and per-cell data stay on HPC
(`qgp_nonclonal/cf/private/`, mode 750).

**This commit precedes every gate run on real data and every fit.** The code that will run them is in
[`cf/`](cf) at the tag **`gp170-addendum`**, which points to this commit. Any later change to that code or to the
constants in [`cf/cf_const.py`](cf/cf_const.py) is a protocol deviation, and the results report it as one.

**Every result on the current data is *pre-specified, not blind*.** It can estimate, not confirm (decisions-166 §1).

## 1. How Stage A was computed

Stage A read only depth (covered tumour cells per `aggregated_ct` state), the negative controls, and genotype counts
**pooled over states** (gate 4, and the a and e used for power). No genotype was split by state at any target.

- **Steps:** `stage_a.py prep`, then `power` (an array job), `collect`, `option2` and `checksums`. HPC jobs:
  10053152, 10053158, 10053181 (a gate-4 cross-check), 10053188 and the collect and checksum jobs. Code checksums are
  in the job logs.
- **Tumour compartment:** the Leukemic scoring label (`common89.load`, set `leuk`).
- **States:** `aggregated_ct` ∈ {HSC_MPP, Early_myeloid, Late_myeloid}.
  - A state **qualifies** with ≥ 50 covered tumour cells at the target (n ≥ 1).
  - Tumour cells with any other label (e.g. Eo_baso_mast) are left out.

## 2. The seen inventory

As decisions-166 §1. Nothing in the current data is unseen:

- **Integration pages** `docs/15–25_integration_phenotype_genotype_*.html` (17–22 Nov 2026). They show the MUT/WT
  cell-type composition and a MUT-vs-WT DE contrast for every locus of every patient, AML5 T16 included.
- **`tables/agg_composition.tsv`** (Dec 2026): composition tests at PALM11E T3 and sAML1 T8/T1.
- **`aggregated_ct` was made primary** after it was seen that PALM11E differed only by Louvain cluster.

## 3. The funnel and the frozen eligible list

Source: [`cf/tables/stageA_targets.tsv`](cf/tables/stageA_targets.tsv) (every target of every in-scope patient).

**In scope:** PALM07E, PALM08E, PALM11E, PALM14E, AML4 and AML5.

**Excluded in advance:**

- sAML1, all targets: no valid clonal control (#171).
- PALM21E: no copy-aware CCF.
- PALM07E T3: its CCF interval [0.72, 1.12] lies mostly ≥ 0.8.

**Non-clonal** follows `design.md` §2: not `clonal_frozen`, and not a WES CCF lower bound ≥ 0.8.

| target | CCF [95 % interval] | covered HSC_MPP / Early / Late | c_s (null flag) | pooled f [95 %] | a, e | a − e lower bound | power at Δf 0.2 | outcome |
|---|---|---|---|---|---|---|---|---|
| PALM07E T2 | 1.00 [0.78, 1.24] | 0 / 6 / 0 | 0.067 (flagged) | | | | | < 2 states |
| PALM07E T3 | 0.91 [0.72, 1.12] | 19 / 223 / 0 | 0.043 | | | | | excluded in advance |
| PALM07E T4 | 0.68 [0.49, 0.91] | 16 / 88 / 0 | 0.467 (flagged) | | | | | < 2 states |
| **PALM07E T5** | 0.59 [0.38, 0.86] | 83 / 537 / 0 | 0.049 | 0.68 [0.47, 0.88] | 0.26, 0.057 | **0.143** | | **fails gate 4** (bound < 0.15) |
| PALM08E T5–T11 | 0.11–0.24 | 0 / ≤ 2,411 / 0 | 0 | | | | | < 2 states (Early only) |
| PALM11E T2 | 0.63 [0.48, 0.79] | 0 / 0 / 0 | | | | | | < 2 states |
| PALM11E T3 | 0.51 [0.35, 0.69] | 82 / 757 / 193 | 0.167 (flagged) | 0.98 [0.84, 1.00] | 0.28, 0.15 | 0.000 | | fails gate 4 (bound; pooled f also inconsistent with CCF) |
| PALM11E T4 | 0.43 [0.32, 0.56] | 20 / 176 / 56 | 0 | 0.00 [0, 1] | silent | 0.000 | | fails gate 4 (silent allele) |
| PALM11E T5 | 0.40 [0.27, 0.55] | 109 / 1,002 / 210 | 0 | 0.00 [0, 1] | silent | 0.000 | | fails gate 4 (silent allele) |
| AML4 T5, T11 | 0.57, 0.49 | ≤ 1 cell | | | | | | < 2 states |
| AML5 T4 | 0.60 [0.38, 0.83] | 21 / 72 / 0 | 0.742 (flagged) | | | | | < 2 states |
| AML5 T8, T11 | 0.74, 0.76 | ≤ 36 per state | | | | | | < 2 states |
| AML5 T13–T15 | no WES call | ≤ 1 cell | | | | | | no CCF baseline |
| **AML5 T16** | 0.18 [0.08, 0.34] | 407 / 749 / 0 | 0.103 (flagged) | 0.21 [0.19, 0.24] | 0.97, 0.005 | **0.915** | **1.00** | **eligible** |

**The frozen eligible list is one target: AML5 T16.** It is not a driver, and it is an SNV.

- **Subclone:** AML5:S1, with T16 as its marker. No other AML5 target is eligible, so there is nothing to group.
  The WES copy state at T16 does not mark it as a CNV subclone.
- **States tested:** HSC_MPP vs Early_myeloid. Late_myeloid is not Leukemic-labelled in AML5.
- **Power:** 1,000 of 1,000 simulated datasets rejected at Δf 0.2 ([`power_pairs.tsv`](cf/tables/power_pairs.tsv)).
  This used the target's own depths, a = 0.97, e = 0.005, ρ = 0.768, f0 = 0.18 and the permutation test (199 draws).

**The expected leading candidate, PALM07E T5, misses gate 4 narrowly.**

- The lower 95 % profile bound of a − e is 0.143, against a bar of 0.15. The point estimate is 0.20 [0.143, 0.298].
- A cold-start grid confirmed this (`verify_gate4.py`, job 10053181).
  - The dense multi-start maximum matches the fit exactly (log-likelihood −580.952).
  - The deviance crosses 3.84 between a − e = 0.140 and 0.145.
- No threshold is relaxed (issue #170).
- A rough scaling for the lab request (§10): the interval width goes as 1/√cells, so about 2× the covered cells at
  T5 would put the bound near 0.16.

**AML5 T16's flagged null is the main risk.**

- Its negatives read MUT in 13 of 126 molecules (c_s 0.103).
- Its tumour non-carriers pin the joint background at e = 0.005. The tumour cells dominate the joint likelihood.
- Gate 3 (the negative-control pseudo-state) tests this conflict directly. Its pass rule is fixed below, before it
  runs.

## 4. ρ (held out by patient)

- **Source:** the q113 C7 v3 beta-binomial fits at the 7 SNV referent targets of #114.
  ([`rho_referent.tsv`](cf/tables/rho_referent.tsv)): PALM08E T4, PALM14E T6/T7, AML5 T1/T3, sAML1 T9/T10.
- **Per patient:** the median over the referent targets of the *other* patients
  ([`rho.tsv`](cf/tables/rho.tsv)).
  - **AML5:** 5 targets (its own T1, T3 held out). ρ = **0.768**; the interquartile values 0.763 and 0.808 are
    sensitivities.
  - **PALM07E / PALM11E / AML4:** none of their own targets is in the referent, so ρ = 0.768 (IQR 0.459–0.810).
- **Parameterisation:** that of C7. s = (1 − ρ)/ρ, and ρ is capped at 0.98.

## 5. Model and test, as implemented

The code is [`cf/cf_lib.py`](cf/cf_lib.py), with unit tests in `cf/test_cf_lib.py` and an end-to-end smoke test in
`cf/test_pipeline_smoke.py`.

**Model:**

- **Carrier cells:** m | n ~ BetaBinomial(n, a, ρ).
- **Non-carrier cells:** m | n ~ Binomial(n, e), where e = P_s + c is the background rate.
- **The negatives** are a state with f = 0, so e is shared and estimated jointly.
- **a** is one value per target, constrained to a > e.

**Primary test:** the likelihood-ratio statistic for f equal across states, with a and e fixed at their pooled
(null) MLE.

- With a and e shared, this null is exactly "θ_s equal across states".
- It is calibrated by permutation of state labels within exact depth n (n ≥ 5 pooled), each cell keeping its (m, n).
- **B = 10,000.** p = (1 + #≥)/(1 + B).

**Secondary test:** a parametric bootstrap under the fitted null.

- It redraws the negatives' and the tumour cells' counts at their own depths, then refits a and e on every replicate.
- **B = 2,000,** split into array tasks of 100.

**Multiplicity:** Holm at α 0.05 over the frozen markers. That is one test, AML5 T16.

**f_s:**

- Profile-likelihood 95 % intervals in the full model (a and e profiled out).
- Where a profile reaches 0 or 1, the interval is the nonparametric bootstrap percentile (1,000 draws, cells
  resampled within state).
- f_s is reported as **model-dependent** under a and ρ.

**Δf** (each pair of states): bootstrap 90 % and 95 % intervals.

- **Equivalence bound: |Δf| ≤ 0.20.** A result is called *flat* only if the 90 % interval of every pairwise Δf lies
  within ±0.20.
- A non-rejection that is not flat is *inconclusive*.

**Sensitivities** (decisions-166 §4.5). Each never overrides the primary.

- e fixed at P_s + c_s (point);
- e fixed at P_s + c_ub, the one-sided 95 % Clopper–Pearson bound;
- e fixed at P_s + 1.66 c_s;
- ambient contamination: e per cell × median(nCount)/nCount, by nCount decile;
- ρ at its held-out q25 and q75;
- a free per state (each state fitted alone with the negatives);
- f_s relative to the clonal control's f_s in the same state (AML5 T3).

A sensitivity is **not robust** if its permutation decision at α 0.05 differs from the primary's, or any pairwise Δf
changes sign. It is then labelled "not robust to <sensitivity>". The sensitivities use 2,000 permutations.

**Louvain:** descriptive only. AML5 had no Louvain labels, so they were computed here.

- The recipe and seed are those of `design.md` §5 (`gp_lib.R`, seed 20261218): 1,940 Leukemic cells, 8 clusters.
  It is genotype-blind.
- Clusters with ≥ 50 covered cells are states.
- Its p-values never enter Holm.

**Option 2 is dropped.** The spike-in power is 0.54, below 0.8 ([`option2_spikein.tsv`](cf/tables/option2_spikein.tsv)).

- The spike-in was computed before any look and read no expression.
- **Soft genotype:** the pooled posterior P(carrier | m, n), with true carrier status drawn from it.
- **Score:** N(0, 1) + 0.25 SD in carriers, regressed on the soft genotype plus state.
- **Threshold:** α 0.05/50 (the Hallmark sets), 1,000 simulations.
- It is not run as an exploratory analysis either.

## 6. Validation gates (Stage B), with fixed pass rules

| gate | where | pass rule | draws and seed |
|---|---|---|---|
| 1. Simulation | AML5 T16, real depths | **correct model:** type I ≤ 0.06 at Δf 0 and coverage of every per-state 95 % interval ≥ 0.93 | 2,000 simulations per scenario × Δf ∈ {0, 0.1, 0.2, 0.3}; permutation 199 per simulation |
| 1, misspecified | same | reported; a scenario whose type I is > 0.06 labels the result "not robust to <scenario>" | ρ × 0.5, ρ × 2, tumour background × 1.66, background × 0.5 / 1.5 by state, a ± 0.1 by state at f 0.5 |
| 2. Clonal positive control | **AML5 T3** (clonal SNV, null not flagged, 271 / 610 covered) | permutation p > 0.05 **and** every per-state interval covers 1 (upper bound ≥ 0.999) | 10,000 permutations |
| 3. Negative-control pseudo-state | the negatives at AML5 T16 (57 cells, 126 molecules) | split 50/50 by cell; one half is the f = 0 state, the other a pseudo-state with free f (tumour cells pooled). **Upper 95 % bound of f ≤ 0.10** | split seed below |
| 4. RNA–DNA detectability | done above | lower bound of a − e ≥ 0.15 and pooled f interval intersecting the WES CCF interval | – |

Notes on reading gate 1:

- **The pass rule follows decisions-166 §6.1** applied to the correctly specified model.
- **The misspecified scenarios** test how robust f_s and the test are. Their type I and coverage are reported in
  full.
- **"Background varying by state" breaks f-equality by design.** It makes θ_s unequal while the f_s are equal, so a
  rejection there is a rejection of the tested null (θ equal), not a type I error of it. It is reported and labelled
  that way, and never counted as a gate 1 failure.
- **Δf placement:** states 0 and 1 (Stage A order) at f0 ± Δf/2.

**WES CCF intervals:** where the WES table gives none (all patients except PALM07E), the interval is a 95 %
Clopper–Pearson interval on the WES VAF, scaled by CCF/VAF. This is the "binomial" source of #113 C7.

**PALM14E T6/T7** also qualify as positive controls. PALM14E has no eligible target, so they are not run.

## 7. Decision table

| outcome | scope | action |
|---|---|---|
| eligible list empty | global | stop; report; lab request. (Not the case: AML5 T16.) |
| gate 1 fails (correct model) | target | one documented model revision, committed before any fit; rerun gate 1; if it fails again, the target is not fitted |
| gate 1: a misspecified scenario with type I > 0.06 | target | fit; label "not robust to <scenario>" |
| gate 1: coverage < 0.93 in a misspecified scenario | target | fit; label f_s "not robust to <scenario>"; the test is unaffected |
| gate 2 fails | patient | stop that patient's fits; report; no revision against the same control |
| no positive-control target | patient | fit; label "no positive control" (does not apply: AML5 has T3) |
| gate 3 fails | patient | stop that patient's fits; report; no revision |
| gate 3 not computable (< 2 negative cells per half) | patient | treat as a failure |
| all gates pass, Holm rejects | target | report f_s with CIs, Δf, sensitivities; worded per decisions-166 §2; *pre-specified, not blind* |
| all gates pass, no rejection, flat | target | report as flat within ±0.20 |
| all gates pass, no rejection, not flat | target | report as inconclusive |
| a sensitivity disagrees | target | label "not robust to <sensitivity>"; the primary stands |
| secondary (bootstrap) disagrees with primary | target | report both; the primary governs |

Since there is only one eligible patient, a gate 2 or gate 3 failure ends Stage C. The report and the lab request
follow.

## 8. Numbers fixed here

[`cf/cf_const.py`](cf/cf_const.py) holds every value.

**Seeds:**

- power 1701001, gate 1 1701002, gate 3 split 1701003, permutation 1701004, bootstrap 1701005, CI bootstrap 1701006,
  sensitivities 1701007;
- each array task or target uses `SeedSequence([seed, …])`;
- Louvain: 20261218 (the existing recipe).

**Draws:**

- power 1,000 per pair (199 permutations each);
- gate 1: 2,000 per scenario;
- primary permutation 10,000;
- parametric bootstrap 2,000;
- CI and Δf bootstrap 1,000;
- sensitivity permutations 2,000.

**Thresholds:**

- ≥ 50 covered tumour cells per state, ≥ 2 states;
- gate 4: a − e lower bound ≥ 0.15;
- power ≥ 0.8 at Δf 0.2;
- gate 1: type I ≤ 0.06, coverage ≥ 0.93;
- gate 3: f upper bound ≤ 0.10;
- equivalence ±0.20;
- Holm α 0.05.

## 9. Data checksums

[`cf/tables/checksums.tsv`](cf/tables/checksums.tsv) holds sha256 of 57 files:

- the v3 run (calls and targets) of each in-scope patient;
- the negative-control and QC lists;
- the Leukemic scoring labels;
- the `aggregated_ct` labels (`q96_pheno/*_pheno.tsv`);
- the Louvain labels (PALM11E, AML5);
- WES;
- the ρ sources;
- the driver list;
- the Stage A per-target table and count tables.

The AML5 entries that Stage B and C read:

| what | sha256 (first 16) |
|---|---|
| v3 run, AML5 | `a856d46fd692bd65` |
| v3 run targets, AML5 | `9d4930f3327b5e08` |
| negative-control list, AML5 | `6e04f3b0736a72ad` |
| scoring labels (Leukemic), AML5 | `bad6d2063a178adb` |
| `aggregated_ct` labels, AML5 | `338ff4075cf8c0b7` |
| Louvain labels, AML5 | `59c28db440ab58f8` |

## 10. What follows

1. **Stage B:** gate results in their own commit, before any fit.
2. **Stage C,** only if gates 2 and 3 pass for AML5. The fits go in a separate commit.
3. **The lab request** (decisions-166 §10): drafted after Stage B/C, naming the depth needed.
