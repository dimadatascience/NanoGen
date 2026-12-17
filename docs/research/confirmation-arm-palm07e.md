# §9 supplementary arm: PALM07E T1 and T3

Ticket [Score the §9 supplementary arm for PALM07E T1/T3](https://github.com/dimadatascience/NanoGen/issues/133). Scope, labels, scoring order, the "disagree" definition and the deviations were fixed before scoring, in the [decisions comment](https://github.com/dimadatascience/NanoGen/issues/129#issuecomment-7815945691) of [PALM07E has WES: supplementary tumour-side arm for clonal T1–T3](https://github.com/dimadatascience/NanoGen/issues/129).

- **Rules:** [`confirmation-preregistration.md`](https://github.com/dimadatascience/NanoGen/blob/e6f629f/docs/research/confirmation-preregistration.md) at `e6f629f`, §9, which applies the identical §5–§6 rules to late inputs. The result is reported beside the verdict and **cannot change it**.
- **Verdict it sits beside:** [`confirmation-verdict.md`](confirmation-verdict.md), §7.
- **Patient data:** aggregate numbers only; targets are T1…Tn.

## Answer in brief

**The arm agrees with the main arm.** Both contenders pass the §6.3 precision gate at T1 and at T3, just as both pass at every gated locus of the main arm. So no fresh confirmation effort is triggered.

| PALM07E | covered Leukemic cells | n_s | π̂ / f̂ | v3: O_T, FDR | v3-ub: O_T, FDR | v3-ub loss |
|---|---|---|---|---|---|---|
| T1 | 247 | 408 | 0.42 / 0.91 | 101, **0.082 pass** | 101, **0.069 pass** | 0 % |
| T3 † | 242 | 115 | 0.35 / 0.85 | 81, **0.141 pass** | 75, **0.111 pass** | 7.4 % |
| **arm** | | | | 182 | 176 | **3.3 %** |

† **CCF bound straddles 0.8** (non-gating): see [T3 margin](#t3-margin-wes-only).

**Scope line of the arm:** "§9 supplementary arm: per-target precision on 2 covered, signal-bearing loci in 1 patient (PALM07E). 1 under-covered (T2) and 0 no-signal targets are listed."

- **§6.5** ("fewer than 3 patients keep a gated locus") does not apply to a one-patient arm.
- **Combined, supplementary only:** 8 + 2 loci in 5 patients. The pooled loss is 2,425 / 2,716 = **10.7 %**, against 11.2 % in the main arm. It is still above the 5 % cap. The verdict's scope line and §6.1 table are not edited.
- **Labels:** no new site exception, fragility change or weak-null flag. Calibration is byte-identical to the main arm (see [Implementation check](#implementation-check-exact-match)). Neither locus has a thin null: n_s is 408 and 115.

**Sensitivity lines:**
- **T3 at ASCAT purity 0.44:** CCF 1.01, still clonal, and the label would not apply.
- **T3 dropped:** the arm is 1 locus (T1) in 1 patient. Both contenders pass there, and the loss is 0 %.

Reported, not gating:
- Detection efficiency: T1 0.92 (v3) / 0.93 (v3-ub), T3 0.88 / 0.83.
- Undetermined fraction among covered Leukemic cells: T1 0.48 / 0.48, T3 0.53 / 0.55.

## Inputs

### Same diagnosis sample (deviation 5)

The WES tumour/normal and single-cell library 2 come from the **same PALM07E diagnosis sample**:
- **Lab sheet.** PALM-07 has exactly two 10x libraries ("PALM-07" and "PALM-07 bis"). They were prepared on the same date with consecutive lab IDs, and the sheet holds no other PALM-07 sample. The WES coverage (tumour 344.5×, normal 118.3×) is recorded on the PALM-07 row, and the "bis" row has none. So the WES belongs to the patient's only sample, not to a separate one.
- **WES ID key** (first sheet). PALM-07's WES tumour is a bone-marrow sample with disease phase "Diagnosis", and its normal is germline. [#121](https://github.com/dimadatascience/NanoGen/issues/121) traced both DRAGEN runs back to these S-numbers.
- **Consistent with it.** The PALM07E panel was designed from this WES. The frozen stage-1 tumour MUT fractions (q_T, fixed before scoring at `155b5cd`) show the WES alleles in library-2 Leukemic cells at T1, T3 and T5.

### Clonal and tumour-evaluable sets

- **Clonal (#77's frozen rule, applied by #121):** T1 (CCF 1.08), T2 (1.00), T3 (0.91). Purity 0.49; all five targets are PASS and ASCAT 1/1.
- **Tumour-evaluable (§6.1, ≥ 100 covered Leukemic cells in `pool86.tsv` @ `546386e`):** T1 (299), T3 (285).
- **Under-covered:** T2 (9). It is also §5.4-flagged in the frozen flags (q_T = 0), so it is listed and not scored.

### T3 margin (WES only)

The yardstick is the one [#87](https://github.com/dimadatascience/NanoGen/issues/87) applied to the AML loci: the 95 % Wilson interval on VAF, scaled by 2/p, with purity held fixed. From `wes133.py` (`out/wes133.txt`):

| target | WES depth | CCF | 95 % bound | straddles 0.8 | CCF at ASCAT 0.44 |
|---|---|---|---|---|---|
| T1 | 211 | 1.08 | 0.86–1.34 | no | 1.21 |
| T2 | 237 | 1.00 | 0.79–1.24 | yes | 1.11 |
| T3 | 301 | 0.91 | 0.73–1.12 | **yes** | 1.01 |

T3 is gated on the point estimate, which is the rule. The label does not gate.

### PALM21E (exploratory line, gates nothing)

PALM21E stays out ("none"). #77's rule needs copy-neutral loci, and every PALM21E target is at DRAGEN CN 3–4. Copy-aware CCF at multiplicity m = 1…M (M = CN − minor CN where DRAGEN gives one, else CN), at the descriptive purity 0.65:
- **2 of 12 targets are clonal at every multiplicity:** T1 (§5.4-flagged) and T2 (unflagged).
- **1 is subclonal at every multiplicity:** T12.
- **9 flip:** T3–T11.

The tally is the same at DRAGEN purity 0.62.

## Scoring order (§6.2)

1. **`3371676`:** the wrapper and stage 1. The §6.2 mixture fit for T1 and T3 ran on the v3 counts and was committed and pushed before any contender's outcome was computed. Both targets carry signal: T1 π̂ 0.42, f̂ 0.91 against ρ₀ 0.027; T3 π̂ 0.35, f̂ 0.85 against ρ₀ 0.044.
2. **`b63a312`:** stage 2 and the arm summary, committed and pushed before the `6a9a9fd` PALM07E rows were opened.
3. **This commit:** the exact-match check against `6a9a9fd`.

Nobody in this effort read the PALM07E rows of #89's `targets.tsv` before step 3.

## Implementation check: exact match

`arm133.py check` compares every output with #89's at `6a9a9fd`. It skips only the columns that depend on the overridden sets: `tumour_evaluable`, `clonal`, the mixture fit, efficiency and `no_signal`.

- **`targets.tsv`:** all 83 rows × 64 columns are identical. That includes the 5 PALM07E rows: O_T, E_T and FDR of both contenders, calls in negatives and undetermined fractions.
- **Pooled calibration, per-seed, per-patient, site screen, zero-information, stage-1 flags:** identical. Calibration therefore did not move.
- **Stage-1 implementation checks** (re-calls reproduce every run's `genotype` column; c_s drift ≤ 1.1e-16) are identical to `155b5cd`. `genotyping.py` has the same md5 as #89's run.
- **The checker's first run failed, and the fault was in the checker.** It compared `stage1_flags.tsv`'s `tumour_evaluable` column, which differs by design on exactly 19 rows (the main arm's 17 targets plus the arm's 2). The checker was fixed to skip set-dependent columns in every file, and the second run passes. Both runs are kept: `out/check133_run1.txt` and `out/check133.json`.

## Disclosed deviations

1. The WES existed before the pre-registration and was missed; it was **found late, not delivered late**. It is filed under the lab's sample alias, not the study ID.
2. The clonal set comes from #77's frozen rule, applied by the WES audit ([#121](https://github.com/dimadatascience/NanoGen/issues/121)), not by #77 itself.
3. The outcomes existed (at `6a9a9fd`) but were unread when the no-signal fit was committed.
4. The wrapper overrides #89's hard-coded target sets (`CLONAL`, `TUMOUR` in `common89.py`). Nothing else changes, and `check_fixed_sets()` re-derives and asserts the override from the frozen proxy table.
5. The WES tumour/normal and library 2 were confirmed to come from the same diagnosis sample (above).

## Reproduction

- **Code:** `docs/research/confirmation-arm-palm07e/`:
  - `wes133.py`: WES only;
  - `arm133.py`: the wrapper, with stages `stage1`, `stage2`, `summary` and `check`;
  - `run133.sbatch`.
- **Frozen modules:** #89's `common89.py`, `nosignal89.py`, `score89.py`, `score_lib.py` and `pool86.tsv` at `23e407c`, copied unmodified. Their md5s are in each job log.
- **Runs:** HPC working folder `q133_arm/`, `short` partition, 1 CPU, 8 GB, under 20 s per stage. Jobs: 9996596 (wes), 9996597 (stage 1), 9996615 (stage 2), 9996617 (summary), 9996623 (check, first run) and 9996632 (check).
- **Image:** the pinned v3 image of #89, with `call` imported from `genotype-v3`@`61d8809`.
- **Outputs:** `out/`. The arm's own `verdict.json` is score89's generic output on a one-patient tumour set; it is not a verdict, and `arm133.json` is the arm's summary.
