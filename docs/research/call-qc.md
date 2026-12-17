# Call-layer QC: frozen catalogue metrics and the k_min inputs (#113, map #106)

Aggregate numbers only; targets as T1…Tn. Definitions: [`qc-catalogue.md` @ f10195c](https://github.com/dimadatascience/NanoGen/blob/f10195c718603dee0dfb5a403933ac0650201549/docs/research/qc-catalogue.md) §1, §3, §4, amended at `70a71bd` (target-class key, SHA-256 `1f55a033…`, checked at run time).
Code: `docs/research/call-qc/` (`callqc113.py`, `collect113.py`, sbatch wrappers) on this branch. Outputs: HPC `q113_callqc/out/full/` (per patient) and `out/full/collect/` (alarms, flags, noise floor, k_min tables). README section "ticket 113".

## Inputs and checks

- **v1:** `main` @ `9fe147a` on the canonical BAMs (#109); second PALM14E run for δ_noise.
- **v3:** `genotype-v3` @ `61d8809` (q79).
- **v3-ub:** q94, re-called here with `call()` from `P_null_ub`.
  - It reproduces the frozen q94 totals in all 8 patients: 0 genotype differences, and the MUT/WT counts equal `checks.json`.
- **Compartments:** QC cells only, as `common89.load` defines them: tumour = Leukemic, negative-control = T/B/NK list, ambiguous = Ambiguous. Cells in no compartment are excluded.
- **Join:** every v3 row has exactly one v1 row; the join key is (cell, T).
- **CIs:** paired cell bootstrap, B = 1000, cells resampled within patient × compartment, every version on the same resample.
  - Fixed weights = each target's v1 covered pairs in the compartment, taken from the full data.
  - The headline C1 estimate is fixed-weight on pairs covered in both versions. The natural-weight, all-covered estimate is kept beside it.
- **δ_noise:** from the PALM14E v1 run pair, per compartment × variant class, as the largest absolute end of the 95 % CI.
  - Tumour SNV MUT→WT: 0.009.
  - C11 and C12 have no myeloid-restricted stratum in PALM14E, so they take its all-target value.

## Headline flags (flag rule: fired in ≥ 2 evaluable patients, or in PALM14E alone)

| Alarm | Transition / version | Fired / evaluable | Flag |
|---|---|---|---|
| C1 tumour MUT→WT at clonal targets > max(0.02, δ_noise) | v1→v3 | 4/5 (PALM08E, PALM11E, PALM14E, AML5) | **yes** |
| C1 tumour MUT→WT | v3→v3-ub | 0/5 | no |
| C1 removal selectivity (negative ÷ tumour) CI wholly < 2 | v1→v3 | 3/5 (PALM11E, AML5, sAML1) | **yes** |
| C1 removal selectivity | v3→v3-ub | 0/0 (no patient has ≥ 30 negative-control v3 MUT calls at clonal targets) | not evaluable |
| C2 cross-target MH OR CI wholly > 1.5 | v1→v3 / v3→v3-ub | 0/4 / 0/4 | no |
| C6 (indel own-ALT − strict-ALT) | — | **not computed**: needs per-read site entries from the read-level dump (#110) | — |
| C7 mixture π vs WES CCF | v1 / v3 counts | 0/3 / 0/3 | no |
| C10a class ratio (LP ÷ MR) CI wholly > 2 | v1 / v3 | 1/4 (PALM11E) / 0/3 | no |
| C10b v3→v3-ub tumour removal, LP − MR > 0.05 | v3→v3-ub | 0/3 | no |

**Reading:**
- **v1→v3 tumour MUT→WT, fixed-weight, clonal targets:**

  | Patient | Rate |
  |---|---|
  | PALM08E | 0.36 |
  | PALM11E | 0.60 (T1, the clonal indel) |
  | PALM14E | 0.21 |
  | AML5 | 0.031 |
  | sAML1 | 0.020 |

- **v3→v3-ub moves no tumour MUT call to WT.** All of its removal goes to NA: 0.06 to 0.41 of v3 tumour MUT calls at clonal targets.
- **C2 says the v1→v3 losses are not real tumour calls in disguise.** For a lost call, the odds that the same cell is MUT at another clonal target are lower than for a retained call: MH OR 0.76 to 0.91, all CIs reaching below 1.5.
- **PALM14E v3→v3-ub OR is 1.61 [0.91, 3.16]** with all pairs, and 0.93 with pairs inside the phased locus T3–T5 excluded (sensitivity column).

## Supporting and per-target alarms (shown, not counted)

| Alarm | Fired / evaluable | Where it fired |
|---|---|---|
| C1u all-target tumour MUT→WT, v1→v3 | 5/5 strata (PALM07E, PALM21E) | Same direction as C1 |
| C1u, v3→v3-ub | 0/4 | — |
| C3 (v3 ≥ v3-ub model sensitivity) | 0/13 | — |
| C5 (v3-ub NA ≥ v3 NA) | 0/152 strata | — |
| C7s (call-based clone fraction vs CCF) | 0 | — |
| C8 (v3 UMIs per covered cell ≤ v1) | 0/24 | — |
| C12 (false-MUT rate order) | 0 | — |
| C11 (FDR order) | 1/6 | PALM21E SNV, v3-ub vs v3 |
| C4 (allele fraction outside 0.25–0.75) | 4 targets, under both count sets | AML5 T1 and PALM08E T4 (SNV), PALM11E T1 and sAML1 T11 (indel) |

C12 seed-median false-MUT rate in negative cells, all targets:

| Version | Range |
|---|---|
| v1 | 0.075–0.40 |
| v3 | 0–0.11 |
| v3-ub | 0–0.064 |

## Implementation choices where the catalogue is silent

1. **C7 CCF CI.** Copy-aware CCF ± 1.96 × PyClone CCF std. Where that std is missing (the AML patients, sAML1, PALM08E T3, PALM11E T1), a Clopper–Pearson CI on the WES VAF, scaled by copy-aware CCF ÷ VAF. That binomial CI alone would leave only 3 targets with half-width < 0.15.
2. **C7 ε at lymphoid-plausible targets.** P_s from the v3 targets table, plus the pooled myeloid-restricted negative-cell rate over all 8 patients, per count set: v1 0.0595, v3 0.0675. ε is fixed from the full data, not redrawn per resample.
3. **C7 patient-level alarm.** C7 is defined per target, so a patient counts as fired when any of its evaluable targets fires.
4. **D3 denominator.** "Covered at k = 2" is read as pairs with a non-NA call under the current rule.
5. **D4.** Primary: the clone fraction among cells with n ≥ k_min. Also given: the k_min rule variant, where a WT call with m = 0 needs k ≥ k_min.
6. **D1 plateau.** Weighted fit of c + b·e^(−λ(n−2)) over n = 2…8. The plateau n is the first n where the fitted excess is < 0.02. The fit is unstable where no plateau is reached by n = 8.
7. **C5 reasons (i)/(ii).** The call tables cannot tell "no covering unit" from "sub-n_min / discarded" when OTH and MIS are both 0. Reason (ii) is therefore only its OTH/MIS-only part; the rest sits in (i).

## Caveat on C7, C4 and D2

The joint ML fit sits at π ≈ 1 for most clonal targets, with large within-cell overdispersion: ρ is 0.6 to 0.98. With overdispersion that strong, the beta-binomial mutant component itself puts mass at m = 0, so π and ρ trade off.

The profile-likelihood rule still marks many targets identifiable. In that case "no C7 alarm" mainly says π is consistent with CCF ≈ 1, and C7 has little power to detect under-calling.

D2 inherits this. Under the fitted (a_t, ρ), P(het cell reads WT | k) barely falls with k: PALM14E T6 goes from 0.43 at k = 2 to 0.36 at k = 8. If some of ρ is really π < 1, D2 overstates dropout.

## Decision inputs for k_min (#114): tumour, clonal targets, per patient

### α referent (frozen)
The 10th percentile of v3 a_t over C4-evaluable clonal targets, with PALM14E T3–T5 counted once:

| Variant class | Targets | a at P10 | P(het reads WT \| k), binomial: k = 2…5 | Beta-binomial at median ρ: k = 2…5 |
|---|---|---|---|---|
| SNV | 7 | 0.347 | 0.43, 0.28, 0.18, 0.12 | 0.60, 0.57, 0.55, 0.54 |
| indel | 3 | 0.102 | 0.81, 0.72, 0.65, 0.58 | 0.86, 0.84, 0.83, 0.82 |

### D3: coverage cost
WT calls lost (WT → NA) as a share of calls at k = 2, tumour cells, clonal targets:

| Patient | v1 (k_min 3/4/5) | v3 (k_min 3/4/5) | v3-ub (k_min 3/4/5) |
|---|---|---|---|
| PALM08E | 0.17/0.23/0.26 | 0.17/0.29/0.39 | 0.18/0.30/0.40 |
| PALM11E | 0.07/0.13/0.17 | 0.16/0.30/0.41 | 0.16/0.30/0.41 |
| PALM14E | 0.05/0.07/0.09 | 0.09/0.14/0.19 | 0.11/0.17/0.23 |
| AML5 | 0.04/0.05/0.06 | 0.12/0.13/0.13 | 0.17/0.18/0.18 |
| sAML1 | 0.04/0.06/0.07 | 0.23/0.30/0.34 | 0.28/0.36/0.41 |

Negative-control cells lose more: v3 at k_min 5 loses 0.50–0.77 of their calls, across patients.

### D4: clone-fraction shift
Tumour cells, clonal targets, call-based clone fraction among cells with n ≥ k_min, relative to k = 2:

| Patient | v3: k_min 3/4/5 |
|---|---|
| PALM08E | ≤ 0.01 |
| PALM14E | ≤ 0.02 |
| PALM11E | +0.04/+0.07/+0.11 |
| AML5 | +0.13/+0.13/+0.12 |
| sAML1 | +0.14/+0.23/+0.27 |

### D5: WT calls from the `m ≥ min_mut_umis & p ≥ 0.9` clause
Tumour cells, clonal targets:

| Patient | v1 | v3 | v3-ub |
|---|---|---|---|
| PALM14E | 0 | 112 (24 % of WT) | 118 |
| AML5 | 0 | 25 (30 %) | 25 |
| sAML1 | 0 | 12 | 17 |
| PALM08E | 0 | 0 | 18 |
| PALM11E | 0 | 0 | 0 |
| AML4 | 0 | 0 | 0 |

v1's negative-binomial rule never calls a cell with m ≥ 1 WT.

### Full tables
Per target, per compartment and with CIs, in `out/full/collect/kmin_D{1,2,3,4,5}.tsv`, `kmin_D1_plateau.tsv` and `kmin_alpha_referent.tsv`.
