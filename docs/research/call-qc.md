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

## Caveat on C7 and C4 (and the D2 model)

The joint ML fit sits at π ≈ 1 for most clonal targets, with large within-cell overdispersion: ρ is 0.6 to 0.98. With overdispersion that strong, the beta-binomial mutant component itself puts mass at m = 0, so π and ρ trade off.

The profile-likelihood rule still marks many targets identifiable. In that case "no C7 alarm" mainly says π is consistent with CCF ≈ 1, and C7 has little power to detect under-calling.

D2 is computed under the same fitted (a_t, ρ), so it inherits this model dependence. The k_min ticket should weigh it with that in mind.

## Decision inputs for k_min (#114): sealed

The catalogue (§4) requires #114 to state the numeric α and the maximum coverage cost **before** D1–D5 are opened. This summary therefore gives only where the tables are, not their values.

**Disclosure.** The first commit of this file (`ff3b1d0`) and the working session of #113 showed D2–D5 values. This commit seals them. #114 records that breach.

| Input | File (HPC `q113_callqc/out/full/collect/`) | Content |
|---|---|---|
| D1 | `kmin_D1.tsv`, `kmin_D1_plateau.tsv` | WT-call rate by n = 2…8 (8 = ≥ 8), tumour cells, clonal targets, per patient × class × version, with CI. Weighted plateau fit c + b·e^(−λ(n−2)); plateau n = first n with fitted excess < 0.02 |
| D2 | `kmin_D2.tsv` | P(het cell reads WT \| k) = BB(0 \| k; a_t, ρ_t) from the C7 joint fit, per clonal target × count set, with CI |
| α referent | `kmin_alpha_referent.tsv` | 10th percentile (numpy linear) of v3 a_t over C4-evaluable clonal targets (≥ 100 tumour cells with n ≥ 3), PALM14E T3–T5 once, per variant class: SNV 7 targets, indel 3 targets. P(het reads WT \| k) at that a is given both binomially and as a beta-binomial at the median ρ |
| D3 | `kmin_D3.tsv` | WT → NA share of the calls at k = 2, per k_min ∈ {3, 4, 5}, per compartment, clonal and all targets, per version |
| D4 | `kmin_D4.tsv` | Clone-fraction shift vs k = 2. Primary: among cells with n ≥ k_min. Also: the k_min rule variant |
| D5 | `kmin_D5.tsv` | Count (and share of WT calls) of WT calls from the `m ≥ min_mut_umis & p ≥ 0.9` clause, tumour cells, clonal targets, per version |
