# Report (A): QC of UMI collapse and genotyping, aggregate summary ([#159](https://github.com/dimadatascience/NanoGen/issues/159), map #106)

Aggregate numbers only; targets as T1…Tn. Built by `docs/research/report-a/build149.py` from the same inputs as the HTML report (HPC `q149_report/out/report_A.html`, build `0f370a8`). Design: #149. Descriptive: no pass bar, no verdict, no pick between v3 and v3-ub.

Quoted, not re-adjudicated: [confirmation verdict @ c637110](https://github.com/dimadatascience/NanoGen/blob/c637110/docs/research/confirmation-verdict.md) §1, rule 4: neither contender is confirmed; v3 stays provisional (pooled O/E 1.66); v3-ub passes calibration (O/E 0.63) but loses 11.2 % of gated tumour calls.

## In short

- The new UMI grouping (v2, shared by v3 and v3-ub) does not split molecules, and the short-read check finds almost no wrong merges.
- Two UMI-layer flags. U3: some clusters hold both alleles, equally under v1 and v2, so grouping is not the cause. U6: more wide v2 clusters than chance, most likely single molecules with many UMI errors; unchecked in the three AML patients.
- Two call-layer flags, both v1→v3: v3 turns many of v1's tumour MUT calls into WT (4/5), and removes calls from tumour and control cells at similar rates (3/5). v1 calls 1.7–4.2 times as many MUT cells as v3, and C2 finds no sign that the lost calls were real.
- v3→v3-ub is within every limit. It mostly turns calls into NA; 14 go to WT, all through the old p ≥ 0.9 rule.
- k_min = 3. No SNV WT call from the old p ≥ 0.9 rule passes the test that replaces it.

## Every main check (patients over the limit / patients with enough data)

Re-derived from the per-patient tables and asserted equal to [umi-qc.md @ 20d0f27](https://github.com/dimadatascience/NanoGen/blob/20d0f27/docs/research/umi-qc.md) and [call-qc.md @ 550414a](https://github.com/dimadatascience/NanoGen/blob/550414a/docs/research/call-qc.md). Flag rule: over the limit in at least 2 patients, or in PALM14E. Readings are post hoc.

| layer | check (limit) | comparison | over limit / with data | over limit in | result | post-hoc reading |
|---|---|---|---|---|---|---|
| UMI | U1 over-split: v2 excess over the cross-cell null > 0.02 | v2 vs cross-cell null | 0/8 | – | within the limit | v2 does not split molecules (excess ≤ 0.012). |
| UMI | U2 over-split: v2 fraction > 0.10 | v2, short-read anchor | 0/5 | – | within the limit | v2 agrees with the short-read UMIs (PALM patients only). |
| UMI | U2 over-merge: (v2 − v1) − allowance > 0.02 | v2 vs v1, short-read anchor | 0/5 | – | within the limit | Almost no wrong merges (≤ 0.016). |
| UMI | U3 allele purity at SNVs: excess over reference > 0.02 | v1 vs negative-control reference | 2/4 | PALM11E, PALM21E | flag | Same under v1 and v2, so not caused by grouping. The reference is unreliable in PALM07E and PALM21E. |
| UMI | U3 allele purity at SNVs | v2 vs negative-control reference | 1/1 | PALM21E | over the limit, too few patients for a flag | Only PALM21E can be evaluated. |
| UMI | U6 cluster diameter > 4: v2 excess over chance > 0.01, headline strata | v2 vs chance collisions | 4/4 | PALM14E, AML4, AML5, sAML1 | flag | Probably single molecules with many UMI errors. Unchecked in the AML patients. |
| UMI | C6 indel own-ALT − strict-ALT > 0.02 | v1, indels | 0/2 | – | within the limit | No difference (0.000). |
| UMI | C6 | v2, indels | 0/0 | – | not enough data | Too few control-cell molecules to test. |
| call | C1 tumour MUT→WT at clonal targets > max(0.02, δ_noise) | v1→v3 | 4/5 | PALM08E, PALM11E, PALM14E, AML5 | flag | v1 over-calls; C2 finds no sign that the lost calls were real. |
| call | C1 tumour MUT→WT | v3→v3-ub | 0/5 | – | within the limit | Below threshold. 14 calls move to WT (PALM08E 13, sAML1 1). |
| call | C1 removal selectivity (negative ÷ tumour) CI wholly < 2 | v1→v3 | 3/5 | PALM11E, AML5, sAML1 | flag | v3 removes calls from tumour and control cells at similar rates. |
| call | C1 removal selectivity | v3→v3-ub | 0/0 | – | not enough data | Too few control-cell MUT calls to test. |
| call | C2 cross-target MH OR CI wholly > 1.5 | v1→v3 | 0/4 | – | within the limit | OR 0.76–0.91: the lost calls look like noise, not tumour. |
| call | C2 cross-target MH OR CI wholly > 1.5 | v3→v3-ub | 0/4 | – | within the limit | PALM14E 1.61; 0.93 without the phased locus T3–T5. |
| call | C10a class ratio (LP ÷ MR) CI wholly > 2 | v1 | 1/4 | PALM11E | over the limit, too few patients for a flag | PALM11E only. |
| call | C10a class ratio (LP ÷ MR) CI wholly > 2 | v3 | 0/3 | – | within the limit | Within the limit. |
| call | C10b v3→v3-ub tumour removal, LP − MR > 0.05 | v3→v3-ub | 0/3 | – | within the limit | Within the limit. |
| call | C7 mixture π vs WES CCF | v1 counts | 0/3 | – | within the limit | Within the limit, but the test has little power. |
| call | C7 mixture π vs WES CCF | v3 counts | 0/3 | – | within the limit | Within the limit, but the test has little power. |

**Does v3-ub over-correct?** v3-ub moves 14 tumour MUT calls at clonal targets to WT (PALM08E 13, sAML1 1), within the limit everywhere (0/5). Read counts are the same in v3 and v3-ub, so these come from the old p ≥ 0.9 WT rule, and none passes the het-exclusion test that replaces it. Every other call v3-ub removes becomes NA: 0.007–0.409 of v3 tumour MUT calls at clonal targets, depending on the patient. call-qc.md @ 550414a says no call moves to WT; that is wrong.

## U3 reference arm (ticket 157, post hoc, v1 strict)

| patient · class | reading | caveat |
|---|---|---|
| PALM07E · SNV | spread | reference not error-only across targets; U3 within the limit tells us nothing |
| PALM21E · SNV | spread | reference not error-only across targets; no exclusion column |
| PALM21E · indel | one target (T1) | sensitivity, T1 out of both arms: excess 0.054 (reference only 0.225) |

## k_min and the het-exclusion survivors

k_min = 3 for SNVs and indels, quoted from [`docs/versions.md` §17 @ bf37ccc](https://github.com/dimadatascience/NanoGen/blob/bf37ccc/docs/versions.md) (α = 0.10 not met; reached through the floor; indel WT-call plateau at k = 5; D3–D5 disclosed). Survivors of the replaced p ≥ 0.9 clause, reported only:

| compartment | class | a_ref | version | D5 calls | survivors | fail k < 3 | fail tail | tail only | k and tail |
|---|---|---|---|---|---|---|---|---|---|
| tumour | SNV | 0.347 | v3 | 148 | 0 | 143 | 148 | 5 | 143 |
| tumour | SNV | 0.347 | v3-ub | 171 | 0 | 163 | 171 | 8 | 163 |
| tumour | indel | 0.102 | v3 | 1 | 0 | 1 | 1 | 0 | 1 |
| tumour | indel | 0.102 | v3-ub | 7 | 0 | 1 | 7 | 6 | 1 |
| tumour | indel | 0.347 | v3 | 1 | 0 | 1 | 1 | 0 | 1 |
| tumour | indel | 0.347 | v3-ub | 7 | 5 | 1 | 2 | 1 | 1 |
| negative-control (supporting) | SNV | 0.347 | v3 | 15 | 0 | 13 | 15 | 2 | 13 |
| negative-control (supporting) | SNV | 0.347 | v3-ub | 19 | 0 | 17 | 19 | 2 | 17 |

## PALM14E deep dive

- v1 run pair: 39 call differences (1.37 % of called rows); cause = umi_tools hash seed. v2 identical across seeds.
- δ_noise, tumour MUT→WT: SNV 0.0092, indel 0.0000.
- U5: v2 molecules per bundle 2.72, 3.00, 3.32, 3.63 at 0.25, 0.5, 0.75, 1 of reads (not saturated).
- No myeloid-restricted target, so no U3 reference, C6, C10 or MR-only C11/C12 strata.

## Not enough data

84 patient × main-check cells have too little data; the HTML §7 lists each with the count its minimum was checked on. Main reasons: PALM14E has no myeloid-restricted target; U2 is PALM-only; C6 needs ≥ 1,000 negative-control molecules at MR indels; PALM07E and PALM21E have no clonal target; no patient has ≥ 30 negative-control v3 MUT calls at clonal targets.

## Provenance

- Build assertions: 128/128 hold (list in the HTML §9 and `assertions.tsv`).
- Catalogue f10195c + 70a71bd; T-key SHA-256 `1f55a033030afcc3…`; k_min c43bd7a.
- Code: v1 calls `9fe147a`; v3 calls `61d8809`; v3-ub calls `23bdfd7`; read-level dump `c87894a`; UMI-layer QC `8926076`; call-layer QC `ff3b1d0`; k_min decision `c43bd7a`; U3 per-target reference `3b617ba560c6c4096bb7253dd814e3db`; het-exclusion survivors `be1b68d`.
- Inputs (HPC `q149_report/`, `inputs.sha256`): call_D1 `f89a2a475bd5`, call_alarms `518fa9c058dc`, call_c1 `d1d5d6f0ea52`, call_flags `2dd5a383aeae`, call_metrics `f9fd49487a5b`, call_noise `6062a69bd453`, frozen_call_md `ce045c293c13`, frozen_umi_md `2fe2a92f9697`, frozen_verdict_md `580b3a730e28`, frozen_versions_md `fe6a12533b20`, runpair `ab411727c1f5`, survivors `cf515eb01191`, tkey `1f55a033030a`, u3_per_target_PALM07_E `2d9ffa5bf886`, u3_per_target_PALM21_E `d74114fe8c1c`, u3_pooled_PALM07_E `beb03f2e71a2`, u3_pooled_PALM21_E `445e9e71f10e`, u3_reading_PALM07_E `a00aeb3948b9`, u3_reading_PALM21_E `f09fd0f0835c`, u5 `17a032d94f27`, umi_alarms `9a2ae5b9ed38`, umi_flags `eb689654a0d8`, umi_noise `543dbd53e28e`.
