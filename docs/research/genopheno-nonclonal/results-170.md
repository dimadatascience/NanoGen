# Carrier fraction by cell state: Stage C record and summary (#170)

The protocol has three parts:

- [`addendum-170.md`](addendum-170.md) (Stage A), committed before any gate or fit at the tag `gp170-addendum`;
- [`gates-170.md`](gates-170.md) (Stage B);
- this record (Stage C).

The lab request is [`lab-request-170.md`](lab-request-170.md). Every statement here is about the current data. They are
*pre-specified, not blind*.

## Stage C: no fit was run

`fits.py primary` (job `cf170_fit`, code at `gp170-addendum`) read the gate verdicts. It stopped the only marker:

| marker | subclone | fit allowed | reason |
|---|---|---|---|
| AML5 T16 | AML5:S1 | **no** | gate 2 failed; gate 3 failed |

- **Nothing else was fitted.** No carrier fraction by state was estimated, and no permutation, bootstrap, sensitivity
  or Louvain fit ran at an eligible target.
- **Holm has nothing to correct.**
- **Option 2 was dropped before any look** (spike-in power 0.54).

## What the protocol found

1. **One target met the eligibility bar: AML5 T16.**
   - It is non-clonal, has 2 qualifying states, and passes gate 4 (a − e ≥ 0.92).
   - Its power is 1.00 at Δf 0.2.
   - It is a passenger, with CCF 0.18.
2. **The expected candidate, PALM07E T5, failed RNA–DNA detectability by a hair.** The a − e lower bound is 0.143
   against 0.15.
   - Even with 3× the cells its power at Δf 0.2 would be 0.43. With 3× the molecules per cell it would be 0.34.
   - Its mutant allele is seen in about a quarter of a carrier's molecules (a 0.26).
3. **PALM11E T3–T5 are undetectable as carrier markers.**
   - T4 and T5 are silent, as decisions-166 §6.4 predicted.
   - At T3 the pooled fit can't separate a from the background (a − e lower bound 0). Its pooled f (0.98) is
     inconsistent with the WES CCF (0.51 [0.35, 0.69]). The PALM11E T3 lead of #166 therefore can't be followed up
     with this model on this data.
4. **The model's own checks stopped the one eligible target.**
   - **Gate 1 (simulation) passed.** The test holds its size under five misspecifications, except a state-varying
     allelic fraction (type I 0.47). f_s coverage falls to 0.85–0.90 when ρ is half the assumed value.
   - **Gate 2 failed.** AML5's clonal control T3 can't be fitted at the held-out ρ (0.768), because its own ρ is 0.05
     (#113). The carrier fraction came out 0.11–0.22 where 1 is true.
   - **Gate 3 failed.** AML5's negative-control cells look like they contain T16 carriers: pseudo-state f 0.07, upper
     bound 0.21.

## Reading

- **A per-target overdispersion.** One ρ held out from other patients' clonal targets doesn't describe every target.
  The referent ρ spans 0.05–0.98. A carrier-fraction model that fixes ρ needs a per-target ρ, and that can't be
  estimated without the state split the protocol forbids. Any future protocol has to settle this first, for instance
  with a per-target ρ fitted on the target's own clonal companions or on a second sample.
- **Flagged nulls matter for carrier fractions.**
  - The one eligible target has a flagged null (c_s 0.10 in negatives, against e 0.005 in tumour non-carriers).
    Its negatives read MUT more often than its tumour non-carriers do.
  - Whether that is misannotation, a lymphoid branch of the clone or contamination specific to the negatives is the
    #171 question. It belongs with #171's sorted-fraction request.
- **No genotype–phenotype statement can be made from this data.** That covers this target and every other.
  decisions-166 §11 still describes what can honestly be told: the methods story, not a biological one.

## Provenance

- **Code:** [`cf/`](cf) at `gp170-addendum` (Stages A–C).
  - `lab_depth.py` was added after Stage C for planning only. It reads pooled counts.
  - `verify_gate4.py` is the Stage A cross-check.
- **HPC folder:** `qgp_nonclonal/cf/` (`out/` aggregate, `private/` per-cell, mode 750).
- **Jobs:**
  - Stage A: 10053152 (prep), 10053158 (power), 10053181 (gate-4 check), 10053188 (option 2), then collect and
    checksums;
  - Stage B: 10053192 (gate 1), 10053343 (gate 2), 10053344 (gate 3);
  - Stage C: `cf170_fit`; then `cf170_lab`.
- **Tests:** `cf/test_cf_lib.py` (13 unit tests) and `cf/test_pipeline_smoke.py` (2 end-to-end tests), run in the
  pinned v3 image.
