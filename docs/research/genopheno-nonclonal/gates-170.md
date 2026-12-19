# Carrier fraction by cell state: validation gates (#170, Stage B)

Gate results for the frozen eligible list of [`addendum-170.md`](addendum-170.md), under its pass rules. The code is at
the tag `gp170-addendum` and was run unchanged.

- **HPC jobs:** 10053192 (gate 1, 192 array tasks), 10053343 (gate 2), 10053344 (gate 3), and the gate-1 collect.
- **Tables:** [`cf/tables/gate1_summary.tsv`](cf/tables/gate1_summary.tsv),
  [`gate1_verdict.json`](cf/tables/gate1_verdict.json), [`gate2.tsv`](cf/tables/gate2.tsv) and
  [`gate3.tsv`](cf/tables/gate3.tsv).

**This commit precedes every fit.**

## In short

| gate | target | result | verdict |
|---|---|---|---|
| 1. Simulation, correct model | AML5 T16 | type I 0.057; minimum coverage 0.939 | **pass** |
| 2. Clonal positive control | AML5 T3 | p 0.058 (no rejection); per-state intervals do not cover 1 | **fail** |
| 3. Negative-control pseudo-state | negatives at AML5 T16 | f 0.07, upper 95 % bound 0.21 > 0.10 | **fail** |

**Gates 2 and 3 failed for AML5, the only patient with an eligible target. Its fits are stopped.** This follows the
decision table (addendum §7) and decisions-166 §6. No model is revised against the same controls. So there is no
Stage C fit on the current data. The report moves to the lab request ([`lab-request-170.md`](lab-request-170.md)).

## Gate 1: simulation at AML5 T16's real depths

2,000 simulations per scenario × Δf. Each simulation used a 199-draw permutation test, and the profile 95 % intervals
were checked for coverage of the true f_s. The true f0 is 0.18 (from WES), with a = 0.97, e = 0.005 and ρ = 0.768.

| scenario | rejection at Δf 0 / 0.1 / 0.2 / 0.3 | coverage HSC_MPP / Early (Δf 0) |
|---|---|---|
| **correct** | **0.057** / 0.98 / 1.00 / 1.00 | **0.943 / 0.947** (minimum over Δf 0.939) |
| ρ × 0.5 | 0.053 / 0.98 / 1.00 / 1.00 | 0.90 / 0.85 |
| ρ × 2 | 0.052 / 0.99 / 1.00 / 1.00 | 0.95 / 0.93 |
| tumour background × 1.66 | 0.054 / 0.98 / 1.00 / 1.00 | 0.95 / 0.95 |
| background × 0.5 / × 1.5 by state | 0.054 / 0.98 / 1.00 / 1.00 | 0.95 / 0.94 |
| a ± 0.1 by state, f 0.5 | **0.47** / 1.00 / 1.00 / 1.00 | 0.65 / 0.86 |

**Pass.** Had the target been fitted, two labels would apply:

- **"Not robust to a drifting by state."** An allelic fraction that differs by state moves θ_s exactly as a
  carrier-fraction difference does. The test can't tell them apart, as decisions-166 §4.1 anticipated.
- **f_s "not robust to ρ × 0.5".** Coverage falls to 0.85–0.90. The test itself holds.

The background-by-state scenario stays at type I 0.054, but only because e is tiny here (0.005).

## Gate 2: clonal positive control, AML5 T3

AML5 T3 is a clonal SNV with a non-flagged null (c_s 0.19) and 271 / 610 covered cells (HSC_MPP / Early).

- **Test:** permutation p = 0.058 (10,000 draws), so no rejection at 0.05.
- **Fit:** it degenerates. a → 1, e = 0.45 and the pooled f is 0.13.
- **Per-state f, profile intervals:**
  - HSC_MPP: 0.22 [0.12, 0.32];
  - Early_myeloid: 0.11 [0.05, 0.17].
- **Neither interval covers 1, so the gate fails.**

**Reading.** A clonal target should give f ≈ 1 in every state. The model only achieves that with a and e that reproduce
T3's molecule pattern.

- T3's own C7 fit gives ρ = 0.05 (#113). That is far from the held-out ρ = 0.768 the protocol requires.
- At ρ 0.768 the beta-binomial can't absorb T3's many mixed-allele cells. The optimiser therefore explains them as a
  high background (e = 0.45) and a small "carrier" class of nearly all-MUT cells.
- So **the per-target overdispersion is heterogeneous** (the referent ρ ranges 0.05–0.98). The single held-out ρ
  misdescribes at least this clonal target. The model then gives no valid carrier fraction there.

This is an observation, not a revision. Under the protocol, the failure stops AML5. Re-fitting T3 at another ρ would be
the forbidden revision against the same control.

## Gate 3: negative-control pseudo-state, AML5 T16

AML5 T16 has 57 negative-control cells covered (126 molecules). They were split by cell with seed 1701003:

- **Reference half** (f = 0): 29 cells, 61 molecules, 6 MUT.
- **Pseudo-state:** 28 cells, 65 molecules, 7 MUT.

The fit gives f_pseudo = 0.07, 95 % profile interval **[0.011, 0.21]**. That is above the 0.10 bar, so the gate fails.

**Reading.**

- **The tumour drives the background.** Its non-carriers carry nearly all the information on e, which they put at
  0.003. Against that background, ~10 % MUT molecules in the negatives can only be explained as carrier-like cells
  among the negatives.
- **The model can't separate the explanations.** Misannotated tumour cells, a T16 clone present outside the myeloid
  compartment, and contamination specific to the negatives all look the same to it.
- **This is the same flagged-null pattern** noted at Stage A (c_s 0.103 in the negatives vs e 0.005 in tumour
  non-carriers).
- **The same question as #171.** It asks whether a target's MUT signal in lymphoid cells is contamination or a real
  lymphoid clone. AML5 T16 now has the same question.
