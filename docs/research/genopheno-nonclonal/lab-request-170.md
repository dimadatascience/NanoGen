# Lab request: data needed for a carrier-fraction-by-state claim (#170, decisions-166 §10)

A draft for the wet lab. It was written after the eligibility, power and gate numbers existed
([`addendum-170.md`](addendum-170.md), [`gates-170.md`](gates-170.md), [`results-170.md`](results-170.md)). Targets
appear as T-ids. The lab has the key to genes and positions.

## Why new data is needed at all

On the current data, every genotype × phenotype result is *pre-specified, not blind* (decisions-166 §1). It can
estimate, never confirm.

**A confirmatory claim needs data no one has looked at:**

- re-enrichment at the eligible targets in new cells, or
- new patients with the same subclonal mutation.

The only route to a statement about a *mutation* (not a subclone in one patient) is several patients carrying the
same mutation.

## What limits the current data

Source: [`cf/tables/lab_depth.tsv`](cf/tables/lab_depth.tsv). The table reports power at Δf 0.2 (carrier fraction
differing by 0.2 between two states), as simulated with each target's own pooled a, e and depths. It also reports the
RNA–DNA detectability bound (gate 4: lower 95 % bound of a − e ≥ 0.15).

| target | covered tumour cells now | gate 4 bound now | power now | power, cells × 1.5 / × 2 / × 3 | power, molecules per cell × 2 / × 3 |
|---|---|---|---|---|---|
| AML5 T16 | 1,156 | 0.91 (passes) | 1.00 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 |
| PALM07E T5 | 620 | 0.143 (fails; passes at × 1.5 cells) | 0.16 | 0.28 / 0.26 / 0.43 | 0.23 / 0.34 |
| PALM11E T3 | 1,032 | 0 (fails at any scale) | 0.17 | 0.18 / 0.26 / 0.35 | 0.28 / 0.32 |
| PALM11E T4, T5 | 232, 1,321 | 0 (allele silent) | – | – | – |

**The depth needed at the eligible target.** decisions-166 §10 asks for the depth needed at the eligible targets.
The only one, AML5 T16, needs none: it is powered at its current depth. Its power of 1.00 is optimistic, though,
because it was simulated with the tumour-dominated background (results-170, review notes). The depth figures above
are therefore for the near-miss targets, which are the ones new data could make eligible.

**Cells, not molecules per cell, are the limit.**

- At the overdispersion these targets show (ρ ≈ 0.77), a carrier cell expresses either mostly mutant or mostly
  wild-type molecules. Extra molecules from the same cell add little.
- **PALM07E T5:** tripling molecules per cell gives power 0.34. Tripling cells gives 0.43. Reaching 0.8 needs well
  over 3× the cells, about 2,000 or more covered tumour cells across ≥ 2 states.
- **The doubling-of-enrichment-depth estimate in decisions-166 §10 does not hold up.** It was a rough guess, made
  before any simulation. More depth per cell won't make PALM07E T5 or PALM11E T3 testable.

## The request

1. **AML5 T16** is the one target that is already powered. It failed on its controls, not on depth. Before any new
   enrichment is worth doing there:
   - **Sorted-fraction DNA** (CD3, CD19, NK, CD34) at T16 and at the clonal control T3. This tests whether the
     negative-control cells really carry T16 (gate 3 found carrier-like cells among them: f 0.07, upper bound 0.21).
     It should join the sAML1 sorted-fraction request in #171.
   - **Recalibrating the clonal control.** T3's own overdispersion (ρ 0.05) differs from the cohort value (0.77).
     A second clonal SNV control in AML5, with ≥ 250 covered cells in each of HSC_MPP and early myeloid, would let a
     future protocol test the model on a control it can describe.
2. **PALM07E T5**, the leading biological candidate.
   - It needs **more cells, not deeper enrichment:** a new aliquot or library giving ≥ 2,000 covered tumour cells at
     T5, with ≥ 250 in HSC_MPP.
   - This would also pass gate 4 (the bound reaches 0.153 at 1.5× cells).
   - Being new cells, they would also be the unseen data a confirmatory analysis needs.
3. **Patients.** A mutation-level claim needs **≥ 3 patients with the same subclonal mutation**, each meeting the bars
   above. The genes are on the HPC key.

## Not requested

- **Deeper enrichment of the existing libraries.** Per the table above, it does not reach power at any current
  target.
- **PALM11E T4/T5.** Their mutant allele isn't seen in RNA. More data won't change that.
