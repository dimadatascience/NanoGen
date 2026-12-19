# sAML1 negative-control contamination (#171): results

Checks as pre-specified in [`prespec.md`](prespec.md) (committed `11fa323` before any run). Full run: Slurm job
10053184 (15.5 min, B = 4,000 bootstrap draws, 10,000 permutation and dispersion draws). Code: `run171.py`,
`s171_lib.py` (unit-tested on synthetic data, `test_s171_lib.py`). Aggregate tables: [`out/`](out). T-ids only.

## Answer

### Pre-specified readout (prespec §6)

- **Doublet / misannotation: holds.** Dropping myeloid-flagged negatives cuts TRUNK c from 0.29 to 0.099 (upper
  bound 0.16).
  - Caveat: the flag threshold works out to about one marker UMI per cell (below), so this criterion is partly
    mechanical.
- **List artefact: does not hold** as pre-defined (production vs rule list, TRUNK c 0.34 vs 0.29). Both lists hold
  the same cells (see the exploratory section).
- **T8: ambiguous.**
  - "Carried by lymphoid cells" needs a NEG_clean ρ_T8 lower bound above 1; it is 0 (ρ_T8 = 2.7 [0, 10.3]).
  - "Consistent with ambient" needs an upper bound below 1/0.53; it is 10.3.
  - The clean set holds only 27 T8 molecules. Check 2 could not test T8 (no lineage has 20 molecules), and neither
    could check 4 (fewer than 10 cells with n ≥ 2).
- **T1: ambiguous.** NEG_clean has 16 T1 molecules, below the 20-molecule minimum, so by prespec §4 T1 enters no
  readout. ρ_T1 = 3.1 [0, 11.5] is shown for completeness only.
- **Hence** sorted-fraction DNA joins the lab request (Consequences, item 3).

### What drives c (exploratory `X_` sets, defined after the smoke run)

**About one in ten negatives are clonal cells, not lymphocytes.**

- **Who these cells are.** 101 rule-list negatives are labelled `B_early` (Pro-B 62, Pre-B 39). The annotation's own
  compartment puts every one of them outside `tme` (compartment *undefined*). 87 of them are also in the production
  list.
- **They carry the trunk at tumour level.** TRUNK c = 0.62 [0.53, 0.69], against 0.56 in the tumour pseudobulk;
  κ_TRUNK = 1.17 [1.02, 1.33].
- **T8 and T1 sit apart in them.**
  - T8 is at c 0.40, below the trunk's 0.62 in the same cells: ρ_T8 2.28 [1.20, 3.44].
  - T1 is nearly absent: 1 / 29 molecules, ρ_T1 0.13 [0, 0.52].
- **Lymphocytes in the `tme` compartment show little trunk.** TRUNK c: T_CD4 0.04, T_CD8 0.02, mature B 0.10 (31
  molecules), NK 0.16 [0.04, 0.30] (62 molecules).

So, separately at the two targets, stated as far as the data go:

- **T8.**
  - Ambient RNA is **not supported**: the signal sits in one clonal population, not spread across lineages.
  - An ancestral or CH clone is **not supported**: T8 is read in cells that carry the trunk, at a lower rate than the
    trunk. That fits a subclone inside the tumour clone.
  - Involvement of mature lymphocytes is **not testable**: they give too few T8 molecules (T 2 / 19, NK 0 / 9, mature
    B 0 / 0), so no upper bound exists.
  - **Open:** are the Pro-/Pre-B-labelled cells leukaemic cells mislabelled by the annotation, or B progenitors made by
    the clone? Their genotype cannot tell these apart.
- **T1.** Its low c comes from its near-absence in that same population. In clean lymphocytes T1 is unresolved.

## Check by check

### Check 1: WES normal

- **Data:** the DRAGEN T/N VCF, normal column, FORMAT AD.
- **The normal's tissue is not recorded.** The WES ID key says "Germinale / Normale" and the DRAGEN command names
  only `fastq_list_normal.csv`.

| target | normal alt / depth | p vs ε 0.005 (Holm) |
|---|---|---|
| T8 | 0 / 343 | 1.0 |
| T1 | 0 / 106 | 1.0 |
| every other target | 0 alt (one alt read at T15, 1 / 457) | – |

- T11 (indel) matched its VCF record by nearest position (`exact = False`), because the representations differ. Its
  tumour depth and VAF agree with the WES table.

- **What this rules out:** the normal shows no tumour, trunk or T8 signal. The 95 % upper bound of the T8 VAF is
  0.9 %.
- **The limit:** if the normal is blood-derived, a lymphoid compartment carrying T8 or the trunk is unlikely at more
  than a few percent of leukocytes. If it is not haematopoietic, the normal says nothing about lymphoid involvement.

### Check 2: c by list, by lineage, after the myeloid drop

TRUNK = T7, T9, T10, T12.

| set | cells (in run) | TRUNK c [95 % CI] | T8 c (molecules) | T1 c (molecules) |
|---|---|---|---|---|
| production list | 1,073 (766) | 0.34 [0.28, 0.40] | 0.27 (140) | 0.05 (56) |
| rule list | 862 (691) | 0.29 [0.23, 0.35] | 0.32 (117) | 0.06 (48) |
| rule, myeloid-flag dropped (NEG_clean) | 663 (516) | 0.099 [0.045, 0.16] | 0.07 (27) | 0.13 (16, too few) |
| rule ∩ `tme` | 753 (591) | 0.064 [0.030, 0.10] | 0.07 (27) | too few |
| rule, T | 525 | 0.029 [0.009, 0.053] | too few | too few |
| rule, B | 179 | 0.55 [0.47, 0.63] | 0.40 (89) | 0.03 (33) |
| rule, NK | 158 | 0.16 [0.04, 0.30] | too few | too few |
| production-only (not in rule list) | 244 (85) | 0.65 [0.49, 0.77] | 0.19 (31) | too few |

- **List-artefact criterion: not met** (0.29 ≤ 0.5 × 0.34 is false). Both lists hold the same clonal Pro-/Pre-B cells.
  The 29 myeloid-labelled production-only cells add their own clonal signal (TRUNK 0.68).
- **Misannotation criterion: met** (0.099 ≤ 0.5 × 0.29, and the upper bound 0.16 < 0.29).
- **The myeloid flag over-reaches.** It flagged 199 rule cells, including the 101 Pro-/Pre-B cells. sAML1's tumour
  cells barely express the marker set (median f_M 0.08 %), so a threshold of 0.1 × that level flags nearly any cell
  with one marker UMI.
- **Lineage heterogeneity (Holm):**
  - in the rule list: T9 p 3 × 10⁻⁴, T11 p 3 × 10⁻⁴, T10 p 0.007;
  - in NEG_clean: T9 p 0.0025;
  - order of c: B > NK > T.
  - T8 and T1 were not testable: no lineage reaches 20 molecules at either target in NEG_clean, and in the rule
    list only B does.

### Check 3: cross-target proportionality (NEG_clean vs tumour)

- **3a:** proportionality is rejected. LR 15.0, φ 1.28, df 4, p 0.019, over T7–T11.
  - The set includes T11, because 3a's inclusion rule (≥ 20 / ≥ 50 molecules) does not exclude it. "Never pooled" in
    prespec §2 refers to the TRUNK pool. Since a cancels in the ratio c/q, including T11 is valid here, but the test
    was not rerun without it.
- **Contrasts:**
  - ρ_T8 = 2.7 [0, 10.3] and ρ_T1 = 3.1 [0, 11.5]. Both are **ambiguous**: the clean set holds only 27 molecules at
    T8 and 16 at T1.
  - In the pre-specified uncleaned sets, ρ_T8 lies above 1: production 2.8 [1.4, 4.7], rule 3.9 [2.1, 6.3].
  - ρ_T1 lies below 1 in the production set: 0.38 [0, 0.98].
- **3b is uninformative, a flaw of the pre-specification.** κ0 was computed on NEG_clean, which by construction holds
  no cell with myeloid-marker UMIs. So κ0 = 0, and the predicted ambient level is 0.
  - The κ0 code was also fixed after the smoke run (b285e49): a NaN median had silently become a factor of 1. The fix
    does not change any pre-specified quantity.

### Check 4: overdispersion (NEG_clean)

| target | cells with n ≥ 2 | X / df | p (Holm) | power vs a carrier mixture |
|---|---|---|---|---|
| T9 | 26 | 60.4 / 25 | 2 × 10⁻⁴ | 0.40 |
| T11 | 12 | 43.0 / 11 | 2 × 10⁻⁴ | 0.31 |

- T8 and T1 have fewer than 10 cells with n ≥ 2, so they were not tested.
- Even after the myeloid drop, MUT clusters in some negative cells: some clonal cells remain.

### Check 5: co-occurrence (exploratory)

- 8 cells at T8 and 9 cells at T1 are covered with a TRUNK target. That is uninformative.

## Exploratory, after the smoke run (`X_` sets; not pre-specified)

The smoke run showed the B-lineage concentration, so the rule negatives were split by `aggregated_ct` × compartment.

| X_ set | cells | TRUNK c | κ_TRUNK | ρ_T8 | ρ_T1 |
|---|---|---|---|---|---|
| B_early, non-`tme` | 101 | 0.62 [0.53, 0.69] | 1.17 [1.02, 1.33] | 2.28 [1.20, 3.44] | 0.13 [0, 0.52] |
| T_CD4, `tme` | 290 | 0.036 | – | too few | too few |
| T_CD8, `tme` | 227 | 0.021 | – | too few | too few |
| NK, `tme` | 158 | 0.16 | – | too few | too few |
| B_mature, `tme` | 78 | 0.10 (31 molecules) | – | too few | too few |

**Caution.** Within the clone, T8 is over-represented in the Pro-/Pre-B-labelled state and T1 under-represented. That
is the "sAML1 T8 cell-type shift" already seen in `agg_composition.tsv`. decisions-166 §11 lists it as *not to be
presented as positive*. It is reported here only because it explains c.

## Consequences

1. **sAML1's negative-control list is wrong for genotype-v3.** Both the production and the rule list contain clonal
   cells, which inflates c_s and so suppresses MUT calls: the trunk targets were flagged nulls because of this.
   - Lymphoid ∩ `tme` (753 cells) gives TRUNK c 0.064.
   - Rebuilding sAML1's list that way, and checking whether AML4 and AML5 have the same problem, is a follow-up. It
     changes no frozen result here.
2. **#170's exclusion of sAML1 stands,** with a better reason: its negatives are not negatives.
3. **Lab request (decisions-166 §10).** The question at T8 is now: are the Pro-/Pre-B-labelled clonal cells B
   progenitors or mislabelled leukaemic cells? That needs DNA from:
   - a **CD19⁺CD10⁺ (or CD34⁺CD19⁺) B-progenitor** fraction, added to the CD3, CD19 (mature), NK and CD34 fractions;
   - genotyped at T8, T1 and the trunk.

   A clonal B-progenitor fraction carrying T8 but not T1 would mean lymphoid-primed involvement of the T8 subclone. A
   CD19⁺CD10⁺ fraction with no trunk would mean the 10x labels are wrong.
