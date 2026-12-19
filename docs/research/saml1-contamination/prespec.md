# sAML1 negative-control contamination (#171): pre-specification

Fixed before any of the checks below is run. Follows [`decisions-166.md`](https://github.com/dimadatascience/NanoGen/blob/research/genopheno-nonclonal/docs/research/genopheno-nonclonal/decisions-166.md)
§9. Targets appear as T-ids only. Per-cell data, gene symbols and positions stay on HPC
(`/beegfs/scratch/ieo6129/scmseq/q171_saml1/`).

No phenotype × genotype quantity of tumour cells is read. Expression is read only to flag myeloid content in
negative-control cells and to estimate the ambient level.

## 0. What has already been seen

- The production c_s per target (the `elig.tsv` column on `research/genopheno-nonclonal`): T7, T9–T12 0.26–0.61,
  T8 0.27, T1 0.05.
- The lineage make-up of the production list (q97g `derive_aml.R` log, 2026-11-17). Of its 1,073 cells, 215 are absent
  from the Seurat object and 29 carry myeloid `aggregated_ct` (20 Early_myeloid, 8 HSC_MPP, 1 DC). The rule list has
  862 cells, 109 of them outside the `tme` compartment.

Nothing else listed here has been computed: no c by lineage, by list, after the myeloid drop, no normal allele counts,
no dispersion, no co-occurrence.

## 1. Inputs

| input | source |
|---|---|
| per-cell MUT / WT molecules | genotype-v3 full run `q79_full/runs/v3_sAML1` (as `common89.load`) |
| production negatives | `seu_objects/sAML1_T_B_barcodes.csv` ∩ production QC (gives the frozen c_s) |
| rule negatives | `q97g_grid/derived/sAML1_rule_T_B_barcodes.csv`: `aggregated_ct` ∈ {T_CD4, T_CD8, T_gd, NK_cells, B_early, B_mature, Plasma} |
| lineage, compartment | `q96_pheno/out/sAML1_pheno.tsv` (from `01_tme_annotation.rds`) |
| tumour cells | `q97g_grid/derived/sAML1_rule_ct.csv` `Leukemic` (primary); `q84_restart/derived/sAML1_ct.csv` with the production list |
| 10x counts | `01_tme_annotation.rds`, sAML1 cells: marker genes, target genes, nCount_RNA |
| WES normal | DRAGEN T/N somatic VCF of sAML1 (path and sample names in `private/wes.json` on HPC), normal sample, FORMAT AD |

## 2. Cell sets

- **NEG_prod**: production negatives (comparator; reproduces the frozen c_s).
- **NEG_rule**: rule negatives.
- **NEG_clean** (**primary for checks 3–5**): NEG_rule minus myeloid-flagged cells (§3).
- Sensitivity sets: NEG_rule ∩ compartment `tme`; NEG_prod's two extra groups, *absent from the object* and *myeloid
  label*.
- Lineages within NEG_rule and NEG_clean: **T** (T_CD4, T_CD8, T_gd), **B** (B_early, B_mature, Plasma), **NK** (NK_cells).
- **TUM**: rule `Leukemic` cells.
- **TRUNK** = {T7, T9, T10, T12}, the WES-clonal SNVs evaluable in the tumour. T11 (indel, high copy state) is reported
  apart and never pooled.

## 3. Myeloid flag

- Marker set M: LYZ, S100A8, S100A9, CD14, FCN1, VCAN, CST3, MPO, ELANE, AZU1, PRTN3, CTSG, CD34, SPINK2, CD33. The code
  asserts that M shares no gene with sAML1's targets.
- Score f_M = Σ counts(M) / nCount_RNA.
- A negative cell is flagged if f_M ≥ **0.10** × median f_M of TUM. That is the expected level of a lymphoid–leukaemic
  doublet or of a misannotated myeloid cell, and well above ambient contamination.
- Sensitivity thresholds: 0.05 and 0.20.
- **Ambient level κ0** (for check 3b): the median over the genes MPO, ELANE, AZU1, PRTN3, CTSG, LYZ, S100A8 and S100A9
  of e_g. Here e_g = mean(counts_g / nCount) in NEG_clean ÷ the same in TUM.

## 4. Estimates and intervals

- c_{t,G} = Σ MUT / Σ (MUT + WT) over the cells of set G at target t, the same pooled rate as c_s. OTH molecules are
  ignored.
- q_t is the same quantity over TUM.
- **95 % CIs:** cell-level bootstrap with percentile intervals. Cells are resampled with replacement within each set,
  and all targets are recomputed on the same draw. B = 4,000, seed 171.
- An estimate on fewer than 20 molecules is reported as "too few" and enters no readout.

## 5. Checks

α = 0.05 everywhere. Holm applies within each check's family of targets.

### Check 1: WES normal

- At T8 and T1: alt k, depth N = ref + alt in the normal.
- One-sided binomial test, P(X ≥ k | N, ε), against ε = **0.005**, a conservative per-base error. Holm over the two
  sites.
- The normal VAF at all 16 targets is reported descriptively. Tumour-in-normal would raise the trunk too, in
  proportion to the tumour VAF.
- **The normal's tissue** is recorded as found. The WES ID key says only "Germinale / Normale" and the DRAGEN command
  names no tissue. An unknown tissue limits the reading: a positive normal supports lymphoid involvement only if the
  normal is haematopoietic and is not tumour-contaminated at the trunk.

### Check 2: c by lineage and by list

- c at each target with ≥ 20 molecules, for NEG_prod, NEG_rule, NEG_clean, each lineage, and each sensitivity set.
- **Lineage homogeneity:** for each target with ≥ 20 molecules in at least two lineages, the statistic is the Pearson
  χ² of the lineage × {MUT, WT} molecule table. Its p comes from 10,000 permutations of lineage labels across cells
  (seed 1712). It is run in NEG_rule and in NEG_clean. Holm over targets.
- **List-artefact criterion:** c_TRUNK(NEG_rule) ≤ 0.5 × c_TRUNK(NEG_prod), with the bootstrap upper bound of
  c_TRUNK(NEG_rule) below c_TRUNK(NEG_prod).
- **Misannotation / doublet criterion:** c_TRUNK(NEG_clean) ≤ 0.5 × c_TRUNK(NEG_rule), with the same CI clause.

### Check 3: cross-target proportionality (NEG_clean vs TUM)

- Included targets: ≥ 20 NEG_clean molecules and ≥ 50 TUM molecules.
- **3a, global test.** H0: c_t = κ·q_t for one κ.
  - The likelihood is binomial in both sets: TUM molecules ~ Bin(N_t, q_t), negative molecules ~ Bin(M_t, κ q_t).
  - LR(H0 vs a free κ_t) is divided by the dispersion φ̂ = max(1, pooled Pearson χ²/df of the negative cells under the
    free model). It is referred to χ² with K − 1 df.
- **Contrasts.** r_t = c_t / q_t, and κ_TRUNK = Σ_TRUNK MUT_neg / Σ_TRUNK M_t q_t.
  - ρ_T8 = r_T8 / κ_TRUNK and ρ_T1 = r_T1 / κ_TRUNK, with bootstrap CIs (§4).
- **What the hypotheses predict.**
  - Ambient RNA, doublets or a list holding leukaemic cells: ρ = 1 at every target.
  - Negative cells carrying trunk + T8, at the T8 CCF of 0.53: ρ_T8 ≈ 1/0.53 ≈ 1.9, and ρ_T1 < 1.
- **3b, expression-aware sensitivity (descriptive).** Ambient molecules are a larger share of a gene the negatives do
  not express themselves.
  - Predicted ambient c_t = q_t · min(1, κ0 / e_t), where e_t is the NEG_clean ÷ TUM expression ratio of t's gene (§3).
  - Reported: observed / predicted at T8, T1 and TRUNK. It enters a readout only as "not robust to expression" when it
    reverses the direction of 3a's contrasts.

### Check 4: overdispersion (NEG_clean)

- Per target, in negative cells with n ≥ 2, when there are ≥ 10 such cells and ĉ > 0.
- Statistic X = Σ (m_i − n_i ĉ)² / (n_i ĉ (1 − ĉ)). One-sided p from a parametric bootstrap under Bin(n_i, ĉ),
  10,000 draws, seed 1714. Holm over targets.
- **Power** at the observed n is reported for a carrier mixture: a fraction f = min(1, ĉ / 0.347) of cells carry the
  mutation with MUT ~ Bin(n, 0.347), and the rest have MUT = 0. 1,000 simulations, seed 1715.
- **A non-rejection is inconclusive,** never evidence of ambient RNA. A rejection is also expected from doublets, which
  is why the check runs on NEG_clean.

### Check 5 (added; exploratory, no verdict alone): co-occurrence in NEG_clean

- Among negative cells covered at T8 and at ≥ 1 TRUNK target: a 2 × 2 table of (≥ 1 MUT at T8) × (≥ 1 MUT at any TRUNK
  target). One-sided Fisher test (greater). The same for T1.
- Ambient RNA predicts independence. Carriers or doublets predict OR > 1.

## 6. Readout, separately at T8 and at T1

| statement | criterion |
|---|---|
| list artefact | check 2 list-artefact criterion met |
| doublet / misannotation | check 2 misannotation criterion met |
| **T8 carried by lymphoid cells** (ancestral or CH clone) | NEG_clean ρ_T8 lower bound > 1, **and** support from ≥ 1 of: check 1 positive at T8 (with trunk normal not raised in proportion); lineage heterogeneity at T8 (check 2); check 4 rejection at T8; check 5 at T8 |
| T8 consistent with ambient | ρ_T8 CI covers 1 and its upper bound is < 1/0.53, with no check 1/2/4 signal at T8 |
| **T1 myeloid-restricted** | ρ_T1 upper bound < 1 |
| T1 consistent with ambient | ρ_T1 CI covers 1 |
| ambiguous | anything else, or a readout that is "not robust to expression" (3b) |

An ambiguous outcome at either target adds sorted-fraction DNA (CD3, CD19, NK, CD34) to the lab request
(decisions-166 §10).
