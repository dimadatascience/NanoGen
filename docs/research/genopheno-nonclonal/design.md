# Genotype–phenotype analysis of non-clonal driver mutations: design note

Research branch `research/genopheno-nonclonal`, never merged. Targets appear as T1…Tn only; gene symbols,
coordinates, per-cell and per-gene results stay on the HPC (`qgp_nonclonal/`, mode 750).

**This note was committed before any differential-expression (DE) result was computed.** Stage 1
(eligibility, `elig.py`) read genotype calls and WES only, no expression. Stage 2 (power, `power.R`) used
expression with *random* labels only. The DE stage (`de.R`) runs after this commit.

## 1. Question

Within one patient's tumour compartment, do cells called MUT at a non-clonal driver target differ in
expression from cells confidently called WT at that target? Then, which GO BP / Hallmark gene sets move?

## 2. Inputs

- **Calls.** v3 (primary): `q79_full/runs/v3_<S>` via `common89.load` (QC cells; tumour compartment =
  `Leukemic`, the scoring label). v3-ub (sensitivity): `q94_v3ub/out/<S>_v3ub.csv`. Molecule counts are
  asserted identical between the two.
- **Clonality.** `q95_wes/out/<S>_wes.tsv`. Non-clonal = `clonal_frozen` FALSE and the CCF interval not
  wholly ≥ 0.8. Caveats:
  - PALM07E and PALM21E were frozen as "no WES" (corrected in #121/#124), so their `clonal_frozen` is FALSE
    at every target by construction. For them the CCF is the evidence.
  - PALM21E has no copy-aware CCF (non-diploid, untiered; the lab sheet gives only "tetraploid karyotype"
    and no clonality). A descriptive CCF from VAF, DRAGEN purity and DRAGEN copy number (multiplicity 1) is
    reported and labelled as such.
  - AML5 T13–T15 have no WES call. They are not drivers, so the question doesn't arise.
- **Driver.** The gene is in a fixed myeloid driver list (56 genes; HPC `private/drivers.txt`, not committed).
- **Phenotype.** `q96_pheno/out/<S>_leuk_amb.rds` (RNA counts of the Leukemic + Ambiguous QC cells, matched by
  bare 16-mer barcode as `common89` does).

## 3. Groups and eligibility (pre-specified by the user)

- **MUT** = called MUT. **WT** = called WT with m = 0 and **k ≥ 9** WT molecules. Group sizes are reported at
  k ≥ 2, 3, 5, 9.
- **Rationale for k ≥ 9.** The binomial het-miss is (1 − a_ref)^k. For SNVs (a_ref 0.347) that gives 0.022 at
  k = 9, just above the 0.02 quoted in the brief. For indels (a_ref 0.102) it gives 0.38 at k = 9. Under the
  beta-binomial at median ρ (versions.md §17), the miss stays ≈ 0.54 for SNVs even at k = 5, so the WT group
  is contaminated by mutant cells at any k. This misclassification dilutes true effects toward 0. It can't
  create a difference by itself, but see §5 for the depth confound.
- **Drop** a target with < 30 cells in either group.

### Result of stage 1 (no expression read)

v3 calls in tumour cells. Report (A)'s five candidates are reproduced exactly (MUT / WT-any):

| patient · target | type | CCF (source) | v3 null | MUT | WT any | WT k≥2 | k≥3 | k≥5 | k≥9 | v3-ub MUT | v3-ub WT k≥5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PALM11E T3 | SNV | 0.51 (copy-aware) | c_s 0.17 on 12 UMIs, **flagged** | 125 | 328 | 328 | 216 | 84 | **18** | 60 | 84 |
| sAML1 T8 | SNV | 0.53 (copy-aware) | c_s 0.27, **flagged** | 78 | 597 | 595 | 332 | 122 | **24** | 47 | 122 |
| sAML1 T1 | SNV | 0.51 (copy-aware) | c_s 0.05 | 131 | 152 | 152 | 92 | 30 | **1** | 54 | 30 |
| PALM21E T7 | indel | 1.13 (descriptive, CN 3) | c_s 0.02 | 72 | 54 | 54 | 30 | 11 | **0** | 72 | 11 |
| PALM07E T3 | SNV | 0.91 [0.72, 1.12] (copy-aware, trunk tier) | c_s 0.04 | 81 | 33 | 33 | 10 | 2 | **0** | 75 | 2 |

No other non-clonal driver target has ≥ 30 MUT tumour cells.

**Under the pre-specified rule, no target is eligible.** At k ≥ 9 the largest WT group is 24 cells
(sAML1 T8). The primary, confirmatory analysis therefore has nothing to test. The reason is structural:
MUT cells carry a median of 1–3 target molecules, and at most 1.7 % of covered tumour cells are WT at
k ≥ 9 (0–24 cells per target).

## 4. Exploratory tier (declared here, before any DE)

So that the pipeline is still run and the question gets a bounded answer, one exploratory tier is declared.
Its results are **exploratory**: they are not a test of the pre-specified hypothesis.

- **WT** = called WT, m = 0, **k ≥ 5**. The SNV binomial het-miss is 0.12; under the beta-binomial ≈ 0.54.
  This is the only exploratory k; k ≥ 3 is not run.
- **Targets:** driver, non-clonal, SNV, ≥ 30 MUT and ≥ 30 WT at k ≥ 5 under v3. That gives
  **PALM11E T3 (125 / 84), sAML1 T8 (78 / 122), sAML1 T1 (131 / 30)**.
- **Not run, with reasons:**
  - PALM21E T7: an indel (het-miss 0.38 even at k = 9), WT 11 at k ≥ 5, and a descriptive CCF of 1.13 that
    doesn't support non-clonality.
  - PALM07E T3: WT 2 at k ≥ 5, and a CCF interval [0.72, 1.12] mostly ≥ 0.8.
- **Sensitivity:** the same three targets with v3-ub calls (MUT 60 / 47 / 54; WT unchanged).
- **Call-quality caveats carried into every reading:**
  - PALM11E T3 rests on a thin null (12 negative molecules). v3-ub keeps 60 of 125 MUT calls.
  - sAML1 T8 has c_s 0.27: 27 % of negative-control molecules read MUT there.
  - sAML1 lies wholly outside the validated precision scope (versions.md §16, "No guarantee at
    flagged-type targets").
  - v3 is validated for clone fractions, not per-cell labels used as a grouping variable.

## 5. Confounders

- **Depth selection.** WT needs ≥ 5 target molecules, while MUT cells mostly have 1–4. WT cells are
  therefore selected for higher expression of the target gene, which tracks cell state. Two adjustments
  follow: (i) the short-read log expression of the target gene and log(1 + nanopore molecules at the
  target) are covariates in every model; (ii) a **depth-matched sensitivity** keeps only MUT cells with
  ≥ 5 molecules (run if ≥ 30 remain).
- **Cluster.** Tumour cells are clustered once per patient, without genotype (Seurat: 2,000 HVGs, 20 PCs,
  Louvain at resolution 0.5, on the patient's Leukemic cells). Clusters with < 5 analysis cells are pooled.
  The broad cell type (`aggregated_ct`: HSC_MPP / Early / Late myeloid) composition is reported too. The MUT vs WT cluster composition is reported
  as a phenotype in its own right (χ² with a 10,000-draw permutation p). DE is then *within* cluster:
  cluster is a fixed effect, and permutations are within cluster.
- **Library size and detected genes:** log nCount and CDR (the fraction of genes detected) are covariates.
  Balance (standardised mean difference, SMD) is reported. If |SMD| > 0.25 for log nCount, a
  sensitivity analysis is run on a nCount-matched subset (1:1 nearest neighbour within cluster, caliper 0.2 SD).

## 6. Test

One sample per patient, so there are no pseudobulk replicates.

- **Genes:** detected in ≥ 10 % of the analysis cells. The target gene itself is excluded from the ranking
  and reported apart.
- **Primary statistic:** per gene, an OLS t for genotype in
  `log-normalised expression ~ genotype + cluster + log nCount + CDR + target-gene expression + log(1 + n)`.
  It is computed as a correlation after residualising both expression and genotype on the covariates
  (Frisch–Waugh).
- **Null:** genotype labels are permuted within cluster **1,000** times. Each permuted label is
  residualised on the same covariates, and all genes are re-tested.
  - **Empirical FDR** at threshold c: the mean number of permuted genes with |t| ≥ c, divided by the
    number of observed genes with |t| ≥ c. q is made monotone. DEG means q ≤ 0.10.
  - A gene-wise permutation p is also reported.
- **Secondary statistics** (concordance only, no separate claim):
  - Wilcoxon within cluster: a van Elteren stratified rank-sum z on the same permutations.
  - MAST hurdle with CDR and the same covariates (one fit, BH), if MAST installs in the side library.
  - Concordance = Spearman ρ with the primary t, and the overlap of the top 100 genes.
- **Negative control:** the same pipeline on a random split of the patient's covered tumour cells into
  groups of the same sizes (seeded; 5 draws). Expected: no gene at q ≤ 0.10 and no set at padj ≤ 0.05.

## 7. Enrichment

- **fgsea** (multilevel) on the primary t: GO BP (org.Hs.eg.db, sets of 15–500 genes) and Hallmark
  (msigdbr). BH padj ≤ 0.05.
- Gene correlation makes fgsea's gene-permutation null anti-conservative, so each set also gets a
  **label-permutation p**: the set's mean t against the same 1,000 within-cluster permutations.
- ORA runs only if a target has ≥ 20 DEGs.

## 8. Replication

PALM11E T3 vs sAML1 T8 (the same gene in two patients):

- Spearman ρ of the primary t over shared genes, with a permutation p (ρ against sAML1's permuted t).
- Sign concordance of logFC among each patient's top 100 genes.
- Overlap and NES-sign concordance of sets at padj ≤ 0.05 (or the top 20 by p).

## 9. Power (stage 2, before DE)

Computed from the group sizes and the label/covariate structure only (`power.R`). No genotype–expression
association was looked at.

- **Analytic:** per gene, the detectable shift at 80 % power is (z₁₋α/₂ + z₀.₈) · s_g / √Σx̃², where s_g is the
  residual SD after the covariates and x̃ the residualised real label. This is a shift in ln(1 + CP10k)
  units / ln 2, *not* a fold change. For lowly expressed genes, a given fold change produces a much
  smaller shift, so the analytic figure flatters low tiers. The simulation is the headline.
- **Simulation:** the real labels are permuted within cluster × nanopore-depth bin (n ≤ 2, 3–4, 5–8, ≥ 9).
  This destroys any genotype effect but keeps the label–depth collinearity. 300 genes (100 per expression
  tertile) get spike-ins by binomial thinning of the WT-labelled cells' counts at log2FC 0.5, 1 and 1.58.
  The primary pipeline is then run (200 permutations, 3 replicates). Power = fraction of spiked genes at
  empirical q ≤ 0.10.

**Result.** Power at q ≤ 0.10 (mean of 3 replicates). Clusters: PALM11E 8, sAML1 7 (genotype-blind, all
Leukemic cells). Genes tested: 8,483 / 7,519 / 7,266.

| target | MUT / WT | VIF of genotype (depth collinearity) | log2FC 0.5, high tier | log2FC 1: high / mid / low | log2FC 1.58: high / mid / low |
|---|---|---|---|---|---|
| PALM11E T3 | 125 / 84 | 1.8 | 0.04 | 0.41 / 0.04 / 0.01 | 0.79 / 0.20 / 0.05 |
| sAML1 T8 | 78 / 122 | 3.5 | 0.04 | 0.08 / 0.01 / 0.00 | 0.34 / 0.03 / 0.01 |
| sAML1 T1 | 131 / 30 | 2.3 | 0.03 | 0.06 / 0.00 / 0.00 | 0.16 / 0.00 / 0.00 |

- **Reading:** every target is underpowered for anything short of large effects in well-expressed genes.
  Only PALM11E T3 reaches ≈ 80 % power, and only for a 3-fold change in the top expression tertile.
  sAML1 T8 and T1 have < 35 % power even there.
- **What a null result means:** an absence of DEGs at these targets is uninformative. It does not show
  that the mutation has no transcriptional effect.
- **Enrichment carries the realistic hope.** fgsea pools many small shifts, so a coordinated shift in a
  pathway can still be seen when single genes can't.
- **Calibration under the spike-in:** where there were ≥ 30 hits, the observed false-discovery proportion was
  0.10–0.16, a little above the nominal 0.10. With few hits it is noisy (4 of 7 in one replicate). A
  handful of DEGs at q ≤ 0.10 at these targets should therefore be read as roughly half false.
