# NanoGen versions: v1 → v2 → v3 → v3.1 (v3-ub as strict mode)

A technical changelog of NanoGen's UMI consensus and genotyping, written from the code diffs:

- `main` → `origin/genotype-v2`;
- `genotype-v2` → `genotype-v3` @ `61d8809`;
- v3-ub, first a research re-call of v3's outputs;
- `genotype-v3` @ `61d8809` → `genotype-v3` @ `e657b4f`: release **v3.1**, which puts v3-ub in the code as **strict mode** next to v3 as **relaxed mode** ([§10](#10-v3-ub-formula-re-call-recipe-and-strict-mode-v31)).

"v3" and "v3-ub" remain the names of the two measured rules; "v3.1" is the release that offers both. v4 is reserved for the k_min package ([§17](#17-the-wt-depth-threshold-k_min-decided-split-out-to-v4)).

Issues are cited as provenance only; where an issue and the code disagree, the code wins.

**Patient data.** The repo is public. Every number below is aggregate and quoted from a linked research document. Targets appear as T1…Tn.

## Contents

1. [The versions](#1-the-versions)
2. [Behaviour per pipeline step](#2-behaviour-per-pipeline-step)
3. [UMI grouping](#3-umi-grouping)
4. [The read filter](#4-the-read-filter)
5. [Consensus rule A](#5-consensus-rule-a)
6. [Two-pass bam-readcount and base quality at indels](#6-two-pass-bam-readcount-and-base-quality-at-indels)
7. [Tolerant indel ALT](#7-tolerant-indel-alt)
8. [Per-target pooled error and the spec caller](#8-per-target-pooled-error-and-the-spec-caller)
9. [v3: contamination rate c_s and P_null](#9-v3-contamination-rate-c_s-and-p_null)
10. [v3-ub: formula, re-call recipe and strict mode (v3.1)](#10-v3-ub-formula-re-call-recipe-and-strict-mode-v31)
11. [Parameter surface](#11-parameter-surface)
12. [Output schema](#12-output-schema)
13. [Tagged-BAM entry point](#13-tagged-bam-entry-point)
14. [Container, tests and CI](#14-container-tests-and-ci)
15. [Side changes (prototype, unmerged)](#15-side-changes-prototype-unmerged)
16. [Known limits per version](#16-known-limits-per-version)
17. [The WT depth threshold k_min (decided, split out to v4)](#17-the-wt-depth-threshold-k_min-decided-split-out-to-v4)
18. [Provenance: issue → PR → commit](#18-provenance-issue--pr--commit)

## 1. The versions

| Version | Where | Code SHA | Status |
|---|---|---|---|
| **v1** | `main` | `9fe147a` (pipeline code unchanged up to `abb1808`) | Merged. Rejected for blast calls by the T/B negative-control verdict. |
| **v2** | `origin/genotype-v2` | `9c233de` | Unmerged. Passed its merge gate on PALM14E. CI green. |
| **v3** | `genotype-v3` | `61d8809` | Unmerged. Provisional setting. In v3.1 it is relaxed mode. No CI run at this SHA. |
| **v3-ub** | `genotype-v3` (from v3.1) | `e657b4f` (as strict mode) | First a re-call of v3's counts in research scripts; in v3.1 it is strict mode. |
| **v3.1** | `genotype-v3` | `e657b4f` | Unmerged. `--genotyping_mode relaxed` (v3, default, provisional) or `strict` (v3-ub, opt-in), plus the uninformative-target guard in both modes. CI green. |

- **v2 is a stack of 17 PRs on `main`.** Each one closes one ticket of the [genotype-v2 spec][i24]; see [§18](#18-provenance-issue--pr--commit).
- **v3 is one commit on v2.** It changes only the caller's null and the GENOTYPING wiring. Grouping, consensus and counts are identical to v2.
- **v3-ub re-calls v3's counts** with a different null. As a re-call it had no run of its own and no run-to-run noise relative to v3.
- **v3.1 is four PRs on v3** ([§18](#18-provenance-issue--pr--commit)): CI on the branch, the mode switch, the uninformative-target guard, and the negative-control checks. Grouping, consensus and counts are unchanged. Relaxed mode's MUT calls equal v3's, and strict mode's equal the scored v3-ub re-call. The one intended deviation from both scored rules: a target with P_null = 1 gives NA calls instead of WT ([§10](#10-v3-ub-formula-re-call-recipe-and-strict-mode-v31)).
- **The two modes are post hoc.** They were offered after the confirmation scores were seen ([confirmation verdict][doc-verdict], §5). That is not an outcome of the pre-registered rule, whose verdict is rule 4: neither rule is confirmed, and v3 stays the provisional setting.

Specification: [`docs/genotyping/genotyping.tex`][spec-v3] (on `genotype-v3`). It ends with a per-version change summary. Its [v3.1 revision][spec-v31] adds the upper-bound null and the uninformative-target guard to §5. `main` has no spec file.

## 2. Behaviour per pipeline step

| Step | v1 (`main`) | v2 | v3 | v3-ub |
|---|---|---|---|---|
| **Entry** | FASTQ only | FASTQ, or `--input_type tagged_bam` (starts at SPLIT_BAM) | as v2 | — (re-call) |
| **BLAZE → MINIMAP2 → FIXTAGS → SPLIT_BAM** | as written | unchanged code, own image | as v2 | as v3 |
| **Records entering grouping** | every record overlapping a BED row (`bedtools intersect`), supplementary and secondary included | primary mapped (no flag in `0x904`), MAPQ ≥ 20, UB-tagged | as v2 | as v3 |
| **UMI bundle** | umi_tools bundle (cell × start position) | cell × target | as v2 | as v3 |
| **UMI distance and merge** | umi_tools `adjacency`, edit distance 1 | Levenshtein ≤ 2, hybrid rule (directional ratio 2 + small clause T = 3, downhill) | as v2 | as v3 |
| **Molecule unit** | corrected UMI (`BX`) × chr × ⌊POS/100⌋ window | UMI cluster within the cell × target bundle | as v2 | as v3 |
| **MAPQ filter** | after umi_tools, at the window split (`samtools view -q 20`) | before grouping | as v2 | as v3 |
| **Group size gate** | ≥ `min_reads` (2) records per BX × window group, any records | none: every cluster is classified | as v2 | as v3 |
| **bam-readcount** | one pass, `-b 20` for all targets | two passes: SNV `-b 20`, indel `-b 0` | as v2 | as v3 |
| **SNV allele counts** | exact base; `mis` = any other non-N entry | usable reads: A/C/G/T with BQ ≥ 20; `-` and N not usable, `+` skipped | as v2 | as v3 |
| **Indel allele counts** | 1–2-char alt exact; longer alt: max over entries longer than 2 characters that contain or are contained in the alt | tolerant: same type, length ± 1, shared prefix agrees, summed; REF = ref base − insertion reads | as v2 | as v3 |
| **Consensus label** | max(r, a) ≥ 2 and max(r, a)/(r+a+mis) ≥ 0.6, plus two indel shortcuts | rule A: count_X ≥ n_min (3) and count_X/(r+a+o) ≥ f_min (0.6); sub-n_min / labelled / discarded | as v2 | as v3 |
| **Third allele** | `MIS`, unreachable in practice | `OTH`, tested on o itself | as v2 | as v3 |
| **Error** | per cell, pooled over targets: ΣMIS / (2 Σ(WT+MUT+MIS)), floored at 1e-4 | per target, pooled over cells: P_s = max(w / (d·N), ε), d = 2 SNV / 1 indel | as v2 | as v3 |
| **Null MUT probability** | err | P_s | P_null = min(1, P_s + c_s) | min(1, P_s + CPU(n_neg_mut, n_neg_umis)) |
| **Tail** | `nbinom.cdf(k; m, err)` | `binom.sf(m−1, m+k, P_s)` (the same function) | `binom.sf(m−1, m+k, P_null)` | same, with P_null_ub |
| **Decision** | MUT p < 0.1; WT p ≥ 0.9, or m = 0 and k ≥ 2 | as v1, plus `m ≥ m_min` for MUT and for the p ≥ 0.9 WT branch | as v2 | as v2 (m_min = 1) |
| **Outputs** | `<S>.csv`, `genotype.log` | `<S>.csv` (new schema), `<S>_targets.csv`, extended `genotype.log` | + contamination columns and log lines | research tables only (in v3.1 strict mode: the v3.1 outputs) |

**v3.1** behaves as v3 in relaxed mode and as v3-ub in strict mode in every row above, with three changes:

- **Null MUT probability:** chosen per run by `--genotyping_mode`.
- **Decision:** a target with P_null = 1 is uninformative, and every cell there is NA (v3 and v3-ub called its cells with m = 0 and k ≥ 2, or m ≥ m_min, WT).
- **Outputs:** `c_ub`, `mode` and `null_status` in `<S>_targets.csv`, and new `genotype.log` lines ([§12](#12-output-schema)).

## 3. UMI grouping

### v1: umi_tools, bundled per start, split in windows

Code: [`bin/long_reads/make_consensus.sh`][v1-mc] on `main`.

1. **Region filter.** `bedtools intersect -u` keeps every record overlapping a BED row, of any flag.
2. **umi_tools.** `umi_tools group --method adjacency --edit-distance-threshold 1 --paired --umi-tag=UB --extract-umi-method=tag`.
   - Bundling is umi_tools' default, per exact read start (and strand).
   - The corrected UMI is written to `BX`.
3. **MAPQ filter, then window split.** `samtools view -q 20`, then an awk split into one file per `BX` × chr × ⌊POS / `window_width`⌋ (`window_width` = 100).
4. **Group gate.** A group with fewer than `min_reads` lines (records, supplementary included) is deleted.
5. **Read groups.** Each surviving group becomes one read group (`LB` = its file name), for `bam-readcount -p`.

### v2: pysam, cell × target bundle, Levenshtein hybrid rule

Code: [`bin/long_reads/umi_grouping.py`][v2-ug], called by [`modules/consensus.nf`][v2-cons]. Commits `ddaa952` ([UMI grouping algorithm: Levenshtein hybrid merge][i38]) and `7d9409d` ([Cell × target UMI grouping in CONSENSUS][i39]).

**Bundle.** For cell c and target t, the bundle is:

> B(c, t) = { r : r primary mapped (flag ∧ 0x904 = 0), MAPQ(r) ≥ q_min, r has UB, span(r) ∩ I_t ≠ ∅ }

- **span(r)** is the read's reference span over the CIGAR operations M, D, = and X, split at every N. Introns are not coverage; deletions are.
- **I_t** is a 0-based, half-open interval. pos is the BED start minus 1, and k = `INDEL_K` = 1:
  - SNV: [pos, pos + 1);
  - deletion of L bases: [pos − k, pos + L + k);
  - insertion: [pos − k, pos + 1 + k).
- **No position term.** The key is cell × target only.
- **Overlapping targets.** A read in several bundles is grouped in each, on that bundle's counts.

**Merge rule.** Let n_u be the number of reads in B(c, t) with raw UB u. UMI a absorbs b iff:

> LD(a, b) ≤ D  and  ( n_a ≥ ρ·n_b − 1  or  ( n_b ≤ T and n_a ≥ n_b ) )

- The defaults are D = 2 (`umi_max_ld`), ρ = 2 (`umi_ratio`) and T = 3 (`umi_small_reads`).
- The first disjunct is the directional ratio. The second is the small clause, kept downhill by n_a ≥ n_b.

**Clustering.**

- UMIs are sorted by (−n_u, u), and each unassigned UMI in turn seeds a cluster.
- A depth-first walk absorbs every unassigned neighbour that the *current* node absorbs.
- LD is a banded Levenshtein. Candidate pairs come from deletion neighbourhoods, so all pairs within D are found without an all-pairs scan.
- The allele is never used.

**Output.**

- Every read × bundle record goes into one read group per cluster, named `<target_id>_<cluster>`. The same name is set as the `MI` tag.
- `count_consensus.py` scores only the read groups of the target's own bundle.

**Why** ([UMI splitting and window double counting][doc-umi-meas], PALM14E; [hybrid rule][doc-hybrid]):

- **umi_tools did almost nothing.** Its bundles were 56 % single-read, and only 1.7 % of reads got BX ≠ UB.
- **Windows split molecules.** 31 % of multi-read molecules spanned more than one 100 bp window. Read starts vary within a molecule (median range 6–15 bp), while the right end is fixed.
- **Raw UMIs form error families.** Within a cell × target, LD-1 and LD-2 pairs occur 45–950× above the cross-cell null. The false-merge rate at LD ≤ 2 is about 1–2 × 10⁻⁴ per molecule pair, below 1 % per cell × target.
- **Merged reads are as pure as intrinsic reads.** Reads absorbed at LD ≤ 2 disagree with the cluster majority at the within-molecule rate: for example 5.4 % vs 4.9 % at T1.
- **Counts were inflated.** `main` counted each molecule 5.4–8.1× on average.
- **T = 3 is a small correction.** It gives 1.6 % fewer clusters and changes 0.12 % of calls. The downhill guard matters: without it, merges triple and purity drops (up to 14 % at T4).

**Measured effect** ([attribution ladder][doc-regr], rung S1 → S2):

- Counts shrink 0.19× (WT) and 0.18× (MUT).
- 149 MUT → WT flips: the lone MUT "UMI" was a fragment of a WT molecule that the window split had separated.
- 20 WT → MUT flips, at single-UMI scale.

**Verification.** In the [merge gate][doc-regr], cluster membership matched an independent emulation in every one of 21,682 bundles and 81,160 clusters.

## 4. The read filter

| | v1 | v2 / v3 |
|---|---|---|
| Flags | none: secondary and supplementary records enter umi_tools and the groups | primary mapped only: `flag & 0x904 == 0` (`NOT_PRIMARY_MAPPED`) |
| MAPQ | `samtools view -q min_mapping_quality`, after umi_tools | `MAPQ ≥ min_mapping_quality`, before grouping (`is_primary_mapped`) |
| UB tag | required by umi_tools | reads without UB are dropped |
| `--paired` | passed to umi_tools on single-end long reads | gone |

**Why.** A read plus its supplementary record share UB and window, so **a single read passed `min_reads` = 2**. The filter alone halves T2's MUT calls (562 → 284) and moves 506 MUT calls to NA ([UMI measurement][doc-umi-meas], check 6; ladder rung S0 → S1: T2 481 → 243 MUT calls). minimap2 `-ax splice` writes no secondary records here, so the change is about supplementary ones. Commit `7d9409d`.

## 5. Consensus rule A

Code: [`bin/long_reads/count_consensus.py`][v2-cc] (`allele_counts`, `consensus_label`, `classify_counts`, `tally_clusters`). Commit `c9f35b2` ([Consensus rule A on usable reads][i33]); gate decided in [n_min gate: usable reads or all cluster reads][i22].

**v1** (`consensus_on_umi` on `main`). For each `BX` × window group, from its bam-readcount block: r (ref base), a (alt) and mis (any other non-N entry, insertions and other indels included). Then, in order:

1. **1-bp indel shortcut:** len(alt) = 2, a > 2 and a / (r + a) > 0.25 → MUT.
2. **≥ 3-bp indel shortcut:** len(alt) > 3 and a > 3 → MUT, *whatever the fraction*.
3. **Otherwise:** max(r, a) ≥ `min_reads` and max(r, a) / (r + a + mis) ≥ `min_fraction` → the label of the larger of r and a. `MIS` is never assigned: a tie or an mis majority puts max(r, a) / (r + a + mis) ≤ 0.5 < f_min.

**v2 / v3: rule A on usable reads.** For each cluster covering the target, (r, a, o) are its **usable** REF, ALT and OTH reads (§6, §7). Then:

> class = **sub-n_min** if r + a + o < n_min;
> else **X** ∈ {WT: r, MUT: a, OTH: o} if count_X ≥ n_min and count_X / (r + a + o) ≥ f_min;
> else **discarded**.

- **Defaults:** n_min = `min_reads` = 3 and f_min = `min_fraction` = 0.6. f_min must lie in (0.5, 1], so at most one allele qualifies.
- **OTH** is tested on o itself, not on o's largest component.
- **One rule for both types:** it is the same at SNV and indel targets; the shortcuts are removed.
- **Every covering cluster is exactly one of** sub-n_min, labelled (WT, MUT, OTH) or discarded. The sub-n_min and discarded ones are reported (§12), not used.

**Why.**

- **The ≥ 3-bp shortcut made false MUT calls.** It labelled deeply sequenced WT molecules MUT: their median depth was 250–1,198 reads at ≈ 10 % ALT, the within-molecule mixing rate. Removing it turned 24–30 T3 MUT calls into WT, with no recall lost ([indel labelling][doc-kit], §2).
- **The gate counts usable reads only.** A gate on all cluster reads turns a cluster with a single usable ALT read plus two reads with no site base into a MUT UMI (+138 NA → MUT in the ladder's S4n). Equation (1) of the spec requires the winning allele itself to reach n_min ([ladder][doc-regr], §4).
- **n_min goes from 2 to 3.** After clustering, sub-n_min clusters hold only 1.0–1.4 % of reads ([UMI measurement][doc-umi-meas], check 5). The S2 → S3 rung's 25 hard flips are all MUT → WT: lone 2-read MUT UMIs.

## 6. Two-pass bam-readcount and base quality at indels

Code: [`modules/consensus.nf`][v2-cons]. Commit `8493e65` ([Two-pass bam-readcount: no base-quality filter at indel targets][i35]); decided in [Base-quality filter for indel alleles][i17].

| | v1 | v2 / v3 |
|---|---|---|
| Passes | one: `bam-readcount -b min_base_quality (20) --site-list bed -p` | two, concatenated with the SNV pass first: SNV rows `-b snv_min_base_quality` (20); indel rows (`alt` starting `+`/`-`) `-b 0` |
| Empty pass | — | skipped |
| Site with both an SNV and an indel target | one line | one line per pass; SNV alts are scored on the first, indel alts on the last |

**Why.**

- **bam-readcount applies `-b` to a deletion through its anchor base**, the read base before it.
- **The filter is asymmetric.** At T3 it removed 37 % of deletion-like reads but 28 % of REF reads, and 78–97 % of near-miss deletions ([indel labelling][doc-kit], §5).
- **A per-base threshold doesn't fit an indel.** The decision was to filter SNVs only. The `min_base_qual` column of `<S>_targets.csv` reports what each target got.

**Effect.** At the S4 → S5 rung: 2 hard and 13 soft flips, all at T3. The SNVs are untouched.

## 7. Tolerant indel ALT

Code: `indel_matches` and `_indel_allele_counts` in [`count_consensus.py`][v2-cc]. Commit `e252b9c` ([Tolerant indel ALT match, shortcuts removed][i34]); decided in [Indel alleles under the uniform fmin consensus rule][i5].

> entry ≙ ALT  iff  sign(entry) = sign(alt)  and  | len(entry) − len(alt) | ≤ k  and  entry[:s] = alt[:s],  s = min(len)

- **k = `INDEL_K` = 1.** It is a code constant, not a parameter, and the same k widens the indel bundle (§3).
- **a is the sum** over matching entries. v1 took the max.
- **r = ref-base count − insertion reads.** bam-readcount counts an insertion read both on its anchor base and in its `+` entry. The excess is taken off r first, then off a non-REF anchor in o.
- **o** = the other bases plus non-matching indel entries.

**Why.**

- **v1's matching was inconsistent.** Alts of 1–2 characters had to match exactly. Longer alts took the max of any entry longer than 2 characters that contained or was contained in the alt, including far longer deletions; shorter entries such as `-T` against `-TA` went to `mis`.
- **k = 1 is enough at T3.** The near-miss of weight is `-TT` against `-TTA` (0.9 % of the site line). k = 0, 1 and 2 give identical calls ([indel labelling][doc-kit], §1, §3).
- **What the rule doesn't reach.** Position-shifted indels (8 % of deletion-like reads at T3) still never become ALT ([§15](#15-side-changes-prototype-unmerged), [§16](#16-known-limits-per-version)).

## 8. Per-target pooled error and the spec caller

Code: [`bin/long_reads/genotyping.py`][v2-gt] (`target_error`, `call`, `het_detect_lb`). Commits `3e17637` ([Per-target pooled error and spec caller][i36]) and `b161fd9` ([Per-target diagnostics][i37]); decided in [Experimental error for indel targets][i6].

**v1** (`genotyping.py` on `main`):

> err_c = Σ_t MIS_{c,t} / ( Σ_t (WT + MUT + MIS)_{c,t} + 10⁻⁸ ) / 2   (per cell, pooled over targets)

- **Floor.** Rows with err = 0 are "replaced" by the column minimum, which includes those zeros, so the step is a no-op. Only err = max(err, `baseline_error`) has an effect.
- **Tail:** p = `nbinom.cdf(k, n = m, p = err)`.
- **Calls:** MUT if p < 0.1; WT if p ≥ 0.9, or if m = 0 and k ≥ 2; NA otherwise.
- **p is NaN whenever m = 0.**

**v2** (per target t, pooled over cells):

> N_t = Σ_cells (WT + MUT + OTH),  w_t = Σ_cells OTH,  q̂_t = w_t / (d_t · N_t),  d_t = 2 (SNV) or 1 (indel)
> P_s,t = max(q̂_t, ε)   (P_s,t = ε when N_t = 0)
> p = P(X ≥ m),  X ~ Binomial(m + k, P_s,t)  =  `binom.sf(m − 1, m + k, P_s)`
> **MUT** if m ≥ m_min and p < 0.1;  **WT** if (m = 0 and k ≥ 2) or (m ≥ m_min and p ≥ 0.9);  **undetermined** otherwise, including 0 < m < m_min.

- **The thresholds are constants.** `MUT_P_MAX` = 0.1 and `WT_P_MIN` = 0.9, from spec §4. They are not parameters.
- **p is NaN only when m + k = 0.** When m = 0 and k > 0, p = 1; v1 wrote NaN there.
- **`het_detect_lb` = 1 − 0.5^k on WT calls.** It is a lower bound on the chance that a heterozygous cell would have shown a MUT UMI.
- **The two tails are the same function.** P(NegBin failures ≤ k) = P(Binomial(m + k) ≥ m). The ladder's S0 → S0+6 rung (v1 caller → spec caller on v1 counts) changes 0 calls.

**Why.** v1's consensus never assigns `MIS`, so err was 0 in every cell and fell to the floor. A per-cell error pooled over targets also mixes SNV and indel channels.

**What it changed on PALM14E: nothing.** v2's rule A also left w = 0 at every target, so P_s = ε = 10⁻⁴ everywhere and the S5 → S6 rung is a no-op ([ladder][doc-regr], §3). The caller was verified exactly instead: 34,629 / 34,629 calls and P_s in the merge gate.

## 9. v3: contamination rate c_s and P_null

Code: [`genotyping.py` @ `61d8809`][v3-gt] (`read_negative_cells`, `target_contamination`, `target_diagnostics`, `call`), plus [`subworkflows/long_reads/main.nf`][v3-sw] and [`modules/genotyping.nf`][v3-gtnf]. Commit `61d8809`, from the map [T/B negative controls vs blast calls][i60]; spec §5.

**Negative-control cells.** `--negative_cells` is a CSV with columns `sample` and `cell`: cells that cannot carry the targeted mutations, typically T/B/NK from the short-read annotation.

- **Rows.** A sample's rows are selected by `--sample`.
- **Matching.** Cells are matched to the run's `cell` strings exactly.
- **Calls.** Negative-control cells are still called like any other cell.

For each target t, over the negative-control cells 𝒩:

> n_neg_umis,t = Σ_{c ∈ 𝒩} (m + k),  n_neg_mut,t = Σ_{c ∈ 𝒩} m
> c_s,t = n_neg_mut,t / n_neg_umis,t   (0 if n_neg_umis,t = 0)
> P_null,t = min(1, P_s,t + c_s,t)
> p = P(X ≥ m),  X ~ Binomial(m + k, P_null,t)   — decision rule as v2

- **`n_neg_cells`** counts the negative-control cells with at least one WT or MUT UMI at the target, not all negative-control cells.
- **Without the file, v3 = v2.** c_s = 0, P_null = P_s and the calls are identical to v2.
- **Both entry points get it.** v2 already routes the FASTQ entry through `long_reads_from_tagged_bam`, so `--negative_cells` applies to both.

**New diagnostics:**

- **`n_MUT_neg`:** MUT calls left in negative-control cells.
- **The one-UMI test:** among cells with exactly one WT+MUT UMI at the target, the MUT fraction in negatives (`one_umi_mut_frac_neg`) vs in the other cells (`one_umi_mut_frac_other`).

**Behaviour** (spec Table 2, P_s = 10⁻⁴, c_s = 0.03). One MUT UMI next to 0–2 WT UMIs is MUT (p 0.030–0.088). Next to 3 or more it is undetermined (p 0.115 at k = 3). Two MUT UMIs at k = 0 give p = 0.0009.

**Why.** P_s sits at its floor, and a contaminating molecule (ambient RNA, a PCR chimera, barcode swapping) gives a *clean* MUT consensus that the OTH class can't see. So under v2 a single MUT UMI was significant in every cell. The only remedy, `min_mut_umis` = 2, removed most true calls at 2–5 UMIs per cell ([negative-control scoring][doc-negctl], PALM22E / PALM09E):

- **v1 and v2 were miscalibrated in negatives.** v1 was off by 250–1,210× and v2 by 6–400×. v1's own counts read MUT in 49 % and 20 % of negative-cell UMIs at two insertion targets.
- **v2 + `min_mut_umis` = 2 calibrated only by abstaining.** It made O_B = 0 calls in B and was 2–5× less sensitive.
- **v3 was the only rule calibrated without discarding single-UMI evidence.** Held-out O/E was 0.91 and 0.97 at PALM22E T4/T5, keeping about 2× the tumour calls of v2 + min2. PALM09E failed every contender (T3: O/E 1.70).
- **Verdict:** v3 is the provisional forward setting, for per-target clone fractions from high-prevalence clonal calls ([Verdict: which genotyping version to use for blast calls][i69]).

**Confirmation on the 8-patient pool** ([confirmation verdict][doc-verdict]): v3 fails the pooled calibration (O/E 1.66, p 0.0002) and passes the per-target precision gate (max FDR 0.17). The excess concentrates at **thin nulls**, where few negative UMIs put c_s near 0 but the held-out negatives still read MUT. v3 stays provisional, as the **relaxed mode**.

## 10. v3-ub: formula, re-call recipe and strict mode (v3.1)

> **In code from v3.1, as strict mode.** v3-ub was first a re-call of v3's outputs in research scripts (the recipe below). Release v3.1 (`genotype-v3` @ `e657b4f`) implements it as `--genotyping_mode strict`, from the [spec: relaxed/strict genotyping mode switch][i138]. Relaxed mode (the default) is v3. The two modes were offered post hoc ([confirmation verdict][doc-verdict], §5); the pre-registered verdict is rule 4, and v3 stays the provisional setting.

**Formula** ([confirmation pre-registration][doc-prereg], §3). For each target, from the v3 run's `<S>_targets.csv` with x = `n_neg_mut` and n = `n_neg_umis` (all negatives):

> CPU(x, n) = Beta⁻¹(0.95; x + 1, n − x)  (the one-sided 95 % Clopper–Pearson upper bound),  CPU = 1 if n = 0 or x = n
> P_null_ub = min(1, P_s + CPU(x, n))
> p_ub = P(X ≥ m),  X ~ Binomial(m + k, P_null_ub); decision rule as v3 with m_min = 1

For scale, CPU(0, n) = 1 − 0.05^(1/n): it is ≈ 0.26 at n = 10 and ≈ 0.095 at n = 30. With no MUT among the negatives, v3's c_s is 0 but v3-ub's bound is not.

**Re-call recipe.** This follows [Materialise per-cell v3-ub calls][i94], which reproduced the frozen scoring exactly. The script is [`mat94.py`][doc-mat94].

```python
import numpy as np, pandas as pd
from scipy.stats import beta
from genotyping import call        # bin/long_reads/genotyping.py @ 61d8809, imported, never re-implemented

def cpu(x, n):
    return 1.0 if n == 0 or x >= n else float(beta.ppf(0.95, x + 1, n - x))

targets = pd.read_csv(f"{S}_targets.csv")       # v3 run
calls   = pd.read_csv(f"{S}.csv")               # v3 run
targets["P_null_ub"] = np.minimum(1.0, targets["P_s"] +
    [cpu(x, n) for x, n in zip(targets["n_neg_mut"], targets["n_neg_umis"])])
calls = calls.merge(targets[["target_id", "P_null_ub"]], on="target_id")
calls["p_ub"], calls["genotype_ub"] = call(calls["MUT"].values, calls["WT"].values,
                                           calls["P_null_ub"].values, min_mut_umis=1)
# check: call(MUT, WT, P_null) reproduces calls["genotype"] with 0 differences
```

**Status and cost** ([confirmation verdict][doc-verdict]):

- **Calibration.** v3-ub passes the pooled calibration out of sample (O/E 0.63) and the precision gate (max FDR 0.09).
- **Loss.** It loses **11.2 %** of gated tumour calls against the 5 % cap: about 27 % at PALM14E and AML5, and up to 79 % at single thin-null targets.
- **Outside the gated set,** tumour calls fall 22 % and 7 targets go silent.
- **The verdict is pre-registered rule 4: neither contender is confirmed.** The post-hoc handoff offers v3-ub as an opt-in strict mode.
- **v3-ub was chosen in-sample** on PALM09E T3 ([exploratory sweep][doc-sweep]).
- **Per-patient MUT calls, v3 → v3-ub, all rows:** PALM14E 977 → 688, AML5 620 → 434, sAML1 595 → 366. WT calls change by at most +25.
- **The combined 10.7 % loss** (main arm plus the §9 supplementary arm) is supplementary only. Strict mode's stated cost is 11.2 %.

**In code (v3.1).** Code: [`genotyping.py` @ `e657b4f`][v31-gt] (`contamination_upper_bound`, `target_contamination`, `check_negative_cells`, `mode_warnings`, `call_targets`), [`lib/WorkflowMain.groovy`][v31-wm] and [`modules/genotyping.nf`][v31-gtnf].

- **The bound** is `contamination_upper_bound(n_neg_mut, n_neg_umis)`, named c_ub in the outputs and the glossary (CPU above). Its confidence level is the module constant `UB_CONFIDENCE` = 0.95, not a parameter, so strict mode stays the rule that was scored.
- **One switch, one mode per run.** `target_contamination` always computes both c_s and c_ub and sets P_null = min(1, P_s + c_s) in relaxed mode or min(1, P_s + c_ub) in strict mode. `call()` and the decision rule are unchanged. The pipeline never emits both modes' calls.
- **Relaxed = v3, strict = the re-call above.** Wherever P_null < 1, relaxed mode's calls are byte-identical to v3 @ `61d8809`, and strict mode's MUT calls equal this re-call on the same counts (unit tests).
- **The uninformative-target guard, both modes.** A target with P_null = 1 is uninformative: every cell there is NA, including cells with m = 0 and k ≥ 2. This is the one intended deviation from the scored rules, which called those cells WT. MUT calls are unaffected, so the guarantees hold. The verdict's "+25 WT calls at most" from v3 to v3-ub were at the targets this guard now makes NA. `null_status` records why the null is 1: `all_negatives_mut` (x = n > 0, both modes), `no_negatives` (n = 0; relaxed mode then has P_null = P_s and stays informative) or `ok`.
- **Negative-control checks.** Strict mode without `--negative_cells` fails at start-up, before any process runs. A sample whose listed negative-control cells match none of its cells is an error in strict mode and a warning in relaxed mode (c_s = 0 at every target). Strict mode with `min_mut_umis` > 1 warns: that combination was never measured.
- **HPC acceptance is still open** ([HPC acceptance run: both genotyping modes reproduce the scored calls][i145]): the per-patient MUT counts above, reproduced by the pipeline in strict mode, and v3's in relaxed mode.

## 11. Parameter surface

Source of truth from v2 on: [`nextflow_schema.json`][v3-schema], validated before any process runs (`validate_params` now defaults to `true`). Commit `d4e7ac1` ([Parameter surface: renames, retired-param warnings, schema validation][i30]).

| Parameter | v1 | v2 | v3 | Spec symbol | Notes |
|---|---|---|---|---|---|
| `input` | FASTQ samplesheet | FASTQ or tagged-BAM samplesheet | = | — | |
| `input_type` | — | **new**: `fastq` (default) or `tagged_bam` | = | — | §13 |
| `minimap2_mindex` | required | required only with `fastq` | = | — | |
| `negative_cells` | — | — | **new**, CSV (`sample`, `cell`), default none | c_s | §9 |
| `min_mapping_quality` | 20, applied after umi_tools | 20 (0–255), gates grouping | = | — | |
| `window_width` | 100 | **retired** | = | — | warns, ignored |
| `min_dist_umi_collapsing` | 1 | **retired** | = | — | warns, ignored |
| `umi_max_ld` | — | **new, hidden**: 2 (≥ 0) | = | D | |
| `umi_ratio` | — | **new, hidden**: 2 (≥ 1) | = | ρ | |
| `umi_small_reads` | — | **new, hidden**: 3 (≥ 0) | = | T | |
| `min_reads` | **2** (records per group, and max(r, a)) | **3** (≥ 1), usable reads of the label | = | n_min | default and meaning changed |
| `min_fraction` | 0.6 | 0.6, in (0.5, 1] | = | f_min | denominator now r + a + o |
| `min_base_quality` | 20, all targets | **renamed** → `snv_min_base_quality` | = | — | warns, value ignored |
| `snv_min_base_quality` | — | 20 (0–93), SNV targets only | = | — | §6 |
| `baseline_error` | 1e-4, per-cell floor | **renamed** → `error_floor` | = | — | warns, value ignored |
| `error_floor` | — | 1e-4, in (0, 1), per-target floor | = | ε | |
| `min_mut_umis` | — | **new**: 1 (≥ 1) | = | m_min | 2 = sensitivity check against single-UMI calls |
| `genotyping_mode` | — | — | **new in v3.1**: `relaxed` (default) or `strict`, an enum | P_null | §10. Strict needs `negative_cells` (start-up error without it) and warns with `min_mut_umis` > 1 |
| `blaze_expect_cells`, `blaze_edit_distance` | 5000, 1 | hidden, same defaults | = | — | |
| `container` | — (per-process `acox1/scmseq:1.0`) | **new, hidden**: pinned digest | = | — | §14 |
| `validate_params` | `false` | **`true`** | = | — | |

- **Retired parameters still run.** `WorkflowMain.warnRetiredParams` logs a migration message for each one (in any of its spellings: `a_b`, `a-b`, `aB`), and its value is ignored. So `--baseline_error 1e-3` on v2 runs with ε = 1e-4.
- **Constants that are not parameters:** k = 1 (`INDEL_K`), the 0.1 / 0.9 call thresholds, the error channels d (2 SNV, 1 indel), the WT depth threshold k ≥ 2 ([§17](#17-the-wt-depth-threshold-k_min-decided-split-out-to-v4)), and, from v3.1, strict mode's confidence level 0.95 (`UB_CONFIDENCE`).
- **The v3 column also stands for v3.1,** apart from the `genotyping_mode` row.
- **Prototype parameters** are not on any merged or version branch: `known_bc` (a samplesheet column) and `indel_window` ([§15](#15-side-changes-prototype-unmerged)).

## 12. Output schema

Commits `ce7b398` ([Output contract: OTH rename, target_id and clean `<sample>.csv`][i32]), `3e17637`, `b161fd9` and `61d8809`. Published under `<outdir>/<sample>/`.

### `<sample>.csv`: one row per cell × target

| v1 | v2 | v3 |
|---|---|---|
| *(unnamed index)* | — (no index) | — |
| `chr`, `start`, `end`, `ref`, `alt` | → `target_id` = `chr:start:ref>alt` (start = the 1-based bam-readcount position, i.e. the BED start) | = |
| `gene` | `gene` | = |
| — | `type`: `SNV`, or `INDEL` for a `+`/`-` alt | = |
| `WT`, `MUT` | `WT`, `MUT` | = |
| `MIS` | → `OTH` | = |
| `cell` (after `MIS`, before `err`) | `cell` (first column) | = |
| `err` (per cell) | → `P_s` (per target) | `P_s` |
| — | — | **`c_s`**, **`P_null`** |
| `p` (NaN when MUT = 0) | `p` (NaN only when MUT + WT = 0) | `p`, computed with P_null |
| `genotype` | `genotype` | = |
| — | `het_detect_lb` | = |
| — | — | **`negative_control`** (last column) |

v2 column order: `cell, target_id, gene, type, WT, MUT, OTH, P_s, p, genotype, het_detect_lb`. v3 inserts `c_s, P_null` after `P_s` and appends `negative_control`.

**v3.1:** the columns are unchanged. `P_null` holds the null actually used, P_s + c_s (relaxed) or P_s + c_ub (strict), so `p` can be recomputed from the row. At an uninformative target (P_null = 1) `genotype` is empty (NA) in every cell.

### `<sample>_targets.csv`: one row per target (new in v2)

| Group | Columns | Version |
|---|---|---|
| Identity | `target_id`, `gene`, `type` | v2 |
| Error | `N`, `w`, `d`, `q_hat`, `eps`, `P_s`, `floor_applied` | v2 |
| Contamination | `n_neg_cells`, `n_neg_umis`, `n_neg_mut`, `c_s`, `P_null` | **v3** (after `floor_applied`) |
| | `c_ub` (between `c_s` and `P_null`), `mode`, `null_status` (after `P_null`) | **v3.1**: the same column set in both modes. `P_null` is the null of the run's mode; `null_status` ∈ {`ok`, `no_negatives`, `all_negatives_mut`} |
| Limitations | `min_base_qual`, `wt_reads`, `wt_altlike_reads`, `wt_altlike_frac` (these three: indel only, NaN at SNVs), `mixed_discarded`, `subnmin_umis`, `subnmin_reads` | v2 |
| Call counts | `n_MUT`, `n_WT`, `n_undet`, `n_MUT_single_umi` | v2 |
| | `n_MUT_neg`, `one_umi_mut_frac_neg`, `one_umi_mut_frac_other` | **v3** |

Definitions are in the [v3 README][v3-readme], "Output Structure".

### Intermediate per-cell counts (`<cell>_table.csv` → COLLAPSE → `counts.tsv.gz`, not published)

- v1: `chr, start, end, ref, alt, gene, WT, MUT, MIS, barcode`.
- v2 / v3: `chr, start, end, ref, alt, gene, WT, MUT, OTH, wt_reads, wt_altlike_reads, mixed_discarded, subnmin_umis, subnmin_reads, barcode`.
- COLLAPSE concatenates them unchanged in every version. The file is comma-separated despite its `.tsv` name.

### Logs

- **`genotype.log`:**
  - v1 has 5 lines: cells, UMIs, median UMIs per cell, median genes per cell, fraction of cells with UMIs.
  - v2 adds 12 lines: call totals, m = 1 MUT calls and their fraction, WT calls at k = 2 / 3 / ≥ 4, median and minimum `het_detect_lb`, the targets at the floor, and `min_mut_umis`.
  - v3 adds 3 lines: negative-control cell count, the targets with c_s > 0 and their c_s, and the MUT calls in negatives.
  - v3.1 opens the log with `Genotyping mode: <mode>`, then any `Warning: …` lines (zero matched negative-control cells in relaxed mode; strict mode with `min_mut_umis` > 1), then, with `--negative_cells`, `Negative-control cells with counts: M of L listed for sample S`. The contamination block adds `Uninformative targets (P_null = 1): n of N: …`, listing each target with its `null_status`.
- **`target.log`, `blaze.log`:** unchanged. `blaze.log` is not written with `--input_type tagged_bam`.

**Not in any version's output:** UMI sequences and cluster membership. v1 deletes its grouping intermediates inside the task, and v2/v3 delete `grouped.bam`.

### v3-ub (research tables only)

The v3 per-cell table plus `P_null_ub`, `p_ub` and `genotype_ub`, joined on (`cell`, `target_id`) ([§10](#10-v3-ub-formula-re-call-recipe-and-strict-mode-v31)). From v3.1 a strict-mode run writes the standard outputs instead, with `mode` = `strict`.

## 13. Tagged-BAM entry point

Commit `4c87d1c` ([Entry point from a tagged BAM][i31]). Code: [`main.nf`][v2-main] (`extract_tagged_bam_csv`) and [`subworkflows/long_reads/main.nf`][v3-sw].

- **What it skips.** `--input_type tagged_bam` skips BLAZE, MERGE_READS, MINIMAP2 and FIXTAGS and starts at SPLIT_BAM.
- **Samplesheet.** Columns `sample` and `bam`, one row per sample; a repeated sample is an error.
- **The BAM.** Reads aligned to `--minimap2_input_genome`, with `CB` and `UB` tags, as FIXTAGS writes them (`CB_UB.bam`). It needs no sorting or indexing.
- **One workflow tail.** The FASTQ entry now runs BLAZE → … → FIXTAGS and then calls the same `long_reads_from_tagged_bam` workflow, so both entries share every step after FIXTAGS.

**Why.** Two runs from the same tagged BAM see identical reads, without BLAZE run-to-run noise. On PALM14E, identical FASTQ runs differ in about 40 calls. Every version comparison since then (the merge gate, the negative-control and confirmation runs) runs on a canonical tagged BAM per sample.

## 14. Container, tests and CI

### Container

Commits `a5697cc`, `7240850`, `e23db27`, `e468c65`, `aa6fbfe` ([Pinned container referenced by digest][i25]).

| | v1 | v2 / v3 |
|---|---|---|
| Image | `docker://acox1/scmseq:1.0`, set per process in `config/base.config` | `ghcr.io/dimadatascience/nanogen@sha256:764368d6…`, `process.container = params.container` |
| Base | `python:3.9-bullseye`, `apt-get upgrade` | `debian:bookworm-slim` by digest |
| Conda | Mambaforge "latest", unpinned packages | Miniforge 24.3.0-0 by SHA-256; [`docker/environment.yml`][v2-env] pins every version (python 3.10.14, numpy 2.0.1, pandas 2.2.2, scipy 1.14.0, pysam 0.22.1, samtools/htslib 1.20, bedtools 2.31.1, minimap2 2.28, bam-readcount 1.0.1, blaze2 2.4.0, umi_tools 1.1.5, …) |
| bam-readcount | built from git HEAD | bioconda 1.0.1 |
| Docker profile | `docker.userEmulation` (removed in recent Nextflow) | `docker.runOptions = '-u $(id -u):$(id -g)'` |

- **Same versions as the old image.** The pinned versions match `acox1/scmseq:1.0`, so the container alone changes no behaviour.
- **umi_tools stays in the image,** but no v2/v3 process calls it.
- **v3 uses v2's image unchanged.**

### Tests

v1 has no tests. Commits: [Test harness and CI skeleton][i26] (`ed53c60`, `0710f31`, `b910e9b`), [Synthetic fixture generator][i27] (`a85ba61`, `83ac49b`), [Pure-function refactor guarded by characterisation tests][i28] (`1e099ed`, `b539149`).

- **pytest** (`tests/unit/`, run in the pinned image), counted as test functions before parametrisation:
  - `test_umi_grouping.py`: 51;
  - `test_count_consensus.py`: 35;
  - `test_genotyping.py`: 48 in v2, **76 in v3** (+28 for c_s, P_null and the one-UMI test);
  - `test_fixtures.py`: 23;
  - `test_param_schema.py`: 18;
  - `test_stubs.py` and `test_smoke.py`: 3.
- **nf-test** (Nextflow pinned at 25.04.4, nf-test at 0.9.2):
  - `main.nf.test`: stub runs of both entries, plus failure cases (samplesheet / `input_type` mismatch, duplicate sample, missing `minimap2_mindex`, out-of-range parameter) and the retired-parameter warning;
  - `tagged_bam.nf.test`: a snapshot of the real tail on a synthetic tagged BAM;
  - `consensus_tail.nf.test`: a CONSENSUS → COLLAPSE → GENOTYPING snapshot. v3 adds a case with negative-control cells.
- **Fixtures.** `tests/fixtures/make_fixtures.py` builds a seeded synthetic contig, targets, per-cell BAMs and a tagged BAM. `--check` fails on drift.

### CI (`.github/workflows/`, new in v2)

- **`ci.yml`** has two jobs:
  - *unit*: the fixture drift check, then pytest, both in the pinned image;
  - *nf-test*: `--profile docker`.

  It triggers on PRs to `main` or `genotype-v2` and on pushes to `genotype-v2`.
- **`docker.yml`** builds and pushes the image when `docker/**` changes and reports the digest to adopt.
- **`spec.yml`** builds `genotyping.tex` with a pinned TeX Live image. It fails a PR that changes the `.tex` without the `.pdf`.

**CI status.** v2's tip `9c233de` is green. **`genotype-v3` has never run CI**: no push trigger covers it and no PR is open. Its commit notes that the nf-test snapshots were not run locally either.

## 15. Side changes (prototype, unmerged)

Both are documented here because the v3-era runs used their effects. Neither is in v1, v2, v3 or v3-ub.

### BLAZE known-barcode list (`aa30310`, `prototype/known-bc-list`)

- **The change.** An optional `known_bc` samplesheet column gives a sample's short-read cell barcodes: plain or gzipped, `-1` suffix stripped, the same file on every lane.
- **What BLAZE does with it.** It runs `--no-whitelisting --known-bc-list` instead of building its own whitelist from long-read barcode counts. Without the column, behaviour is unchanged.
- **What it touches.** `main.nf` (`extract_csv`) and `modules/blaze.nf`. **It changes cell barcodes, not UMIs.**
- **Why.** BLAZE's per-lane count cutoff is unstable (4,997 vs 9,750 barcodes on two lanes of one sample). On the PALM14E pilot, the list raised covered negative cells 26 % and covered tumour cells 5 %, with 0.5 % more on-target reads. The pre-registered rule passed ([Cell barcodes: short-read known list instead of BLAZE whitelisting][i82]).
- **Status.** Adopted *as data*: the census tagged BAMs were regenerated with it ([Regenerate census tagged BAMs with the short-read known barcode list][i85]). The code isn't merged.

### Position-tolerant indel window (`c77e147`, `prototype/position-tolerant-indel`, built on `61d8809`)

- **The rule.** A read is ALT at an indel target if it carries an indel of the same type, length within ± 1, whose left end lies within W = 12 bp of the target's, *whatever its sequence*.
- **How it's built.** A pysam pass in `umi_grouping.py` finds the reads this makes ALT that bam-readcount's line does not, and `count_consensus.py` moves them to ALT. Hidden `indel_window` (default 12): −1 gives v3 exactly, 0 the anchor only.
- **New per-cell columns:** `tol_reads`, `tol_unseen_reads` and `brc_mismatch_umis`.
- **Why.** Position-shifted deletions are invisible to the per-site line ([indel labelling][doc-kit], §4). Read-level, the rule added about 19 % Leukemic MUT-UMI cells at PALM22E T4 ([PALM09E indel MUT loss in v3 consensus counts][i70]).
- **Status: not worth a code ticket** ([Indel arm][i91]).
  - The gain (+58.8 % gated tumour calls) is one target.
  - The arm fails pooled calibration (O/E 1.66, inherited from v3).
  - It adds noise at other indel targets: PALM08E T7 tumour calls 0 → 45 at FDR 2.1.

## 16. Known limits per version

### v1 (`main`)

- **Over-counting.** Supplementary records count as reads, so a single read passes `min_reads` = 2. Windows split molecules (31 %), and umi_tools corrects 1.7 % of reads. Each molecule is counted 5.4–8.1× on average ([UMI measurement][doc-umi-meas]).
- **Indel shortcuts make false MUT UMIs** from deep WT molecules ([indel labelling][doc-kit], §2).
- **The error is always at its floor.** `MIS` is unreachable, so err = 0 → 1e-4 in every cell ([ladder][doc-regr], §3). A single MUT UMI is significant unless the cell has ≳ 10³ WT UMIs.
- **`-b 20` filters deletions by anchor quality,** asymmetrically ([indel labelling][doc-kit], §5).
- **Miscalibrated in negatives by 250–1,210×.** Unusable at indel targets ([negative-control scoring][doc-negctl]). Rejected for blast calls.
- **No audit trail.** Grouping intermediates are deleted inside the task. Cluster membership can only be emulated (the ladder's S0, 98.7 % count-identical).

### v2

- **P_s sits at the floor in practice** (w = 0 at every PALM14E target). A contaminating MUT UMI is indistinguishable from a real one: 60 % of PALM14E MUT calls rest on one MUT UMI ([merge gate][doc-regr]).
- **Miscalibrated in negatives by 6–400×** ([negative-control scoring][doc-negctl]). `min_mut_umis` = 2 calibrates only by abstaining.
- **Within-molecule mixing of 5–13 % at het targets** (chimeras / template switching) is below f_min and goes uncorrected ([UMI measurement][doc-umi-meas], 4b).
- **Indel blind spots.** Position-shifted indels stay off the per-site line (§7, §15). Weak indel signal that sits in mixed UMIs can't be called by any per-UMI majority rule ([PALM09E indel MUT loss][i70]).
- **WT on k = 2.** A cell is called WT on m = 0 and k ≥ 2, so `het_detect_lb` can be 0.75. k_min = 3 is decided but not in code ([§17](#17-the-wt-depth-threshold-k_min-decided-split-out-to-v4)).
- **Run-to-run noise.** Identical FASTQ runs differ in about 40 calls. Use the tagged-BAM entry to compare.

### v3

- **c_s is one rate per target for every cell of a sample.** It doesn't scale with each cell's ambient fraction (spec §5).
- **A variant really present in the negatives inflates c_s:** germline, clonal haematopoiesis or lymphoid involvement. The outlier flag excluded 20 of 57 pool targets, including all five tumour-evaluable sAML1 targets (c_s 0.26–0.61) ([confirmation verdict][doc-verdict], §3).
- **Thin nulls.** A c_s near 0 from few negative UMIs is a weak estimate. Pooled O/E is 1.66: more false MUT calls in non-tumour cells than the model expects, concentrated at thin nulls.
- **Validated use only:** per-target clone fractions from high-prevalence clonal calls. Not multi-target "any MUT" labels, and not low-burden/MRD questions ([Verdict: which genotyping version to use for blast calls][i69]).
- **Per-target calibration is not confirmable** on the census, and a single-site miss of PALM09E T3's size (O/E ≈ 1.7) can't be ruled out.
- **Silent barcode mismatches.** `--negative_cells` is matched on exact `cell` strings. A list in another barcode format (e.g. with a `-1` suffix) matches no cell: c_s = 0, logged only as "Negative-control cells: 0". The same happens when the CSV's `sample` values don't exactly match the samplesheet's sample name. *Closed in v3.1:* a warning in relaxed mode, an error in strict mode.
- **When P_null = 1, every cell with m ≥ m_min is called WT.** This happens when every negative UMI at a target is MUT (c_s = 1): `call` gives p = 1 ≥ 0.9. *Closed in v3.1:* those cells are NA.
- **Never run in CI** (§14). *Closed in v3.1:* CI runs on `genotype-v3`.
- **WES correction.** The verdict's §3 says "PALM07E and PALM21E have no WES". That is wrong for both: PALM07E has WES and forms the §9 supplementary arm (2 loci in 1 patient), and PALM21E has WES but no copy-neutral target, so it has no clonal set ([confirmation verdict][doc-verdict], §7; [Score the §9 supplementary arm for PALM07E T1/T3][i133]).

### v3-ub

- **In code from v3.1 as strict mode** (§10).
- **Over-corrects** (O/E 0.63) and loses 11.2 % of gated tumour calls (about 27 % at PALM14E and AML5).
- **Chosen in-sample** on PALM09E T3.
- **Targets without negatives are silenced.** With n_neg_umis = 0 (or x = n), CPU = 1, so P_null_ub = 1. No MUT call is possible at that target, and every covered cell with m ≥ 1 or k ≥ 2 is called WT. *Closed in v3.1:* those cells are NA, and the target is reported as uninformative.

### v3.1

**The P_null = 1 hole is closed.** A target whose null reaches 1 is uninformative in both modes: its cells are NA, never WT, its `null_status` says why, and the log lists it. These limits remain, worded as scored ([confirmation verdict][doc-verdict], §3 and §5):

- **The modes are post hoc.** The pre-registered verdict is rule 4: neither mode is confirmed, and relaxed mode stays the provisional setting. There is no rule for choosing a mode.
- **Relaxed mode (v3):** the null is under-estimated ≈ 1.66× on average (pooled O/E 1.66, p 0.0002; leave-one-patient-out 1.52–1.85). Weak-null pass at PALM14E {T3–T5}: precision there holds only under the point-estimate null.
- **Strict mode (v3-ub):** over-corrects (O/E 0.63). It costs **11.2 %** of gated tumour calls (≈ 27 % at PALM14E and AML5, up to 79 % at single thin-null targets), and −22 % tumour calls and 7 targets silenced outside the gated set. It silences more where negatives are sparse: c_ub grows as n_neg_umis shrinks, and a target with no negative UMIs is uninformative.
- **Precision scope, both modes:** 8 loci in 4 patients, plus the §9 supplementary arm of 2 loci in 1 patient (PALM07E). See the WES correction under v3.
- **Per-target calibration** is not confirmable on this census.
- **The blind spot,** verbatim: "On this census, neither the pooled test nor the site screen can rule out a single-site miss the size of PALM09E T3's (O/E ≈ 1.7). A pooled pass therefore means 'no average miss ≥ 1.5× and no gross site miss on well-covered targets', **not** 'no T3-like site misses'."
- **No guarantee at flagged-type targets.** The outlier flag excluded 20 of 57 pool targets, including all of sAML1's tumour-evaluable targets; the tumour-side claim doesn't reach sAML1.
- **Validated use only:** per-target clone fractions from high-prevalence clonal calls. Not multi-target "any MUT" labels, and not low-burden/MRD questions.
- **Held-out vs production.** Calibration was measured on a held-out split of the negative-control cells, while precision and loss were measured in-sample. A production run estimates c_s and c_ub from all negative-control cells, so its `n_MUT_neg` is an in-sample count, not a calibration test.
- **Not yet confirmed on HPC** ([HPC acceptance run: both genotyping modes reproduce the scored calls][i145]).

## 17. The WT depth threshold k_min (decided, split out to v4)

Every version calls a cell WT on **m = 0 and k ≥ 2**. The constant is hard-coded (`wt >= 2` in v1, `(mut == 0) & (wt >= 2)` in v2/v3), and there is no parameter for it. v2/v3 also call WT on m ≥ m_min and p ≥ 0.9 (§8).

### The decision

**k_min = 3, for SNVs and indels.** It was decided in [Minimum WT UMIs for a WT call (k_min 3, 4 or 5)][i114] by a [pre-registered rule][i114-prereg] that a script applied mechanically to sealed tables, with no override ([resolution][i114-res]; script and aggregate output in [`docs/research/kmin/`][doc-kmin] on the throwaway branch `research/114-kmin`).

- **One value everywhere.** The same k_min applies to every compartment, in both relaxed (v3) and strict (v3-ub) mode. It is never set per target.
- **Reached through the floor, not a trade-off.** The candidates were 3, 4 and 5. The rule takes the smallest k that meets both the het-miss bound α = 0.10 and a 30 % coverage cap; otherwise the largest k within the cap, with a floor of 3. No k meets α, and no k stays within the cap for SNVs, so the rule falls to 3.
- **α = 0.10 is not met.** P(het miss | k) = (1 − a_ref)^k, where a_ref is the 10th percentile of the allelic fraction over the clonal targets (catalogue §4). Meeting α at k ≤ 5 would need a_ref ≥ 0.37 for SNVs.
- **Indels take the SNV value.** Their referent has only 3 clonal targets (fewer than 5). Their own result, also 3, is reported only.
- **Robust.** A sensitivity grid (α ∈ {0.05, 0.10, 0.15} × cap ∈ {20, 30, 40} %) gives 3 in every cell.

| | SNV | indel |
|---|---|---|
| Referent targets (C4-evaluable, clonal) | 7 | 3 |
| a_ref | 0.347 | 0.102 |
| P(het miss), binomial, k = 3 / 4 / 5 | 0.279 / 0.182 / 0.119 | 0.724 / 0.650 / 0.583 |
| P(het miss), beta-binomial at median ρ, k = 3 / 4 / 5 | 0.573 / 0.555 / 0.541 | 0.842 / 0.827 / 0.816 |
| Coverage cost, negative-control compartment at clonal targets, median over patients (n = 5), k = 3 / 4 / 5 | 45.6 / 58.7 / 62.7 % | 30.0 / 58.1 / 72.5 % |
| **k_min** | **3** | **3** |

The coverage cost is the share of WT calls with m = 0 and k < k_min among all MUT + WT calls at k = 2.

### The p ≥ 0.9 clause becomes a het-exclusion test

The clause `m ≥ min_mut_umis & p ≥ 0.9 → WT` is replaced. With m ≥ 1, a cell is called WT only if all three hold, and is NA otherwise:

> p ≥ 0.9,  k ≥ k_min,  P(X ≤ m),  X ~ Binomial(m + k, a_ref)  ≤  α

At m = 0 this reduces to the k_min rule. No m/n cap is used.

### Measured effect (from the decision tables)

- **Negative-control compartment** (WT is the truth there): k = 3 removes 45.6 % (SNV) and 30.0 % (indel) of calls, median over patients.
- **Tumour compartment**, median / worst patient: 11.2 / 31.6 % (SNV), 16.2 / 66.7 % (indel). Reported only.
- **The replaced clause** supplies 9.1 % of v3's tumour WT calls at clonal SNV targets (148 calls; v3-ub 171, 10.4 %). For indels it supplies 1 call (v3) and 7 (v3-ub). How many survive the het-exclusion test needs per-cell m and k. That count goes to the QC report.
- **Plateau caveat.** In v3, the WT-call rate of tumour cells at clonal targets plateaus at k = 3 for SNVs but at k = 5 for indels, in all 5 patients. The indel plateau sits above the chosen k.

**Read WT calls together with k.** At k = 3, about 1 in 4 het cells at the worst-decile SNV allelic fraction reads WT. A higher k would cost more than half of true-WT coverage.

**Disclosure.** The driving dev saw three of the decision inputs (D3–D5) before the rule was fixed. They did not see D2 or the per-target allelic fractions. The mechanical rule removed discretion after unsealing.

### Not in code: split out of the v3.1 handoff into a future v4 spec

No version implements this, v3.1 included. The [confirmation verdict][i90] opened one `/to-spec` handoff for these changes and the relaxed/strict mode switch. The [spec: relaxed/strict genotyping mode switch][i138] **split the k_min package out**: v3.1 ships the mode switch, and the package below becomes a follow-on spec, release **v4**.

- **Why split it.** The a_ref guard (item 4) would turn gated loci to NA: a gated indel locus whose c_s ≈ 0.106 exceeds the indel a_ref of 0.102, and strict mode's thin-null loci. The guarantees and costs stated for the two modes would then no longer describe the shipped code.
- **Decisions still open for v4:** which a_ref applies per variant class, and the conflict between "set per variant class" and "one value everywhere".

The package:

1. **k_min = 3 as the default in both modes**, replacing the hard-coded 2. It should be a parameter.
2. **The clause replaced by the het-exclusion test** above.
3. **`het_detect_lb` → (1 − a_ref)^k**, replacing 1 − 0.5^k (§8).
4. **A target-level P_null guard.** A target with P_null ≥ a_ref is uninformative, and all its cells are NA. v3.1 already closes the narrower P_null = 1 hole in both modes (§10, §16); this guard would widen it.
5. **A spec revision of `genotyping.tex`** (see below).

The biology reviewer also suggested a dropout-corrected clone-fraction estimate (a mixture over the distribution of k). It is noted, not decided.

### Spec: `genotyping.tex` needs a revision

The spec lives on the v2/v3 branches only ([`docs/genotyping/genotyping.tex` @ `61d8809`][spec-v3]; `main` has none). Both the v2 and the v3 text state the k ≥ 2 rule, so it needs revising:

- **§4, decision rule:** "WT: m = 0 and k ≥ 2, or p ≥ 0.9". The Undetermined class lists "m = 0 with k < 2".
- **§4, the reduced rule:** "WT if no mutated UMI and at least two WT UMIs".
- **§4 limitations, WT sensitivity:** reports 1 − 0.5^k as the het-detection lower bound, which ignores allelic imbalance.
- **A pre-existing mismatch.** The spec's "or p ≥ 0.9" carries no m ≥ m_min condition, but the code does (`enough_mut & (p >= WT_P_MIN)`). Taken literally, the spec calls a cell WT at m = 0 and k = 1 (p = 1), which contradicts its own Undetermined line. The revision should state the m ≥ 1 condition of the het-exclusion test explicitly. *Fixed in the v3.1 spec,* which states m ≥ m_min on the p ≥ 0.9 clause and renames the Undetermined class NA.

The k_min revision is not written here. It belongs to the v4 spec.

## 18. Provenance: issue → PR → commit

v2 PRs merged into `genotype-v2`, in merge order:

| Change | Issue | PR | Feature commit(s) |
|---|---|---|---|
| Pinned container | [Pinned container referenced by digest][i25] | #42 | `a5697cc`, `7240850`, `e23db27`, `e468c65`, `aa6fbfe` |
| Test harness, CI | [Test harness and CI skeleton][i26] | #43 | `ed53c60`, `0710f31`, `b910e9b` |
| Parameter surface | [Parameter surface: renames, retired-param warnings, schema validation][i30] | #44 | `d4e7ac1`, `c8583fa` |
| Fixtures | [Synthetic fixture generator with drift check][i27] | #45 | `a85ba61`, `83ac49b` |
| Spec revision | [Spec revision: genotyping.tex amended for genotype-v2][i29] | #46 | `a963a33` |
| Pure-function refactor | [Pure-function refactor guarded by characterisation tests][i28] | #47 | `1e099ed`, `b539149`, `8f3324c` |
| Output contract | [Output contract: OTH rename, target_id and clean `<sample>.csv`][i32] | #48 | `ce7b398` |
| Tagged-BAM entry | [Entry point from a tagged BAM][i31] | #49 | `4c87d1c` |
| Hybrid merge (pure) | [UMI grouping algorithm: Levenshtein hybrid merge][i38] | #50 | `ddaa952` |
| Two-pass bam-readcount | [Two-pass bam-readcount: no base-quality filter at indel targets][i35] | #51 | `8493e65` |
| Rule A | [Consensus rule A on usable reads with the sub-n_min / labelled / discarded split][i33] | #52 | `c9f35b2` |
| Spec caller | [Per-target pooled error and spec caller][i36] | #53 | `3e17637` |
| Tolerant indel ALT | [Tolerant indel ALT match, shortcuts removed][i34] | #54 | `e252b9c` |
| Cell × target grouping | [Cell × target UMI grouping in CONSENSUS][i39] | #55 | `7d9409d`, `46c98d8`, `5316d4a` |
| Diagnostics | [Per-target diagnostics and extended genotype.log][i37] | #56 | `b161fd9`, `6a3ff37` |
| README | [README genotyping model and genotype-v2 migration note][i40] | #57 | `b4af836` |
| Merge gate | [Merge gate: genotype-v2 fidelity on PALM14E (HPC)][i41] | #58 | `44fbee2`, `b9c8e20` |

**Decisions behind them** (map [NanoGen genotype-v2][i3]):

- [UMI grouping redesign: key, distance and n_min][i12];
- [Indel alleles under the uniform fmin consensus rule][i5];
- [Experimental error for indel targets][i6];
- [Base-quality filter for indel alleles][i17];
- [n_min gate: usable reads or all cluster reads][i22];
- [Output schema][i7];
- [Parameter surface][i18].

**After v2:**

- **v3:** `61d8809`, from the map [T/B negative controls vs blast calls][i60] and its verdict [Verdict: which genotyping version to use for blast calls][i69].
- **v3-ub:** defined in [Pre-register the confirmation pass bar][i78], scored in [Score v3 vs v3-ub against the confirmation pre-registration][i89], ruled on in [Verdict: does genotype-v3 hold, or does v3-ub replace it?][i90], and materialised in [Materialise per-cell v3-ub calls][i94]. The §9 supplementary arm was scored in [Score the §9 supplementary arm for PALM07E T1/T3][i133].
- **v3.1:** `e657b4f` on `genotype-v3`, from the [spec: relaxed/strict genotyping mode switch][i138]. PRs merged into `genotype-v3`, in merge order:

| Change | Issue | PR | Merge commit |
|---|---|---|---|
| CI on the branch | [Run CI on the genotype-v3 branch][i139] | #146 | `77098ab` |
| Mode switch | [Strict mode end to end: --genotyping_mode relaxed\|strict][i141] | #154 | `fa2ccce` |
| Uninformative-target guard | [Uninformative-target guard: P_null = 1 gives NA, in both modes][i142] | #155 | `4cbd9d9` |
| Negative-control checks | [Negative-control checks and warnings for the genotyping modes][i143] | #160 | `e657b4f` |

  The domain language and ADR 0001 landed on `main` ([Domain language: canonical CONTEXT.md and ADR 0001 for the genotyping modes][i140], #148). The user-facing docs are [User-facing docs for the two genotyping modes (README, versions.md, genotyping.tex)][i144]; HPC acceptance is [HPC acceptance run: both genotyping modes reproduce the scored calls][i145].
- **Prototypes:** [Cell barcodes: short-read known list instead of BLAZE whitelisting][i82] (`aa30310`) and [Build position-tolerant indel matching on a prototype branch][i75] (`c77e147`).

<!-- links: code at the version SHAs -->
[v1-mc]: https://github.com/dimadatascience/NanoGen/blob/9fe147a/bin/long_reads/make_consensus.sh
[v2-ug]: https://github.com/dimadatascience/NanoGen/blob/9c233de/bin/long_reads/umi_grouping.py
[v2-cc]: https://github.com/dimadatascience/NanoGen/blob/9c233de/bin/long_reads/count_consensus.py
[v2-gt]: https://github.com/dimadatascience/NanoGen/blob/9c233de/bin/long_reads/genotyping.py
[v2-cons]: https://github.com/dimadatascience/NanoGen/blob/9c233de/subworkflows/long_reads/modules/consensus.nf
[v2-main]: https://github.com/dimadatascience/NanoGen/blob/9c233de/main.nf
[v2-env]: https://github.com/dimadatascience/NanoGen/blob/9c233de/docker/environment.yml
[v3-gt]: https://github.com/dimadatascience/NanoGen/blob/61d8809/bin/long_reads/genotyping.py
[v3-sw]: https://github.com/dimadatascience/NanoGen/blob/61d8809/subworkflows/long_reads/main.nf
[v3-gtnf]: https://github.com/dimadatascience/NanoGen/blob/61d8809/subworkflows/long_reads/modules/genotyping.nf
[v3-schema]: https://github.com/dimadatascience/NanoGen/blob/61d8809/nextflow_schema.json
[v3-readme]: https://github.com/dimadatascience/NanoGen/blob/61d8809/README.md
[spec-v3]: https://github.com/dimadatascience/NanoGen/blob/61d8809/docs/genotyping/genotyping.tex
[spec-v31]: https://github.com/dimadatascience/NanoGen/blob/genotype-v3/docs/genotyping/genotyping.tex
[v31-gt]: https://github.com/dimadatascience/NanoGen/blob/e657b4f/bin/long_reads/genotyping.py
[v31-wm]: https://github.com/dimadatascience/NanoGen/blob/e657b4f/lib/WorkflowMain.groovy
[v31-gtnf]: https://github.com/dimadatascience/NanoGen/blob/e657b4f/subworkflows/long_reads/modules/genotyping.nf

<!-- links: research documents -->
[doc-umi-meas]: https://github.com/dimadatascience/NanoGen/blob/9c233de/docs/research/umi-measurement.md
[doc-hybrid]: https://github.com/dimadatascience/NanoGen/blob/9c233de/docs/research/umi-hybrid-rule.md
[doc-kit]: https://github.com/dimadatascience/NanoGen/blob/9c233de/docs/research/kit-indel.md
[doc-regr]: https://github.com/dimadatascience/NanoGen/blob/9c233de/docs/research/regression-palm14e.md
[doc-negctl]: https://github.com/dimadatascience/NanoGen/blob/abb1808/docs/research/negative-control-palm22e-palm09e.md
[doc-sweep]: https://github.com/dimadatascience/NanoGen/blob/abb1808/docs/research/negative-control-sweep.md
[doc-prereg]: https://github.com/dimadatascience/NanoGen/blob/e6f629f/docs/research/confirmation-preregistration.md
[doc-verdict]: https://github.com/dimadatascience/NanoGen/blob/c637110/docs/research/confirmation-verdict.md
[doc-mat94]: https://github.com/dimadatascience/NanoGen/blob/23bdfd7/docs/research/v3ub-calls/mat94.py
[doc-kmin]: https://github.com/dimadatascience/NanoGen/blob/c43bd7a/docs/research/kmin/kmin114_decision.md

<!-- links: issues -->
[i3]: https://github.com/dimadatascience/NanoGen/issues/3
[i5]: https://github.com/dimadatascience/NanoGen/issues/5
[i6]: https://github.com/dimadatascience/NanoGen/issues/6
[i7]: https://github.com/dimadatascience/NanoGen/issues/7
[i12]: https://github.com/dimadatascience/NanoGen/issues/12
[i17]: https://github.com/dimadatascience/NanoGen/issues/17
[i18]: https://github.com/dimadatascience/NanoGen/issues/18
[i22]: https://github.com/dimadatascience/NanoGen/issues/22
[i24]: https://github.com/dimadatascience/NanoGen/issues/24
[i25]: https://github.com/dimadatascience/NanoGen/issues/25
[i26]: https://github.com/dimadatascience/NanoGen/issues/26
[i27]: https://github.com/dimadatascience/NanoGen/issues/27
[i28]: https://github.com/dimadatascience/NanoGen/issues/28
[i29]: https://github.com/dimadatascience/NanoGen/issues/29
[i30]: https://github.com/dimadatascience/NanoGen/issues/30
[i31]: https://github.com/dimadatascience/NanoGen/issues/31
[i32]: https://github.com/dimadatascience/NanoGen/issues/32
[i33]: https://github.com/dimadatascience/NanoGen/issues/33
[i34]: https://github.com/dimadatascience/NanoGen/issues/34
[i35]: https://github.com/dimadatascience/NanoGen/issues/35
[i36]: https://github.com/dimadatascience/NanoGen/issues/36
[i37]: https://github.com/dimadatascience/NanoGen/issues/37
[i38]: https://github.com/dimadatascience/NanoGen/issues/38
[i39]: https://github.com/dimadatascience/NanoGen/issues/39
[i40]: https://github.com/dimadatascience/NanoGen/issues/40
[i41]: https://github.com/dimadatascience/NanoGen/issues/41
[i60]: https://github.com/dimadatascience/NanoGen/issues/60
[i69]: https://github.com/dimadatascience/NanoGen/issues/69
[i70]: https://github.com/dimadatascience/NanoGen/issues/70
[i75]: https://github.com/dimadatascience/NanoGen/issues/75
[i78]: https://github.com/dimadatascience/NanoGen/issues/78
[i82]: https://github.com/dimadatascience/NanoGen/issues/82
[i85]: https://github.com/dimadatascience/NanoGen/issues/85
[i89]: https://github.com/dimadatascience/NanoGen/issues/89
[i90]: https://github.com/dimadatascience/NanoGen/issues/90
[i91]: https://github.com/dimadatascience/NanoGen/issues/91
[i94]: https://github.com/dimadatascience/NanoGen/issues/94
[i133]: https://github.com/dimadatascience/NanoGen/issues/133
[i138]: https://github.com/dimadatascience/NanoGen/issues/138
[i139]: https://github.com/dimadatascience/NanoGen/issues/139
[i140]: https://github.com/dimadatascience/NanoGen/issues/140
[i141]: https://github.com/dimadatascience/NanoGen/issues/141
[i142]: https://github.com/dimadatascience/NanoGen/issues/142
[i143]: https://github.com/dimadatascience/NanoGen/issues/143
[i144]: https://github.com/dimadatascience/NanoGen/issues/144
[i145]: https://github.com/dimadatascience/NanoGen/issues/145
[i114]: https://github.com/dimadatascience/NanoGen/issues/114
[i114-prereg]: https://github.com/dimadatascience/NanoGen/issues/114#issuecomment-7816432937
[i114-res]: https://github.com/dimadatascience/NanoGen/issues/114#issuecomment-7816536836
