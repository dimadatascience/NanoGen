---
status: accepted
---

# Genotyping modes: relaxed (v3, provisional, default) and strict (v3-ub, opt-in), decided post-hoc

> **Post-hoc.** This decision was made *after* the confirmation scores were seen. It is **not** an outcome of the pre-registered decision rule, and it does not change that rule's verdict: neither contender is confirmed, and v3 stays the provisional setting.

The genotyping step gets a mode switch, `--genotyping_mode`. **Relaxed** (default) keeps genotype-v3's point-estimate null, P_null = min(1, P_s + c_s), as the provisional setting. **Strict** (opt-in) uses the upper-bound null of v3-ub, P_null = min(1, P_s + c_ub), with c_ub the one-sided 95 % Clopper–Pearson bound. The pre-registration asked for one forward setting, and no single rule met it. The two scored rules give different, separately documented guarantees. The project wants both a stringent mode and one that genotypes more cells. So each rule is offered as a mode, with its guarantee and its cost stated as scored. Terms are as in [`CONTEXT.md`](../../CONTEXT.md). The spec is [#138](https://github.com/dimadatascience/NanoGen/issues/138).

## Context

- **The pre-registered verdict is rule 4.** v3 fails the pooled calibration test (O/E 1.66, p 0.0002) and passes the precision gate (max FDR 0.17). v3-ub passes both (O/E 0.63; max FDR 0.09), but it loses 11.2 % of gated tumour calls against a 5 % cap. So neither is confirmed as the single forward setting ([confirmation verdict](https://github.com/dimadatascience/NanoGen/blob/8c16b5a8cd7368916ba698554cea4e4c04b838f0/docs/research/confirmation-verdict.md) §1, [#90](https://github.com/dimadatascience/NanoGen/issues/90)).
- **The two-mode reading is the verdict's §5,** which the verdict itself labels a post-hoc interpretation, separate from §1–§3.
- **v3-ub was chosen in-sample,** on PALM09E T3. Its calibration pass is out of sample; its precision and loss were measured in-sample.
- **Precision scope, both modes:** 8 gated loci in 4 patients, plus the §9 supplementary arm of 2 loci in 1 patient ([#133](https://github.com/dimadatascience/NanoGen/issues/133)). Targets removed by the outlier flag (20 of 57 pool targets) have no guarantee in either mode.

## Decisions

- **Relaxed is the default.** It keeps the current behaviour and its MUT calls. It keeps the cells and targets that strict mode drops. It stays labelled *provisional* wherever it is described.
- **No selection rule.** The docs state what each mode guarantees and costs. Choosing a mode is the user's decision, not an outcome of the verdict. The pipeline has no rule for choosing a mode, no per-target choice of mode, and no run that emits both modes' calls. Any rule between the two at thin nulls (a floor or shrinkage on c, or strict only at thin nulls) would be chosen on these data. It needs a fresh effort on fresh samples.
- **The confidence level is fixed at 0.95.** It is a named constant, not a parameter, so strict mode stays the rule that was scored.
- **Strict mode refuses to run without negative-control cells.** Without them c_ub = 1 at every target, and every target would be uninformative.

## Deviation from the scored rules: uninformative targets

In both modes, a target whose P_null reaches 1 is an **uninformative target**. Every cell there is an NA call, including a cell with no MUT UMI and two or more WT UMIs. The scored rules called such cells WT, which reads as "mutation absent" at a target that could not detect it. This is the **one intended deviation** from what was scored:
- MUT calls don't change, so the stated guarantees and costs still hold.
- WT and NA counts do change: every WT call at an uninformative target becomes NA. For scale, `docs/versions.md` §10 reports that WT calls change by at most +25 from v3 to v3-ub.

## Left out

These are not part of this decision ([#138](https://github.com/dimadatascience/NanoGen/issues/138), Out of Scope):
- **The k_min package** (`docs/versions.md` §17) is left to a follow-on spec (v4). That covers a WT UMI threshold, the het-exclusion test and a target-level guard at P_null ≥ a_ref. Its guard would turn gated loci NA, so the guarantees and costs stated here would no longer describe the shipped code.
- **Position-tolerant indel matching** ([#91](https://github.com/dimadatascience/NanoGen/issues/91)) is not taken up. It fails the pre-registered pooled calibration criterion (O/E 1.66, p < 0.0001). It does real harm at two indel targets outside the gain set. Almost all of its gain comes from one target.

## Consequences

- **The release label is genotype-v3.1.** "v3" and "v3-ub" stay the names of the two measured rules.
- **Every output records its mode,** and the per-target table always carries both c_s and c_ub.
- **The guarantees are those of the scored rules on the scored census.** Neither mode is a confirmed setting. Both modes share the limits in the verdict's §3. Per-target calibration is not confirmable on this census. The blind spot, verbatim: "On this census, neither the pooled test nor the site screen can rule out a single-site miss the size of PALM09E T3's (O/E ≈ 1.7). A pooled pass therefore means 'no average miss ≥ 1.5× and no gross site miss on well-covered targets', **not** 'no T3-like site misses'."
