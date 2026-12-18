# UMI-layer QC (ticket #112, map #106)

Throwaway branch, never merged. Code only; inputs and outputs are patient data and stay on the HPC
(`q112_umiqc/`, README section "ticket 112"). Aggregate summary: [`../umi-qc.md`](../umi-qc.md).

Definitions: the frozen [QC catalogue](https://github.com/dimadatascience/NanoGen/blob/f10195c718603dee0dfb5a403933ac0650201549/docs/research/qc-catalogue.md)
§1–§2, plus C6 of §3 (handed over by #113), amended at `70a71bd` (target-class key, SHA-256 checked at run time).
Input: the read-level dump of #110 (`q110_readdump/out/<S>/reads.parquet`, `PALM14_E_h1` for the v1 noise floor).

## Files

| File | What it does |
|---|---|
| `probe112.py`, `probe112.sbatch` | Size probe of the dump (representatives per cell × target); installs `rapidfuzz` beside pyarrow |
| `sr_export.py`, `sr_export.sbatch` | Short-read UMIs per QC cell × target from `molecule_info.h5` (5 PALM patients; decoding as #108's `anchor.py`) |
| `umiqc112.py`, `run112.sbatch` | All UMI-layer metrics + C6 for one patient, with paired cell-bootstrap CIs; `--noise` adds the v1 seed-pair differences |
| `collect112.py`, `collect112.sbatch` | δ_noise, evaluability, alarms, U6 headline switch, flag rule |

## Run

```
sbatch -c 8 --mem=22G -t 6:00:00 run112.sbatch out/full PALM08_E 1000
sbatch -c 4 --mem=16G -t 3:00:00 run112.sbatch out/full PALM14_E 1000 --noise PALM14_E_h1
...                                                   (one job per patient)
sbatch collect112.sbatch out/full
```

## Self-checks (asserted at run time)

- v2 class re-derived from the per-read tolerant counts (SNV `-b 20`, indel `-b 0`) equals the dump's `v2_class` in every cluster.
- `cluster_fast` (the v2 hybrid merge given a precomputed LD matrix, used in the U6 null) equals
  `umi_grouping.cluster_umis` on 1 500 random observed bundles.
- C6: main's `consensus_on_umi` re-run on each unit's `-b 20` entries equals the dump's `v1_class` (reported).

## Implementation choices where the catalogue is silent

- **Compartments.** QC cells in tumour, negative-control and ambiguous; the bootstrap resamples cells within each.
  UMI metrics pool the three compartments, except U3's reference arm and C6 (negative-control cells).
- **Fixed weights.** Each target's v1 covered pairs (cell × target with ≥ 1 v1 unit labelled WT or MUT), as #113.
- **Representatives.** v1: the BX of every unit, units below `min_reads` included (kept and flagged, §1). v2: the seed UB.
- **U1 null.** Donor representatives are pooled over all other cells at the target. Row 0 = mean of 200 draws; each
  resample redraws once, with donors weighted by the resample and the focal cell's copies excluded; one draw per
  distinct focal cell, weighted by its bootstrap count. The full LD distribution of the null (display only) uses 10 draws.
- **U2 matching.** Each distinct raw UB of a cluster is matched to the short-read UMIs of the same cell × target within
  Hamming 1 (#108's tolerance), keeping UBs within 1 of exactly one short-read UMI ("unique matches"). Exact matching
  would make v2 over-split 0 by construction. Over-merge arm on targets whose median short-read UMIs per cell (cells
  with ≥ 1) is ≥ 2, recomputed from the export. Allowance read counts = long-read reads of the matched UBs in the v2 bundle.
- **U3.** Usable reads = tolerant allele and base quality ≥ 20; strict counts use the strict allele of those reads.
  Test cells: ≥ 2 REF and ≥ 2 ALT usable primary reads (strict). Reference: same patient, variant class and version.
  Size bins: exact sizes 3–20, > 20 pooled; a size with < 20 reference clusters is merged into the next larger one.
  The reference is reweighted per target to that target's test size distribution, then targets are fixed-weighted.
- **U6 null.** Draws whole v2 clusters (molecules, with member raw UBs and read counts) from other cells, as many as the
  focal cell × target has; re-clusters with v2's rule only where an LD ≤ 2 edge joins two drawn molecules; the chance
  numerator counts resulting clusters that join ≥ 2 molecules and have diameter > 4. Observed diameters count every
  v2 cluster, so within-molecule error chains count on the observed side only.
- **U5** (PALM14E, exploratory). v2 re-clustered on thinned reads; v1 counts units keeping ≥ 1 / ≥ 2 records (umi_tools not re-run).
- **C6.** Denominator: v2 clusters with ≥ n_min usable reads; v1 units with ≥ `min_reads` records and ≥ 1 entry at
  base quality ≥ 20. Strict v1 = main's `consensus_on_umi` with the substring ALT match replaced by `entry == alt`.
- **δ_noise (v1).** Every v1 quantity with an alarm (U2 over-merge, U3, U8, C6) is recomputed on the PALM14E seed-1
  dump on the same resamples; δ_noise = the largest absolute end of the 95 % CI of the paired difference. PALM14E has
  no myeloid-restricted target, so C6 takes its all-target negative-control value and U3 its test-arm value.
