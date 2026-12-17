# Read-level dump (ticket #110, map #106)

Throwaway branch, never merged. Code only; the dump itself is patient data and lives on the HPC
(`q110_readdump/out/<S>/reads.parquet`, README section "ticket 110").

One Parquet dataset per patient of the 8 confirmation-pool patients, built from the canonical BAMs
(`q79_full/sheets/inputs.tsv`). **One row per alignment record × target reached**: the record's
reference span (deletions in, introns out) overlaps the target's v2 bundle interval (the site for an
SNV, the site ±1 bp for an indel), with no flag or MAPQ filter. Fields follow the frozen
[QC catalogue](https://github.com/dimadatascience/NanoGen/blob/f10195c718603dee0dfb5a403933ac0650201549/docs/research/qc-catalogue.md) §5.

## How each version is reproduced

- **v1 (`main` @ `9fe147a`):** per cell, the real `bedtools intersect -u` → `samtools sort` →
  `umi_tools group` (adjacency, edit distance 1, `--paired`, UB tag), as in `make_consensus.sh`.
  A unit is (BX, chr, ⌊POS / 100⌋ × 100) over records with MAPQ ≥ 20 and a BX. Units with fewer than
  `min_reads` = 2 records are **kept and flagged**. The unit class at a target is main's own
  `consensus_on_umi` (imported) on the unit's `-b 20` entries.
- **v2 (`genotype-v3` @ `61d8809`):** `umi_grouping.group_reads` imported and run unchanged.
  The cluster class is `classify_counts(allele_counts(...))` (n_min 3, f_min 0.6) on entries at
  `-b 20` (SNV) or `-b 0` (indel).
- **Site entries** are a per-record emulation of the bam-readcount site line (the `kit_indel.read_info`
  logic). `--check-brc` compares it with the real bam-readcount `-p` on sample cells.

## Columns

| Column | Meaning |
|---|---|
| `sample`, `cell`, `compartment` | patient; cell barcode (HPC only); `tumour` / `negative-control` / `ambiguous` / `other` (the `common89.load` rule: negative list first, then Leukemic, then Ambiguous) |
| `T`, `target_class`, `variant_class` | T# in BED order; from the target-class key (#116) |
| `qname_hash`, `flag`, `kind`, `mapq` | blake2b-64 of the read name; SAM flag; `prim` / `supp` / `sec`; MAPQ |
| `strand`, `ref_start`, `ref_end`, `end3` | 1-based start / end of the alignment; `end3` = `ref_end` on `+`, `ref_start` on `−` |
| `ub`, `bx` | raw UB (12-mer); umi_tools-corrected BX (v1), null if the record never reached umi_tools |
| `v1_input` | the record is in v1's bedtools-filtered input |
| `entry_raw` | bam-readcount entries this record adds at the site, comma-joined (`A`; `C,+TCTG` for an insertion on its anchor; `-TTA` for a deletion starting at the site); empty if none |
| `bq_site` | base quality at the site, or at the anchor base before a deletion (−1 if none) |
| `in_pileup` | the record is in the pileup at the site (aligned base or deletion) |
| `allele_tol`, `allele_strict` | per-record REF / ALT / OTH / null; the v3 tolerant rule (`indel_matches`) and the strict rule (`entry == alt`) |
| `usable` | one definition for both versions: an allele under the tolerant rule and `bq_site` ≥ 20 |
| `v1_in`, `v1_unit`, `v1_win`, `v1_unit_n` | in a v1 unit; unit ID (per cell); window start; unit records (main's `wc -l`) |
| `v1_below_min`, `v1_class` | `v1_unit_n` < 2; `WT` / `MUT` / `MIS` / `unlabelled` / `below_min_reads` / `absent` (no unit record in the site pileup) |
| `v2_in`, `v2_cluster`, `v2_seed_ub`, `v2_cluster_reads` | in a v2 bundle; cluster ID (restarts per cell × target); seed UB; reads in the cluster |
| `v2_class`, `v2_mixed` | `WT` / `MUT` / `OTH` / `discarded` / `sub-n_min` / `absent`; discarded with both REF and ALT reads |

The v1 allele is not stored per record. Recompute it per unit from `entry_raw` with `bq_site` ≥ 20
(catalogue §5).

## Files

- `dump_reads.py`: the dump, one patient per call (`--max-cells` for a mock, `--check-brc K`,
  `--hashseed` for umi_tools' `PYTHONHASHSEED`).
- `check_dump.py`: re-aggregates the dump and compares it with the real runs (q79 v3, q109 main).
- `compare_seeds.py`: two dumps differing only in the umi_tools hash seed.
- `dump.sbatch`, `check.sbatch`: Slurm wrappers (main's image `acox1/scmseq:1.0` plus a side-loaded `pyarrow` 17).
