# 04: v3 vs v3-ub: confirmation scoring and per-cell v3-ub calls

v3-ub replaces v3's contamination rate c = x/n with its one-sided 95 % Clopper–Pearson upper bound, where x and n are counted over the negative-control cells at the target:

> P_null_ub = min(1, P_s + Beta⁻¹(0.95; x + 1, n − x))

The decision rule is the same as v3's, with m_min = 1. The source is `docs/versions.md` §10 on `main`.

| Folder | Ticket | What it does | HPC folder |
|---|---|---|---|
| [`q89_score/`](q89_score/) | 89 | Pre-registered scoring of v3 vs v3-ub (prereg `e6f629f`): stage 1 flags and the no-signal list; stage 2 pooled calibration (O/E), the FDR gate and the loss. `common89.py` is the shared library: the `load()` compartment rule, `CLONAL`, `cpu()` | `/beegfs/scratch/ieo6129/scmseq/q89_score/` |
| [`q91_indel/`](q91_indel/) | 91 | Indel arm (position-tolerant matching, prereg §8), scored with the q89 library | `/beegfs/scratch/ieo6129/scmseq/q91_indel/` |
| [`q94_v3ub/`](q94_v3ub/) | 94 | Per-cell v3-ub calls: every row of the v3 `<S>.csv` re-called with `P_null_ub` | `/beegfs/scratch/ieo6129/scmseq/q94_v3ub/out/<S>_v3ub.csv`, `out/checks.json` |

Inputs are `q79_full/runs/v3_<S>/results/<S>/{<S>.csv,<S>_targets.csv}`. `call()` is imported from `genotype-v3` @ `61d8809`, using `GENOTYPING_DIR=/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-v3/bin/long_reads`.

## How to run

```bash
cd /beegfs/scratch/ieo6129/scmseq/q89_score && sbatch --chdir=$PWD code/run89.sbatch stage1 && sbatch --chdir=$PWD code/run89.sbatch stage2
cd ../q91_indel && sbatch --chdir=$PWD code/run91.sbatch score && sbatch --chdir=$PWD code/run91.sbatch diag
cd ../q94_v3ub && sbatch --chdir=$PWD code/run94.sbatch
```

Each job runs on `short`, 1 core, ≤ 16 GB, minutes. Stage 1 was frozen at `155b5cd` before any tumour outcome was read.

## Checks and results

- **q94:**
  - the v3 re-call gives 0 genotype/p differences in all 8 patients;
  - per-target O_T equals the q89 frozen values;
  - `n_neg_mut`/`n_neg_umis` equal the scoring's x_s/n_s at every target.
- **q89:**
  - v3: pooled O/E 1.66 (p 0.0002), so calibration fails;
  - v3-ub: O/E 0.63, so it passes;
  - both pass the FDR gate;
  - v3-ub loses 11.2 % of gated tumour calls;
  - verdict (pre-registered rule 4): neither version is confirmed, and v3 stays provisional.
- **Write-ups:**
  - `docs/research/confirmation-score.md` on `research/89-confirmation-score`;
  - `docs/research/confirmation-verdict.md` @ `c637110` on `research/90-verdict`;
  - `research/91-indel-arm`;
  - `research/94-v3ub-calls`.
