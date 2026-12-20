# 05: Read-level dump: per-read v1 and v2 grouping (ticket 110)

This stage records one row per alignment record × target reached, with the molecule each read is assigned to under **v1** and under **v2**. The UMI-layer QC (`06-umi-qc`) reads this table.

- **Code:** [`dump_reads.py`](q110/dump_reads.py) and [`check_dump.py`](q110/check_dump.py); the sbatch wrappers are alongside. It is the same code as `docs/research/read-dump/` on `research/110-read-dump` @ `c87894a`.
- **HPC folder:** `/beegfs/scratch/ieo6129/scmseq/q110_readdump/` (`scripts/`, `pylib/`, `logs/`, `out/`).
- **Outputs** (patient data, HPC only):
  - `out/<S>/reads.parquet`;
  - `out/PALM14_E_h1/`: v1 with umi_tools `PYTHONHASHSEED=1`, used for v1's noise;
  - `out/<S>_mock150/`;
  - aggregates in `out/<S>/summary.json` and `out/validation/`.

## Method

The superset is `samtools view -M -L` (targets ± 60 bp), then `samtools split -d CB`. Then, per QC cell:
- **v1:** bedtools intersect → sort → `umi_tools group` (main's arguments) → units (BX, chr, ⌊POS/100⌋·100), MAPQ ≥ 20. The class comes from main's `count_consensus.consensus_on_umi`, imported.
- **v2:** `umi_grouping.group_reads` from `genotype-v3` @ `61d8809`, imported unchanged. The class is `classify_counts` with n_min 3 and f_min 0.6.
- **Allele per record:** a read-level emulation of bam-readcount, validated against real bam-readcount.

## How to run

```bash
cd /beegfs/scratch/ieo6129/scmseq/q110_readdump
sbatch scripts/pylib.sbatch                                   # once: pyarrow 17.0.0 into pylib/
sbatch -p short -c 16 --mem=32G -t 4:00:00 scripts/dump.sbatch <S> 0            # one per patient (0 = all cells); logged jobs used 12-32G
sbatch -p short -c 16 --mem=32G -t 4:00:00 scripts/dump.sbatch PALM14_E 0 0 1   # v1 hash-seed 1 copy -> PALM14_E_h1
sbatch scripts/check.sbatch <S> <NAME>                        # validation only, e.g. <S>_mock150
```

The image is `acox1-scmseq-1.0.img`, run with `--env PYTHONPATH=pylib,LD_LIBRARY_PATH=/mambaforge/lib`. Without `LD_LIBRARY_PATH`, pyarrow binds the host libstdc++ and pandas fails on `GLIBCXX_3.4.29`.

Resources: up to 36 min and 17.5 GB (PALM08E).

## Checks

- Emulated allele entries equal real `bam-readcount -p` output in the mocks: 0 mismatching libraries in all 8 patients.
- v2 re-aggregated equals the q79 v3 WT/MUT/OTH counts in 37,811 / 37,811 covered rows.
- v1 re-aggregated matches q109 run 1 in 72–92 % of rows. That is the same level as two v1 runs against each other, because of the umi_tools hash seed.
