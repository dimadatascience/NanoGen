# Environment

Everything runs on `hpc_new` as sbatch jobs, through Singularity images; nothing runs on the login node. Versions were recorded on 2026-12-20 by an sbatch job; the log is at `/beegfs/scratch/ieo6129/scmseq/q149_report/qcv_env_10055187.log`.

## Images

| Image | sha256 of the .img file | Used by | Contents (recorded) |
|---|---|---|---|
| **nanogen**, `ghcr.io/dimadatascience/nanogen@sha256:764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed`; file: `/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img` | `df6407e31d6249e4…` | v2, v3, v3.1 pipeline runs; q89, q91, q94, q95, q113, q114, q116, q145, q149, q157, q158, q165 | Python 3.10.14, numpy 2.0.1, pandas 2.2.2, scipy 1.14.0, pysam 0.22.1, samtools 1.20, minimap2 2.28 |
| **acox1/scmseq:1.0**; file: `/hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img` | `4d32770be6694f5b…` | v1 pipeline (`main`), q108 `lr_dump.py`, q110, q112 | Python 3.10.14, numpy 2.0.1, pandas 2.2.2, pysam 0.22.1, UMI-tools 1.1.5, samtools 1.20, bedtools 2.31.1, bam-readcount 1.0.1 |
| **scanpy 1.7.2** (galaxy depot); file: `/hpcnfs/data/DIMA/singularity_cache/depot.galaxyproject.org-singularity-scanpy-1.7.2--pyhdfd78af_0.img` | `253958e7e5dd62d2…` | q108 `anchor.py`, q112 `sr_export.py` (reads `molecule_info.h5`) | scanpy 1.7.2, h5py 3.1.0, numpy 1.20.2, pandas 1.2.3 |
| **satijalab/seurat 4.1.0**; file: `/hpcnfs/data/DIMA/singularity_cache/satijalab-seurat-4.1.0.img` | `16b805da17bc4583…` | q84 `annot84.R` (tumour/ambiguous labels) | R 4.1.0, Seurat 4.1.0 |

## Side-loaded Python libraries (not in any image)

- **pyarrow 17.0.0:** `/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib`, installed by `stages/05-read-dump/q110/pylib.sbatch`.
- **rapidfuzz 3.14.5:** `/beegfs/scratch/ieo6129/scmseq/q112_umiqc/pylib` (`pip --target`).

Use them in the acox1 image as:

```bash
singularity exec -B /hpcnfs,/beegfs \
  --env PYTHONPATH=/beegfs/scratch/ieo6129/scmseq/q112_umiqc/pylib:/beegfs/scratch/ieo6129/scmseq/q110_readdump/pylib,LD_LIBRARY_PATH=/mambaforge/lib \
  /hpcnfs/data/DIMA/singularity_cache/acox1-scmseq-1.0.img python ...
```

Two things are required:
- **`-B /beegfs`**, or the pylib directories are not visible.
- **`LD_LIBRARY_PATH=/mambaforge/lib`**, or pyarrow binds the host libstdc++ and pandas fails on `GLIBCXX_3.4.29`.

## Nextflow (pipeline runs only)

- **Nextflow:** 25.04.4 (build 5950), from the `biomodal` conda env.
- **Head settings:** each `run_head.sh` exports:
  - `JAVA_HOME=/hpcnfs/data/PGP/zhan/miniconda3/envs/biomodal`
  - `NXF_OPTS="-Xms1g -Xmx6g"`
  - `NXF_SINGULARITY_CACHEDIR=...nanogen_img_check/nxf_cache` (or `/hpcnfs/data/DIMA/singularity_cache` for v1)
- **Container runtime:** singularity-ce 4.2.2.
- **Profile and configs:** `-profile singularity -c q65_probe/scripts/probe.config -c <stage>/scripts/polite.config`.
- **`polite.config`:** sets `--nice=1000000` and caps queued tasks per head (`Q109_QSIZE` / `Q145_QSIZE`), so other users' jobs go first.

## Pipeline code (git)

| Version | Commit | HPC snapshot (md5-checked against git) |
|---|---|---|
| v1 | `main` @ `9fe147a` | `/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-main` |
| v2 | `genotype-v2` @ `9c233de` | `/beegfs/scratch/ieo6129/scmseq/q165_mapq/code/NanoGen-v2` |
| v3 | `genotype-v3` @ `61d8809` | `/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-v3` |
| indel prototype | `c77e147` | `/beegfs/scratch/ieo6129/scmseq/q75_indel/code/NanoGen-proto` |
| v3.1 (relaxed = v3, strict = v3-ub) | `genotype-v3` @ `e657b4f` | `/beegfs/scratch/ieo6129/scmseq/q145_accept/code/NanoGen-e657b4f` |
| BAM regeneration driver | `prototype/known-bc-list` @ `aa30310` + `regen.nf` | `/beegfs/scratch/ieo6129/scmseq/q85_regen/code/NanoGen-proto` |

Python scripts that import pipeline functions (`call`, `call_targets`, `group_reads`) do so from these snapshots, via `GENOTYPING_DIR` or `sys.path`. They never use a re-implementation.
