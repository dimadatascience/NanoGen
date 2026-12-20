# 08: Report (A): the HTML QC report and its aggregate summary (tickets 149, 159)

`build149.py` reads the frozen outputs of every stage above and writes three things:
- `report_A.html`: self-contained, with inline SVG plots and a provenance footer;
- `report-a.md`: the aggregate summary, with T ids only;
- `assertions.tsv` and `inputs.sha256`.

Every headline count is re-derived and asserted against the frozen summaries `umi-qc.md` @ `20d0f27`, `call-qc.md` @ `550414a`, `versions.md` and `confirmation-verdict.md`. The build stops if any assertion fails.

- **Code:** [`build149.py`](q149/build149.py), [`run149.sbatch`](q149/run149.sbatch), and [`recall_t1_mapq.py`](q149/recall_t1_mapq.py) (the post-hoc PALM11E T1 re-call at MAPQ 20/15/10). The same code lives on `research/149-report-a`, under `docs/research/report-a/`.
- **Inputs:** [`inputs.tsv`](q149/inputs.tsv) lists, as `key<TAB>path` relative to `/beegfs/scratch/ieo6129/scmseq`, the files the build reads, from q112, q113, q109, q116, q149 (u3_ref, kmin_survivors, t1_mapq) and the frozen markdown. The build hashes each one into `inputs.sha256`.
- **HPC folder:** `/beegfs/scratch/ieo6129/scmseq/q149_report/`, containing `code/`, `inputs.tsv`, `frozen/`, `out/`, `logs/`, `u3_ref/`, `kmin_survivors/` and `t1_mapq/`.
- **Report:** `/beegfs/scratch/ieo6129/scmseq/q149_report/out/report_A.html`.

## How to run

```bash
cd /beegfs/scratch/ieo6129/scmseq/q149_report
# (post hoc, only to refresh t1_mapq/t1_mapq.tsv; needs ticket 165's counts)
sbatch -p short -c 1 --mem=16G -t 0:30:00 --nice=1000000 -J t1mapq -o t1_mapq/t1mapq_%j.log \
  --wrap "singularity exec -B /beegfs -B /hpcnfs <nanogen .img> python t1_mapq/recall_t1_mapq.py t1_mapq/t1_mapq.tsv"
# the report: build twice and compare, so the output is shown to be deterministic
export Q149_BASE=/beegfs/scratch/ieo6129/scmseq
export Q149_IMG=/hpcnfs/scratch/DIMA/zhan/scratch/nanogen_img_check/nxf_cache/ghcr.io-dimadatascience-nanogen@sha256-764368d67cdc01c3e40a83157154b97096b7b6ffb2ec740c4c8a4a408720f9ed.img
export Q149_SHA=<git short sha of build149.py>
sbatch --chdir=$PWD --mem=2G --time=0:15:00 --export=ALL code/run149.sbatch out
sbatch --chdir=$PWD --mem=2G --time=0:15:00 --export=ALL code/run149.sbatch out_rebuild
cmp out/report_A.html out_rebuild/report_A.html && cmp out/report-a.md out_rebuild/report-a.md
```

`run149.sbatch` runs `python3 -B -I code/build149.py --base $Q149_BASE --inputs inputs.tsv --out <dir> --build-sha $Q149_SHA` in the nanogen image, on `short` with 1 core, in about 6 s.

**Expected result:** the log line `assertions: 133/133 hold`. Build `b34161c` gives `report_A.html` with sha256 `197cf0d08393db5e…`, identical between the two builds.

`recall_t1_mapq.py` asserts that its MAPQ-20 row reproduces the report's PALM11E T1 calls, for v3 (938 / 2,412 / 1,314) and for v3-ub (931 / 2,412 / 1,321).
