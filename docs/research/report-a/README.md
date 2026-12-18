# Report (A) build (ticket 159, map 106)

Builds report (A), the QC report on UMI collapse and genotyping, as decided in
[Report (A): format, section order and how the flags are shown](https://github.com/dimadatascience/NanoGen/issues/149).
Throwaway branch `research/149-report-a`: never merged.

- `build149.py` reads aggregate tables only and writes, into the output folder:
  - `report_A.html`: self-contained, inline SVG, no CDN; it stays on the HPC;
  - `report-a.md`: the aggregate-only summary, copied to `docs/research/report-a.md` on this branch;
  - `inputs.sha256` and `assertions.tsv`.
- `run149.sbatch` runs it on `hpc_new` in the v3 image (pandas, numpy). Base folder, image and
  git SHA are passed with `--export`, so the committed files carry no paths.

## Inputs

An `inputs.tsv` beside the code (HPC only) maps logical keys to paths relative to the working
folder: the q112 and q113 `collect/` tables (alarms, flags, noise floor, call-layer metrics,
C1 transition matrix, D1), PALM14E's U5 table, the q109 PALM14E run pair, the ticket-157
per-target U3 outputs, the ticket-158 survivor table, the target-class key (SHA-256 only), and
frozen copies of `umi-qc.md` @ `20d0f27`, `call-qc.md` @ `550414a`, `docs/versions.md` @ `bf37ccc`
and `confirmation-verdict.md` @ `c637110`.

## Build assertions (exit 1 if any fails)

- Every headline fired/evaluable count, its fired patients, and the flag rule are re-derived from
  the alarm tables. Each must equal the alarm's `flags.tsv` row and its row in the frozen summaries.
- Cross-checks against the tickets the report quotes:
  - the T-key SHA-256;
  - δ_noise;
  - the C2 OR range;
  - the ticket-157 readings and sensitivity values;
  - the survivor denominators (148 / 171 / 1 / 7);
  - the §17 decision table;
  - the PALM14E run-pair count.
- **Privacy:** neither output may contain a gene symbol from the T-key, a `chr` coordinate,
  a run of 10 or more ACGT, or an absolute path.

## Run

```
sbatch --chdir=<q149_report> --mem=2G --time=0:15:00 \
  --export=ALL,Q149_BASE=<working folder>,Q149_IMG=<v3 image>,Q149_SHA=<commit> code/run149.sbatch out/final
```

Measured: < 10 s, well under 2 GB.
