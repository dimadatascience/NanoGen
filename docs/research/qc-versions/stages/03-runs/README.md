# 03: Pipeline runs of each version on the same 8 BAMs

Each version is run on the identical inputs from `01-inputs` (`q79_full/sheets/inputs.tsv`). Each run's outputs, `<S>.csv` (one row per cell × target) and `<S>_targets.csv`, feed the QC stages.

| Folder | Ticket | Version, code | Outputs (HPC) |
|---|---|---|---|
| [`q109_v1/`](q109_v1/) | 109 | **v1** = `main` @ `9fe147a`, `from_bam.nf` (SPLIT_BAM → CONSENSUS → COLLAPSE → GENOTYPING), image `acox1/scmseq:1.0` | `/beegfs/scratch/ieo6129/scmseq/q109_v1canon/runs/main_<S>/results/<S>/<S>.csv`; PALM14E second run `runs/main_PALM14_E_rep2` (run-to-run noise) |
| [`q79_v3/`](q79_v3/) | 79 | **v3** = `genotype-v3` @ `61d8809`, `main.nf -entry LONG_READS`, `--negative_cells <inputs.tsv negatives> --min_mut_umis 1`; also the indel prototype `c77e147` (`--indel_window 12`) | `/beegfs/scratch/ieo6129/scmseq/q79_full/runs/v3_<S>/results/<S>/{<S>.csv,<S>_targets.csv}`; `runs/proto_<S>/` |
| [`q145_v31_modes/`](q145_v31_modes/) | 145 | **v3.1** = `genotype-v3` @ `e657b4f`, `--genotyping_mode relaxed` (= v3) and `strict` (= v3-ub) | `/beegfs/scratch/ieo6129/scmseq/q145_accept/runs/<S>/results_<mode>/`; `out/compare145.json` |
| [`q165_v2_mapq/`](q165_v2_mapq/) | 165 | **v2** = `genotype-v2` @ `9c233de` at MAPQ 20 / 15 / 10 (v2's own `group_reads`, bam-readcount, `count_targets`, `genotyping.py`; batched over cells) | `/beegfs/scratch/ieo6129/scmseq/q165_mapq/out/<S>/{counts_m<m>.csv.gz,<S>_m<m>.csv,<S>_m<m>_targets.csv}`; `out/collect/*.tsv` |
| [`common/probe.config`](common/probe.config) | 65 | Nextflow resource defaults passed to every head (`-c`) | `/beegfs/scratch/ieo6129/scmseq/q65_probe/scripts/probe.config` |

**v2 and v3 share grouping and counts.** v3 only adds the contamination term c to the caller's null. That is why the v2 MAPQ-20 counts equal the q79 v3 counts in all 426,718 cell × target rows (checked by `check165.py`).

**v3-ub has no pipeline run before v3.1.** It is a re-call of v3's counts; see `04-v3-vs-v3ub/q94_v3ub`. In v3.1 it is the `strict` mode.

Code snapshots, each md5-checked against git:
- `/beegfs/scratch/ieo6129/scmseq/q65_probe/code/NanoGen-main` (`9fe147a`);
- `q65_probe/code/NanoGen-v3` (`61d8809`);
- `q75_indel/code/NanoGen-proto` (`c77e147`);
- `q145_accept/code/NanoGen-e657b4f`;
- `q165_mapq/code/NanoGen-v2` (`9c233de`).

## How to run

Each patient's Nextflow head is an sbatch job on `medium`. The head uses the `biomodal` conda env's Java and Nextflow 25.04.4 (`run_head.sh` sets `JAVA_HOME`; see `../../ENV.md`). `polite.config` adds `--nice=1000000` and caps the queued tasks.

```bash
# v1 (ticket 109): 8 heads, about 12 h queue-bound
cd /beegfs/scratch/ieo6129/scmseq/q109_v1canon
bash scripts/launch.sh mock PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1   # 150-cell mocks first
bash scripts/launch.sh full PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1
sbatch scripts/summarize109.sbatch                 # out/{health,totals,targets}.tsv
sbatch scripts/runpair109.sbatch                   # PALM14E run 1 vs run 2 -> out/runpair_PALM14_E.tsv

# v3 + indel prototype (ticket 79)
cd /beegfs/scratch/ieo6129/scmseq/q79_full
bash scripts/launch.sh full PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1
sbatch scripts/collect79.sbatch                    # aggregate + implementation check (check79.py)

# v3.1 relaxed + strict (ticket 145): the strict head follows the relaxed one with -resume (only GENOTYPING re-runs)
cd /beegfs/scratch/ieo6129/scmseq/q145_accept
bash scripts/launch.sh full PALM07_E PALM08_E PALM11_E PALM14_E PALM21_E AML4 AML5 sAML1
sbatch --chdir=$PWD --output=logs/compare145_%j.log scripts/compare145.sbatch

# v2 at MAPQ 20/15/10 (ticket 165): one job per patient, no Nextflow
cd /beegfs/scratch/ieo6129/scmseq/q165_mapq
sbatch -p short -c 16 --mem=28G -t 5:00:00 scripts/mapq165.sbatch <S> 0   # as logged (jobs 10022350-57)
sbatch scripts/collect165.sbatch                   # MAPQ-20 identity check vs q79, then the comparison tables
```

**Resources measured.** The per-patient numbers are in each `envs/full_<S>.env`:
- **v1:** SPLIT ≤ 18.3 GB / 56 min; CONSENSUS ≤ 1.8 GB.
- **v3:** heads 11.5–12.4 h.
- **v2 at MAPQ 20/15/10:** 5–46 min and ≤ 19.8 GB per patient, on 16 cores.

**Gotchas:**
- v1 CONSENSUS and COLLAPSE need a time floor of at least 3 min.
- v1 is not reproducible run to run, because umi_tools hashes UMIs with a random seed (`PYTHONHASHSEED`). The PALM14E run pair measures that noise: 39 call differences.
