# Running the tests locally

The tests live on the `genotype-v*` branches (`tests/`, `pytest.ini`, `nf-test.config`); `main` has none yet. `.github/workflows/ci.yml` is the source of truth: these are its two jobs, run by hand. Both need Docker running (on macOS: `open -a Docker`).

## Unit job: fixture drift check and pytest, in the pinned image

From the repo root:

```bash
image=$(sed -n "s/^ *container *= *'\(.*\)'.*/\1/p" nextflow.config)
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" -w /work "$image" python tests/fixtures/make_fixtures.py --check
docker run --rm -u "$(id -u):$(id -g)" -v "$PWD:/work" -w /work "$image" pytest -p no:cacheprovider
```

Run one file with `pytest -p no:cacheprovider tests/unit/test_genotyping.py`. The image has bam-readcount, so nothing is skipped; a host Python without it skips the bam-readcount tests.

## nf-test job

```bash
NXF_VER=25.04.4 nf-test test --profile docker --ci
```

- `NXF_VER` must be the version `ci.yml` pins: `tests/nextflow.config` refuses any other Nextflow.
- nf-test 0.9.2 (`NFT_VER` in `ci.yml`). Without `nf-test` on PATH, run its jar: `java -jar ~/.nf-test/nf-test.jar test …`.
- `--ci` fails on a missing snapshot. To create or update one, drop `--ci` (or add `--update-snapshot`) for that test file, then review the `.snap` diff.

**Known local-only failure (#150):** `tests/main.nf.test` "a retired parameter warns and the run continues" fails on local runs, even on an untouched branch, and passes in CI. Any other local failure: compare against the base commit before treating it as a regression.
