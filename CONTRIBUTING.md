# Contributing

Bug reports, method suggestions and pull requests are welcome. Please read this page first; it keeps the pipeline reproducible and its results traceable.

## Reporting problems

Open an [issue](https://github.com/bbalog87/rnaseq-pipeline/issues/new/choose) with the bug report form. The most useful information is the command (or `logs/config_used.yaml`), the error message, the end of `logs/pipeline.log` and the output of `Rscript rnaseq_pipeline.R --check`. Never attach confidential or patient data; a small simulated count table that shows the problem is enough.

## Development setup

```bash
git clone https://github.com/bbalog87/rnaseq-pipeline.git && cd rnaseq-pipeline
make env                    # conda environment from the lock file (linux-64)
conda activate rnaseq-pipeline
make check                  # R packages and Quarto
make help                   # all targets
```

On macOS, or with your own R installation, use `mamba env create -f container/environment.yml` instead of `make env`.

## Code layout

| File | Content |
|---|---|
| `rnaseq_pipeline.R` | Entry point: reads options, runs the steps |
| `R/options.R` | Command-line options, configuration files, option checks |
| `R/step_qc.R`, `R/step_de.R`, `R/step_enrich.R`, `R/step_report.R` | One file per step; each step writes its checkpoint |
| `R/plots.R` | Figures |
| `R/utils.R` | Logging, error messages, run manifest |

Conventions:

- A new option goes into `R/options.R`, `config/template.yaml` and the option table of `docs/MANUAL.md` (section 12), with a test in `tests/run_tests.R`.
- An input problem stops the run with exit code 1 and a sentence that says what is wrong and how to fix it. Unexpected errors exit with code 2.
- Every new output file is listed in the run manifest (`logs/run_manifest.json`) with its checksum.
- A new method or statistical choice is described in the methods paragraph of the report, with its reference.
- Shell scripts pass `shellcheck`.

## Before opening a pull request

```bash
make lint                   # shellcheck
make test                   # test suite, about 10 minutes
make validate               # reference analyses, must end with OVERALL: PASS
```

If a change alters the reference results on purpose, explain the difference in the pull request and update the reference values in `tests/validate_install.R` in the same pull request. GitHub Actions runs the same checks, and builds and validates the Apptainer image.

Add a line to `CHANGELOG.md` under `[Unreleased]`.

## Releases

Versions follow [Semantic Versioning](https://semver.org). For a release:

1. Update `VERSION`, `CITATION.cff` (`version`, `date-released`) and `CHANGELOG.md`, and the image tag in `README.md`, `docs/MANUAL.md` and `container/apptainer.def`.
2. Run `make test` and `make validate`; record the validation in `docs/MANUAL.md` (section 13).
3. Tag `vX.Y.Z` on `main` and push the tag. CI then publishes the Apptainer image to `oras://ghcr.io/bbalog87/rnaseq-pipeline:X.Y.Z`.
4. Create the GitHub release from the tag, with the `CHANGELOG.md` entry as release notes.

## Licence

By contributing you agree that your contribution is released under the MIT licence of the project.
