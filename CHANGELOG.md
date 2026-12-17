# Changelog

All notable changes to this project are listed here. Versions follow [Semantic Versioning](https://semver.org).

## [Unreleased]

### Repository
- `LICENSE` holds the MIT text only, so GitHub detects the licence; third-party terms moved to `NOTICE`. Both are copied into the Apptainer image.
- Contributor guide (`CONTRIBUTING.md`), code of conduct, security policy, issue forms (bug report, feature request) and a pull request checklist.
- Dependabot keeps the GitHub Actions in CI up to date.
- README: badges, workflow diagram, citation section.

## [1.0.0] - 2026-12-17

First release.

### Pipeline
- Steps `qc`, `de`, `enrich`, `report`, each with a checkpoint, so later steps can be run again with other options.
- Differential expression with DESeq2 (Wald test, apeglm or ashr shrinkage), edgeR (quasi-likelihood F test) or limma-voom; testing against a fold-change threshold (`--lfc-test`).
- Designs: two groups, paired or blocked samples (`--pair-by`), covariates, several contrasts (`all`, `pairwise` or explicit). Confounded designs are detected before any computation.
- Gene set enrichment: GSEA (fgsea) and over-representation analysis (`--ora`).
- Gene sets: `--genesets hallmark` (bundled MSigDB Hallmark v7.5.1, the default), GMT files of the user, `none`, and MSigDB collections fetched with msigdbr (`--msigdb`, `--species`). KEGG legacy gene sets are refused (KEGG licence).
- Report: Quarto (HTML, Word, PDF through Typst) or a self-contained HTML file, with a methods paragraph and references written from the options used.
- Traceability: `logs/run_manifest.json` (versions, options, MD5 checksums of every input, gene set file and output), `config_used.yaml`, `sessionInfo.txt`; exit codes 0, 1 and 2.
- Plain command-line options; a YAML configuration file is optional.
- MIT licence.

### Environment and deployment
- Conda environment pinned to the validated versions (R 4.4.3, Bioconductor 3.20) and an explicit linux-64 lock file.
- Apptainer/Singularity image built from the lock file, with `validate` and `test` commands.
- SLURM scripts for single jobs, job arrays and validation.
- GitHub Actions: shellcheck, test suite, validation against the reference results, Apptainer image build and validation, image push to GitHub Container Registry (oras://ghcr.io) on version tags.

### Tests
- Test suite (`tests/run_tests.R`), validation against reference results (`tests/validate_install.R`) and a run of every dataset with every method (`tests/run_public_data.R`).
