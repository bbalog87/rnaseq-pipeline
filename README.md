# rnaseq-pipeline

[![CI](https://github.com/bbalog87/rnaseq-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/bbalog87/rnaseq-pipeline/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/bbalog87/rnaseq-pipeline?label=release)](https://github.com/bbalog87/rnaseq-pipeline/releases/latest)
[![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)
[![R 4.4](https://img.shields.io/badge/R-4.4-276DC3.svg?logo=r&logoColor=white)](container/environment.yml)
[![Bioconductor 3.20](https://img.shields.io/badge/Bioconductor-3.20-1a81c2.svg)](https://bioconductor.org/news/bioc_3_20_release/)
[![Apptainer image](https://img.shields.io/badge/Apptainer-ghcr.io-2b6cb0.svg)](https://github.com/bbalog87/rnaseq-pipeline/pkgs/container/rnaseq-pipeline)
[![Cite](https://img.shields.io/badge/cite-CITATION.cff-555.svg)](CITATION.cff)

**Raw RNA-Seq count table to differential expression, gene set enrichment and a report, in one reproducible command.**

An R command-line pipeline for bulk RNA-Seq count data: input checks, filtering and quality control, differential expression with DESeq2, edgeR or limma-voom, GSEA and over-representation analysis, and an HTML/Word/PDF report with a methods paragraph written from the options used. Every run records its software versions, options and the MD5 checksum of every input and output.

For research use only. Not validated for clinical or diagnostic use.

## Workflow

```mermaid
flowchart LR
    IN["Count table<br/>sample sheet<br/>(annotation)"] --> QC
    QC["<b>qc</b><br/>input checks, design check<br/>filtering, TMM, QC figures"] --> DE
    DE["<b>de</b><br/>DESeq2 | edgeR | limma-voom<br/>MA, volcano, heatmap"] --> EN
    EN["<b>enrich</b><br/>GSEA (fgsea), ORA<br/>Hallmark, GMT, MSigDB"] --> RP
    RP["<b>report</b><br/>HTML, Word, PDF<br/>methods and references"]
    QC & DE & EN & RP -.-> LOG[("run_manifest.json<br/>versions, options<br/>MD5 checksums")]
```

Each step saves a checkpoint, so a later step can be run again with other options (`--steps enrich,report`) without repeating the earlier ones.

---

## Features

- **Three methods** behind one interface: DESeq2 (Wald test, apeglm/ashr shrinkage), edgeR (quasi-likelihood F test), limma-voom (with optional sample quality weights); testing against a fold-change threshold (`--lfc-test`).
- **Designs**: two groups, paired or blocked samples, covariates, several contrasts (`all`, `pairwise` or explicit). Confounded designs stop the run before any computation, with an explanation.
- **Gene set enrichment**: GSEA (fgsea) and ORA with the bundled MSigDB Hallmark sets (offline), your own GMT files, or any MSigDB collection through msigdbr.
- **Plain command-line options**; a YAML configuration file is optional.
- **Checkpoints**: run `qc`, `de`, `enrich` and `report` together or one at a time.
- **Traceability**: `run_manifest.json` (versions, options, MD5 checksums), `config_used.yaml` to repeat a run, exit codes 0/1/2.
- **Runs anywhere**: Linux, macOS, WSL, Apptainer/Singularity and SLURM, from one pinned environment.

## Quick start

```bash
git clone https://github.com/bbalog87/rnaseq-pipeline.git && cd rnaseq-pipeline
mamba env create -f container/environment.yml
conda activate rnaseq-pipeline
Rscript rnaseq_pipeline.R --check
```

Run the paired tumour vs normal example on the bundled test data (from the repository folder):

```bash
Rscript rnaseq_pipeline.R \
  --counts test_data/GSE87340_LUAD_paired_counts.tsv.gz \
  --samples test_data/GSE87340_LUAD_paired_samples.csv \
  --group tissue --reference Normal --test Tumor --pair-by patient \
  --ora --threads 4 --outdir results_paired
```

Open `results_paired/report.html`. `Rscript rnaseq_pipeline.R --help` lists every option.

### Apptainer / Singularity

```bash
sudo apptainer build rnaseq-pipeline.sif container/apptainer.def      # from the repository folder
apptainer run rnaseq-pipeline.sif --check
cd /path/to/my_project && apptainer run /path/to/rnaseq-pipeline.sif \
  --counts counts.tsv.gz --samples samples.csv --group condition --reference Control --test Treated --outdir results
```

Tagged releases are also published to the GitHub Container Registry: `apptainer pull rnaseq-pipeline.sif oras://ghcr.io/bbalog87/rnaseq-pipeline:1.0.0`.

### SLURM

```bash
SIF=$PWD/rnaseq-pipeline.sif sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh --config my_project.yaml --outdir results
```

## Inputs

| Input | Option | Format |
|---|---|---|
| Count table | `--counts` | Genes x samples, raw integer counts; tsv/csv, optionally gzipped; featureCounts and HTSeq-count output work directly |
| Sample sheet | `--samples` | One row per sample; `sample_id` column (or `--sample-column`) matching the count table |
| Gene annotation | `--annotation` | Optional: gene ID to symbol, when the count table has Ensembl IDs |
| Gene sets | `--genesets`, `--msigdb` | See below |

## Gene sets

| Option | Gene sets | Internet |
|---|---|---|
| `--genesets hallmark` (default) | MSigDB Hallmark v7.5.1, human symbols, bundled in `genesets/` | No |
| `--genesets my_sets.gmt,other.gmt` | Your GMT files; combine with `hallmark,my_sets.gmt` | No |
| `--msigdb C2:CP:REACTOME,C5:GO:BP` | Any MSigDB collection, fetched with msigdbr; `--species "Mus musculus"` for mouse | First use only |
| `--genesets none` | No enrichment | |

Fetched collections are saved with the results and their checksums recorded. KEGG legacy gene sets are not bundled or fetched (KEGG licence). Details and attribution: [`genesets/README.md`](genesets/README.md).

## Outputs

```
results/
  report.html | .docx | .pdf          report with QC, results, enrichment, methods and references
  qc/                                 QC figures and tables, sample selection log
  contrasts/<A>_vs_<B>/               de_results.csv, gsea_*.csv, ora_*.csv, MA, volcano, heatmap, GSEA figures
  summary/                            de_summary.csv, normalised expression, all-contrast GSEA/ORA tables
  logs/                               pipeline.log, run_manifest.json, config_used.yaml, sessionInfo.txt
```

## Testing and validation

| Command | What it does | Time (2 cores) |
|---|---|---|
| `Rscript rnaseq_pipeline.R --check` | R packages and Quarto | seconds |
| `Rscript tests/run_tests.R` | Test suite: options, input errors, designs, all methods, enrichment, gene set sources, manifest, checkpoints, reproducibility | about 10 min |
| `Rscript tests/validate_install.R` | The three reference analyses, compared with the reference results (PASS within 5%) | about 5 min |
| `Rscript tests/run_public_data.R` | Every test dataset with every method (9 runs) and method agreement | about 13 min |

GitHub Actions runs the test suite and the validation in the pinned environment, then builds the Apptainer image and runs the validation inside it ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)). Validation results: [`docs/MANUAL.md`](docs/MANUAL.md#13-testing).

## Repository layout

```
rnaseq_pipeline.R      entry point
R/                     pipeline code (options, QC, DE, enrichment, report, utilities)
config/                example configurations and a template with every option
genesets/              bundled MSigDB Hallmark gene sets
test_data/             public test data (GEO GSE87340, GSE81089) and a derived QC example
tests/                 test suite, validation, all-methods run
container/             pinned conda environment, lock file, Apptainer recipe
hpc/                   SLURM scripts (single job, job array, validation)
docs/MANUAL.md         full manual: options, designs, methods, outputs, troubleshooting, references
.github/               CI workflow, issue forms, pull request checklist, Dependabot
```

## Documentation

The [manual](docs/MANUAL.md) covers installation, inputs, designs and contrasts, methods, configuration files, outputs, traceability, HPC and containers, every option, testing and troubleshooting.

## Contributing

Bug reports and suggestions are welcome through the [issue forms](https://github.com/bbalog87/rnaseq-pipeline/issues/new/choose). Before a pull request, see [`CONTRIBUTING.md`](CONTRIBUTING.md) for the development setup, conventions and checks. Security problems: [`SECURITY.md`](SECURITY.md).

## Licence and citation

MIT licence; see [`LICENSE`](LICENSE). Third-party content keeps its own terms ([`NOTICE`](NOTICE)): the bundled MSigDB gene sets are CC BY 4.0, and the test data come from public GEO series (see their READMEs).

If you use the pipeline in a publication, cite the methods it ran (the report's methods paragraph lists them with references) and the software itself. GitHub shows a "Cite this repository" button built from [`CITATION.cff`](CITATION.cff):

```bibtex
@software{nguinkal_rnaseq_pipeline_2026,
  author  = {Nguinkal, Julien Alban},
  title   = {rnaseq-pipeline: raw RNA-Seq counts to differential expression, gene set enrichment and a report},
  version = {1.0.0},
  year    = {2026},
  url     = {https://github.com/bbalog87/rnaseq-pipeline},
  license = {MIT}
}
```

Author: Julien Alban Nguinkal ([@bbalog87](https://github.com/bbalog87)).
