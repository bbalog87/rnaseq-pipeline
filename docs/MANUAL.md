# rnaseq_pipeline

**From a raw RNA-Seq count table to differential expression, gene set enrichment and a report, as a reproducible command-line pipeline.**

Version 1.0.0. Julien Alban Nguinkal, 2026. MIT licence.
For research use only. Not validated for clinical or diagnostic use.

---

## Contents

1. [What it does](#1-what-it-does)
2. [Installation](#2-installation)
3. [Quick start](#3-quick-start)
4. [Inputs](#4-inputs)
5. [Designs and contrasts](#5-designs-and-contrasts)
6. [Methods](#6-methods)
7. [Running steps separately](#7-running-steps-separately)
8. [Configuration files](#8-configuration-files)
9. [Outputs](#9-outputs)
10. [Traceability and reproducibility](#10-traceability-and-reproducibility)
11. [Linux, HPC and containers](#11-linux-hpc-and-containers)
12. [All options](#12-all-options)
13. [Testing](#13-testing)
14. [Troubleshooting](#14-troubleshooting)
15. [References](#15-references)

---

## 1. What it does

![rnaseq-pipeline workflow](images/workflow.svg)

The pipeline has four steps. Each step saves a checkpoint, so a step can be run again with other options without repeating the earlier ones.

| Step | What happens | Main outputs |
|---|---|---|
| `qc` | Reads and checks the count table and sample sheet; selects samples (filter, exclusions); builds the design and checks that it can be estimated; filters weakly expressed genes; normalises (TMM); quality control | `qc/figures`, `qc/tables` |
| `de` | Tests every contrast with **DESeq2**, **edgeR** (quasi-likelihood) or **limma-voom**; harmonised result tables; MA, volcano, p-value histogram, heatmap and top-gene figures | `contrasts/<name>/`, `summary/de_summary.csv` |
| `enrich` | **GSEA** (gene set enrichment analysis, fgsea) on all tested genes and, with `--ora`, **ORA** (over-representation analysis) of the up and down genes, for every contrast and every gene set collection (bundled Hallmark by default, GMT files, or MSigDB via msigdbr) | `contrasts/<name>/tables/gsea_*.csv`, `ora_*.csv`, `summary/gsea_overview_*.png` |
| `report` | One report for the whole run: Quarto (HTML, Word, PDF) or a self-contained HTML file; methods text with references written from the options used | `report.html`, `report.docx`, `report.pdf` |

The checks are written for people, not for programmers: a wrong column, a level that does not exist, samples that do not match, a confounded design or a missing package each stop the run with a sentence that says what is wrong and how to fix it.

## 2. Installation

Three ways, all with the same pinned software (R 4.4.3, Bioconductor 3.20; `container/environment.yml`):

```bash
# from the repository folder (git clone ... && cd rnaseq-pipeline)
# a) conda / mamba (Linux, macOS, WSL)
mamba env create -f container/environment.yml
conda activate rnaseq-pipeline
Rscript rnaseq_pipeline.R --check

# b) Apptainer / Singularity (laptop with Linux or WSL, server, HPC)
sudo apptainer build rnaseq-pipeline.sif container/apptainer.def
apptainer run rnaseq-pipeline.sif --check
# or a released image: apptainer pull rnaseq-pipeline.sif oras://ghcr.io/bbalog87/rnaseq-pipeline:1.0.0
```

For a byte-identical environment on linux-64, create it from the explicit lock file instead: `mamba create -n rnaseq-pipeline --file container/conda-linux-64.lock`. The Apptainer image is built from this lock file.

**Your own R installation** (R 4.4 or newer) also works:

```r
install.packages(c("BiocManager", "ggplot2", "ggrepel", "pheatmap", "matrixStats", "jsonlite", "yaml"))
BiocManager::install(c("DESeq2", "edgeR", "limma", "apeglm", "fgsea", "BiocParallel"), update = FALSE, ask = FALSE)
install.packages(c("ashr", "msigdbr"))   # optional
```

`ashr` is optional (fold-change shrinkage for contrasts between two non-reference groups); `msigdbr` is needed only for `--msigdb`. **Quarto** (https://quarto.org) is optional, for the HTML/Word/PDF report; without it the pipeline writes a self-contained HTML report. Other package versions can change the numbers slightly: `tests/validate_install.R` (section 13) shows by how much.

## 3. Quick start

From the repository folder, with the test data:

```bash
# 1. check inputs and design; prints the plan, writes nothing
Rscript rnaseq_pipeline.R --counts test_data/GSE87340_LUAD_paired_counts.tsv.gz \
  --samples test_data/GSE87340_LUAD_paired_samples.csv --group tissue --reference Normal --test Tumor \
  --pair-by patient --dry-run

# 2. run it, with Hallmark GSEA (the default gene sets) and ORA, 4 threads
Rscript rnaseq_pipeline.R --counts test_data/GSE87340_LUAD_paired_counts.tsv.gz \
  --samples test_data/GSE87340_LUAD_paired_samples.csv --group tissue --reference Normal --test Tumor \
  --pair-by patient --ora --threads 4 --outdir results_paired

# 3. the same analysis from a configuration file (optional)
Rscript rnaseq_pipeline.R --config config/example_paired.yaml --outdir results_paired
```

With Apptainer, give the same options (the current folder and your home folder are available inside the image):

```bash
cd /path/to/my_project && apptainer run /path/to/rnaseq-pipeline.sif \
  --counts counts.tsv.gz --samples samples.csv --group condition --reference Control --test Treated --outdir results
```

**What you see on screen.** In a terminal the pipeline shows a start panel (version, R, host, threads, method, steps, output folder), a header with a progress bar for each step, results highlighted in green, notes and warnings in yellow, and errors in red. It ends with a summary panel (run time per step, results folder, report, number of notes), or a red panel that says why it stopped. Colours and symbols appear only on screen: `logs/pipeline.log`, SLURM output files and piped output stay plain text. Set `NO_COLOR=1` to switch them off, and use `--quiet` to show only notes and errors.

From an R console (for example RStudio on Windows):

```r
cli_args <- c("--config", "config/example_paired.yaml", "--outdir", "results_paired")
source("rnaseq_pipeline.R")
```

## 4. Inputs

**Count table** (`--counts`): genes in rows, samples in columns, **raw** integer read counts (not TPM, FPKM or normalised values). Tab, comma or semicolon separated, optionally gzip-compressed. The first column holds the gene IDs (or choose it with `--id-column`). featureCounts output (with its `#` header line) and HTSeq-count tables (the `__no_feature` summary rows are removed automatically) work directly. Non-integer counts (RSEM, Salmon) are rounded, with a note in the report.

**Sample sheet** (`--samples`): one row per sample; a column with the sample names exactly as in the count table (`--sample-column`, default `sample_id`); one column with the groups (`--group`); optional columns for covariates and pairs. Leading and trailing spaces in names are removed.

**Gene symbols**: needed for gene set enrichment and for readable figures. If the count table has Ensembl IDs, give `--annotation` (a table with ID and symbol) or `--symbol-column`. If the IDs already are symbols, they are used as such.

**Gene sets** (`--genesets`, `--msigdb`): by default the bundled MSigDB Hallmark collection (`--genesets hallmark`, human gene symbols, no internet needed). Give your own GMT files instead or in addition (`--genesets hallmark,my_sets.gmt`), switch enrichment off with `--genesets none`, or fetch other MSigDB collections with `--msigdb C2:CP:REACTOME,C5:GO:BP` (msigdbr; `--species "Mus musculus"` maps them to mouse orthologues). Fetched collections are saved to `OUTDIR/genesets/`, so the run can be repeated offline. KEGG legacy gene sets are not fetched (KEGG licence). See `genesets/README.md`.

**Sample selection**: `--sample-filter` selects with an R condition (`"tissue == 'Tumor' & stage != 'IV'"`), `--exclude-samples` removes named samples (comma list or `@file`). Every selection step is listed in the report (`qc/tables/sample_selection.csv`).

## 5. Designs and contrasts

The model is `~ [pair_by +] covariates + group`. The last term is tested; the others are adjusted for.

| You want | Options |
|---|---|
| Two groups | `--group tissue --reference Normal --test Tumor` |
| Paired samples (e.g. tumour and normal of the same patient) | add `--pair-by patient` |
| Adjust for sex and batch | add `--covariates sex,batch` (numeric covariates are centred and scaled) |
| Every group against a reference | `--reference Adenocarcinoma --contrasts all` |
| All pairs of groups | `--contrasts pairwise` |
| Chosen comparisons | `--contrasts "Squamous-Adenocarcinoma,LargeCell_NOS-Squamous"` (numerator-denominator) |

All contrasts come from one model fitted to all samples of the groups involved, so the variance is estimated from all of them. The design is checked before any computation: confounded variables (for example a batch that contains only one group, or a covariate that is constant within each patient of a paired design) stop the run with an explanation; unbalanced covariates give a note.

## 6. Methods

| `--method` | Model and test | Fold changes | Notes |
|---|---|---|---|
| `deseq2` (default) | Negative binomial GLM, Wald test | Shrunk with apeglm (`--shrink`); ashr or normal where apeglm cannot be used | Uses `--threads` (BiocParallel) |
| `edger` | Quasi-likelihood negative binomial GLM, robust dispersion, QL F-test | Unshrunk | Fast; robust with few samples |
| `limma` | voom precision weights, linear model, empirical Bayes moderated t | Unshrunk | Fastest; `--limma-weights` down-weights poor samples instead of removing them |

**Testing against a fold-change threshold**: by default a gene is significant if adjusted p < `--fdr` and |log2 FC| > `--lfc`. With `--lfc-test`, the test itself asks whether |log2 FC| exceeds `--lfc` (DESeq2 `lfcThreshold`, edgeR `glmTreat`, limma `treat`). This is the statistically correct way to require a minimum effect, and it is stricter.

**Gene filters** (`--filter`): `filterbyexpr` (edgeR::filterByExpr, tunable with `--min-count`, `--min-total-count`, `--min-prop`), `cpm` (at least `--cpm-threshold` CPM in `--min-samples` samples) or `none`.

**Enrichment**: GSEA ranks all tested genes by `--gsea-rank` (`stat`: the test statistic, the default; `logfc`; `signed_p`). ORA tests the significant up and down genes separately against all tested genes as background (hypergeometric test).

**Quality control**: library sizes, expression distributions before and after filtering, PCA, the share of each principal component explained by each recorded variable (a quick way to see a batch effect), sample correlation heatmap, and two flags per sample (fewer than a quarter of the median reads; correlation with its own group more than 3 MADs below the group median). Flagged samples are kept and reported: removing them is your decision (`--exclude-samples`, or `--limma-weights`).

## 7. Running steps separately

```bash
P="Rscript rnaseq_pipeline.R --config project.yaml --outdir results"
$P --steps qc                       # inputs, filter, QC: check the QC figures first
$P --steps de --method edger        # test with edgeR
$P --steps enrich,report --msigdb C2:CP:REACTOME --ora   # enrichment with other gene sets
```

Each step reads the checkpoint of the previous one from `OUTDIR/checkpoints/`. A run that includes `qc` will not overwrite an existing results folder unless you add `--force`.

## 8. Configuration files

Every option can be written in a YAML file (`config/template.yaml`); the command line overrides the file. Relative paths in a config are relative to the config file. Examples:

| File | Analysis |
|---|---|
| `config/example_paired.yaml` | GSE87340: tumour vs matched normal lung, paired, DESeq2, GSEA + ORA |
| `config/example_multigroup.yaml` | GSE81089: squamous and large cell vs adenocarcinoma, adjusted for sex, edgeR |
| `config/example_qc.yaml` | QC example data (derived from GSE87340, simulated batch effect): paired, adjusted for batch, limma |
| `config/template.yaml` | All options with their defaults |

Each run writes `logs/config_used.yaml`, the complete set of options it used; `--config logs/config_used.yaml --outdir NEW` repeats the analysis.

## 9. Outputs

```
OUTDIR/
  report.html | report.docx | report.pdf | report.qmd     the report (report.qmd can be edited and re-rendered: quarto render report.qmd)
  qc/figures/      qc01_library_sizes, qc02_expression_distributions, qc03_PCA, qc04_PCA_associations, qc05_sample_correlation
  qc/tables/       sample_qc.csv, sample_selection.csv, samples_used.csv, gene_filter.csv, pca_associations.csv, expression_for_plots.csv.gz
  contrasts/<numerator>_vs_<denominator>/
     figures/      01_MA_plot, 02_volcano, 03_pvalue_histogram, 04_heatmap_top_genes, 05_top_genes, 06_GSEA_<collection>, 07_ORA_<collection>
     tables/       de_results.csv (all tested genes), top100_significant.csv, gsea_<collection>.csv, ora_<collection>.csv
  summary/         de_summary.csv (+ .png with several contrasts), normalised_expression.csv.gz, gsea_all_contrasts.csv,
                   ora_all_contrasts.csv, gsea_overview_<collection>.png (several contrasts)
  logs/            pipeline.log, run_manifest.json, config_used.yaml, sessionInfo.txt, quarto_render.log
  checkpoints/     qc.rds, de.rds, enrich.rds (to run steps separately)
```

**`de_results.csv` columns**: `gene_id`, `symbol`, `mean_expr` (DESeq2 baseMean, or average log2 CPM for edgeR/limma), `log2FC` (shrunk for DESeq2), `log2FC_raw` (unshrunk), `lfcSE`, `stat` (Wald statistic, signed square root of the QL F, or moderated t), `pvalue`, `padj` (Benjamini-Hochberg), `significant`, `direction`.

Figures: PNG at `--dpi` (300) always, plus PDF and/or SVG with `--fig-format png,pdf,svg`. Colour-blind-safe colours (Okabe-Ito); captions are in the report, not in the images.

## 10. Traceability and reproducibility

Every run writes, in `logs/`:

- **`pipeline.log`**: every message with a time stamp, including notes, warnings and errors.
- **`run_manifest.json`**: pipeline version, status, start and end time, run time per step, command line, working folder, host, operating system, R and package versions, container and SLURM job information when present, all resolved options, the gene set collections used (source, file, MD5, number of sets), and every input and output file with its size and **MD5 checksum**.
- **`config_used.yaml`**: all options, to repeat the run.
- **`sessionInfo.txt`**: the full R session.

The report ends with the exact command, the software versions and a methods paragraph with references written from the options actually used. The random seed (`--seed`) fixes the GSEA permutations; results with `--threads N` are identical to one thread (tested).

**Exit codes**: 0 success; 1 problem with the inputs or options (message says what to fix); 2 unexpected error (details in `logs/pipeline.log`; the manifest records the failure).

## 11. Linux, HPC and containers

**Linux / macOS**: `Rscript rnaseq_pipeline.R ...` runs as is. `chmod +x rnaseq_pipeline.R` lets you call `./rnaseq_pipeline.R ...` directly.

**Threads**: `--threads N` parallelises DESeq2 and fgsea. With `--threads 0` (default), the pipeline uses `$SLURM_CPUS_PER_TASK` when it runs inside a SLURM job, otherwise 1.

**SLURM** (`hpc/`):

```bash
# one analysis: the same options as on the command line
sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh --counts data/counts.tsv.gz --samples data/samples.csv \
  --group tissue --reference Normal --test Tumor --outdir results_my_project
# optional form: a configuration file and an output folder
sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh my_project.yaml results_my_project
# with the container image on every node
SIF=/shared/images/rnaseq-pipeline.sif sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh --counts data/counts.tsv.gz \
  --samples data/samples.csv --group tissue --reference Normal --test Tumor --outdir results_my_project
# with the conda environment
CONDA_ENV=rnaseq-pipeline sbatch /path/to/rnaseq-pipeline/hpc/run_slurm.sh --config my_project.yaml --outdir results
# many analyses: one array task per config file, at most 10 at a time
ls configs/*.yaml > configs.txt
sbatch --array=1-$(wc -l < configs.txt)%10 /path/to/rnaseq-pipeline/hpc/run_slurm_array.sh configs.txt
```

SLURM runs a copy of the script, so the script finds the pipeline through `PIPELINE_DIR` (`export PIPELINE_DIR=/path/to/rnaseq-pipeline` before `sbatch`), or in the folder you submit from or its `rnaseq-pipeline/` subfolder. Adapt the `#SBATCH` lines (partition, account, memory, time) to your cluster. Indicative resources: 4 to 8 CPUs, 16 to 32 GB of memory for up to a few hundred samples.

**Containers** (`container/`):

| File | Use |
|---|---|
| `environment.yml` | Pinned conda environment (the versions the release was validated with) |
| `conda-linux-64.lock` | Explicit lock file: exact package builds for linux-64 |
| `apptainer.def` | Apptainer/Singularity image: software installed from the lock file, `--check` at build time |
| `rnaseq-pipeline` | Command inside the image: `[options]`, `validate`, `test`, `public-data` |

```bash
apptainer run rnaseq-pipeline.sif validate --outdir validation_sif     # reference analyses inside the image
apptainer run rnaseq-pipeline.sif --config my_project.yaml --threads 8 --outdir results
```

Apptainer runs as your own user, so result files belong to you. Folders outside your home and the current folder need `--bind /path`. The manifest records whether a run used a container.

## 12. All options

`Rscript rnaseq_pipeline.R --help` prints the same list.

| Option | Description | Default |
|---|---|---|
| `--counts` X | Count table: genes in rows, samples in columns, raw read counts (.tsv/.csv/.txt, optionally .gz; featureCounts and HTSeq output work). REQUIRED |  |
| `--samples` X | Sample sheet (.csv/.tsv), one row per sample. REQUIRED |  |
| `--sample-column` X | Sample-sheet column holding the sample names (must match the count-table columns) | sample_id |
| `--id-column` X | Count-table column with the gene IDs [first column] |  |
| `--symbol-column` X | Count-table column with gene symbols, if any |  |
| `--annotation` X | Optional table: gene ID (1st column) and gene symbol (2nd column); Ensembl version suffixes are ignored |  |
| `--sample-filter` X | R condition selecting samples from the sheet, e.g. "tissue == 'Tumor' & !is.na(sex)" |  |
| `--exclude-samples` X | Samples to exclude: comma list (S1,S2) or @file with one name per line. Logged in the report |  |
| `--group` X | Sample-sheet column with the conditions to compare. REQUIRED |  |
| `--reference` X | Reference (baseline) level of --group, e.g. Normal |  |
| `--test` X | Level compared with the reference, for a single comparison |  |
| `--contrasts` X | Several comparisons: "B-A,C-A" (numerator-denominator), "all" (every level vs --reference) or "pairwise". Overrides --test |  |
| `--covariates` X | Columns to adjust for, comma separated (e.g. sex,batch). Numeric columns are centred and scaled |  |
| `--pair-by` X | Column identifying related samples (e.g. patient) for a paired / blocked design |  |
| `--filter` X | Gene filter: filterbyexpr (edgeR), cpm, or none | filterbyexpr |
| `--min-count` X | filterbyexpr: minimum count in enough samples | 10 |
| `--min-total-count` X | filterbyexpr: minimum total count across samples | 15 |
| `--min-prop` X | filterbyexpr: minimum proportion of samples in the smallest group | 0.7 |
| `--cpm-threshold` X | cpm: minimum counts per million | 1 |
| `--min-samples` X | cpm: minimum number of samples above the threshold [0 = size of the smallest group] | 0 |
| `--method` X | Test: deseq2 (negative binomial, Wald), edger (quasi-likelihood F test) or limma (voom) | deseq2 |
| `--fdr` X | Adjusted p-value (Benjamini-Hochberg) cut-off | 0.05 |
| `--lfc` X | Absolute log2 fold-change cut-off for calling a gene | 1 |
| `--lfc-test` | Test against the --lfc threshold (DESeq2 lfcThreshold, edgeR glmTreat, limma treat) instead of filtering afterwards | FALSE |
| `--shrink` X | deseq2: fold-change shrinkage apeglm, ashr, normal or none (falls back if not possible) | apeglm |
| `--limma-weights` | limma: voomWithQualityWeights (down-weights poor samples instead of removing them) | FALSE |
| `--genesets` X | Gene sets: hallmark (bundled MSigDB Hallmark, human symbols), GMT files (comma separated), or none | hallmark |
| `--msigdb` X | Also fetch MSigDB collections with the R package msigdbr, e.g. H,C2:CP:REACTOME,C5:GO:BP (internet on first use) |  |
| `--species` X | Species for --msigdb, e.g. 'Homo sapiens' or 'Mus musculus' | Homo sapiens |
| `--gsea-rank` X | GSEA ranking: stat (test statistic), logfc, or signed_p (sign x -log10 p) | stat |
| `--gsea-min-size` X | Smallest gene set size | 15 |
| `--gsea-max-size` X | Largest gene set size | 500 |
| `--enrich-fdr` X | Adjusted p-value cut-off for gene sets | 0.05 |
| `--ora` | Also run over-representation analysis of the up and down genes (background: tested genes) | FALSE |
| `--outdir` X | Output folder | rnaseq_results |
| `--title` X | Report title |  |
| `--fig-format` X | Figure formats, comma separated: png, pdf, svg (PNG is always written for the report) | png |
| `--dpi` X | Resolution of PNG figures | 300 |
| `--label-top` X | Genes labelled on each volcano plot | 15 |
| `--heatmap-genes` X | Genes in each heatmap | 50 |
| `--display-remove` X | Variables removed from heatmaps/PCA for display only [default: --pair-by] |  |
| `--report` X | auto (Quarto if found, else HTML), quarto, html, or none | auto |
| `--formats` X | Quarto report formats: html, docx, pdf | html,docx,pdf |
| `--quarto` X | Path to the quarto program if it is not on the PATH |  |
| `--steps` X | Steps to run: all, or a subset of qc,de,enrich,report (each reads the previous step's checkpoint) | all |
| `--config` X | YAML file with any of these options (command line wins) |  |
| `--threads` X | CPU threads [0 = $SLURM_CPUS_PER_TASK if set, else 1] | 0 |
| `--seed` X | Random seed (GSEA permutations, plot labels) | 2026 |
| `--force` | Overwrite results in an existing --outdir | FALSE |
| `--dry-run` | Check inputs, design and options, print the plan, write nothing | FALSE |
| `--quiet` | Only notes and errors on the console (the log keeps everything) | FALSE |
| `--help` | Print the options and exit | |
| `--version` | Print the version and exit | |
| `--check` | Check R packages and Quarto, then exit | |

## 13. Testing

Four levels, from seconds to a quarter of an hour. GitHub Actions runs the first three on every push and pull request (`.github/workflows/ci.yml`): in the pinned conda environment, and again inside the Apptainer image.

| Command | What it checks |
|---|---|
| `Rscript rnaseq_pipeline.R --check` | R packages and Quarto |
| `Rscript tests/run_tests.R` | The test suite (below) |
| `Rscript tests/validate_install.R` | The three reference analyses against the reference results |
| `Rscript tests/run_public_data.R` | Every test dataset with every method, and agreement between methods |

With Apptainer: `apptainer run rnaseq-pipeline.sif test` and `apptainer run rnaseq-pipeline.sif validate --outdir validation_sif`. With make: `make check test validate public-data`.

### Test suite

```bash
Rscript tests/run_tests.R                       # from the repository folder
RNASEQ_TEST_MSIGDB=1 Rscript tests/run_tests.R  # also the --msigdb download (internet)
```

The suite builds small datasets from `test_data/` and runs the pipeline about 30 times: help and checks; input errors (each must stop with exit code 1 and the right message); dry run; the three methods with GSEA and ORA; agreement between methods; the manifest; steps run separately versus one run; protection of existing results; three groups with `all`, `pairwise` and an explicit contrast; `--lfc-test`, quality weights, PDF/SVG figures, CPM filter, sample exclusion; configuration files and their precedence; reproducibility from `config_used.yaml`; identical results with 1 and 2 threads; the gene set sources (`none`, bundled `hallmark` identical to the GMT file with its checksum in the manifest, KEGG refusal, `--msigdb`). Results are written to `tests/test_results.csv`.

**Last run** (2026-12-17, fresh clone of the release commit, pinned environment from `container/conda-linux-64.lock`, Linux, 2 cores): 32 of 32 tests passed in 6.2 min. The `--msigdb` download test was skipped because the test machine could not reach Zenodo; the msigdbr code path was checked there with a substituted download (collection and species passed through, KEGG legacy sets removed, GMT file written and read back identically). CI runs the real download (`RNASEQ_TEST_MSIGDB=1`).

| Test | Result | Seconds | Detail |
|---|---|---|---|
| --help prints all sections and exits 0 | PASS | 0.2 |  |
| --version | PASS | 0.2 |  |
| --check finds all required packages | PASS | 7.7 |  |
| error: missing --counts | PASS | 0.3 | expects: --counts is required |
| error: unknown option with suggestion | PASS | 0.2 | expects: Did you mean --method |
| error: level not in the group column | PASS | 8.2 | expects: 'Tumour' is not a value of column 'tissue' |
| error: column not in the sample sheet | PASS | 8.1 | expects: no column 'smoking' |
| error: confounded design (batch within patient pairs) | PASS | 8.0 | expects: cannot be estimated |
| error: bad choice value | PASS | 0.3 | expects: must be one of |
| error: fdr out of range | PASS | 0.3 | expects: between 0 and 1 |
| error: genesets file missing | PASS | 0.3 | expects: file not found |
| --dry-run prints the plan and writes nothing | PASS | 7.7 |  |
| method deseq2: paired + GSEA + ORA, all outputs | PASS | 24.4 | 333 significant genes |
| method edger: paired + GSEA + ORA, all outputs | PASS | 19.2 | 380 significant genes |
| method limma: paired + GSEA + ORA, all outputs | PASS | 18.8 | 404 significant genes |
| the three methods agree (overlap of significant genes > 70%) | PASS | 0.0 | overlap 96% |
| manifest: status, versions, input and output MD5 | PASS | 0.0 |  |
| steps qc / de / enrich,report separately = one run | PASS | 35.8 |  |
| step de without a qc checkpoint stops with a clear message | PASS | 7.5 |  |
| existing results are protected without --force | PASS | 8.2 |  |
| 3 groups, --contrasts all (2 contrasts) + covariate + GSEA overview | PASS | 25.0 | LargeCell_NOS vs Adenocarcinoma 0 0; Squamous vs Adenocarcinoma 73 42 |
| 3 groups, --contrasts pairwise (3 contrasts), limma | PASS | 27.2 |  |
| explicit contrast between two non-reference levels (DESeq2, shrinkage fallback) | PASS | 22.0 |  |
| limma treat (--lfc-test) + quality weights + png/pdf/svg figures | PASS | 21.3 |  |
| testing against the fold-change threshold is stricter than filtering | PASS | 0.0 | 31 < 404 |
| CPM filter + --exclude-samples | PASS | 17.7 | 3999 genes, 10 samples |
| --config file, command line overrides it, config_used.yaml written | PASS | 16.7 |  |
| rerun from config_used.yaml reproduces the result | PASS | 16.9 |  |
| --threads 2 gives the same DESeq2 result as 1 thread | PASS | 25.1 |  |
| --genesets none skips enrichment | PASS | 19.7 |  |
| --genesets hallmark (bundled) = the GMT file; checksum in the manifest | PASS | 19.0 |  |
| error: KEGG legacy gene sets are refused | PASS | 0.5 | expects: KEGG |

### Validate an installation

Before analysing your own data on a new computer, server, cluster or image, run the three reference analyses and compare them with the reference results:

```bash
Rscript tests/validate_install.R                  # from the repository folder
Rscript tests/validate_install.R --with-tests     # also the test suite
sbatch hpc/validate_slurm.sh                      # on a SLURM cluster
apptainer run rnaseq-pipeline.sif validate --outdir validation_sif
```

The script checks packages and Quarto, runs the three example configurations into `validation/<date_time>/` (or `--outdir`), and compares the numbers of significant genes with the reference (PASS within 5%, to allow for other package versions). It writes `validation_report.txt` and `validation_report.csv` with the platform, R and package versions, SLURM job and container, and ends with `OVERALL : PASS` (exit code 0) or `FAIL` (exit code 1).

| Analysis | Config | Samples | Genes tested | Reference result |
|---|---|---|---|---|
| Tumour vs matched normal, paired, DESeq2, GSEA + ORA | `config/example_paired.yaml` | 54 | 18,471 | 1,163 up, 1,727 down |
| NSCLC histologies vs adenocarcinoma, sex-adjusted, edgeR, GSEA | `config/example_multigroup.yaml` | 199 | 25,633 | large cell 1,446 / 701; squamous 2,058 / 1,894 |
| QC example, paired + batch, limma | `config/example_qc.yaml` | 18 | 18,426 | 718 up, 912 down |

**Last validation** (2026-12-17, fresh clone, pinned environment: R 4.4.3, DESeq2 1.46.0, edgeR 4.4.0, limma 3.62.1, fgsea 1.32.2, Quarto 1.11.9; 2 cores): all four comparisons identical to the reference, OVERALL PASS.

### Every dataset with every method

`run_public_data.R` runs the three test datasets with DESeq2, edgeR and limma-voom (9 runs), each with Hallmark GSEA, ORA and a report, and compares the methods.

```bash
Rscript tests/run_public_data.R --threads 8
Rscript tests/run_public_data.R --methods limma,edger --datasets paired,multigroup --out my_test
Rscript tests/run_public_data.R --help
```

Output in `public_data_runs/<date_time>/` (or `--out`): one complete pipeline run per dataset and method; `public_data_summary.csv` (significant genes per dataset, contrast and method); `method_agreement.csv` (genes and Hallmark gene sets found by all methods, as a share of those found by any); and `public_data_summary.html`, one page with both tables and a link to every report. Exit status 0 when every run finished.

**Last run** (2026-12-17, pinned environment, 2 cores, 15 min): 9 of 9 runs finished, every count identical to the previous release run.

| Dataset | Contrast | DESeq2 up / down | edgeR up / down | limma up / down | Genes found by all methods |
|---|---|---|---|---|---|
| GSE87340 paired | Tumor vs Normal | 1,163 / 1,727 | 1,375 / 1,778 | 1,487 / 1,740 | 84% |
| GSE81089 | LargeCell_NOS vs Adenocarcinoma | 794 / 411 | 1,446 / 701 | 360 / 622 | 21% |
| GSE81089 | Squamous vs Adenocarcinoma | 1,835 / 1,644 | 2,058 / 1,894 | 1,934 / 1,431 | 64% |
| QC example | Tumor vs Normal | 692 / 946 | 713 / 959 | 718 / 912 | 71% |

The methods agree well where the effect is large and the groups balanced (tumour vs normal), and least for the small, heterogeneous large cell group (24 large cell tumours against 108 adenocarcinomas), where the choice of method matters most.

### Validation status

| Platform | What was run | Status |
|---|---|---|
| Linux, pinned environment (lock file), R 4.4.3 | Test suite, validation and all 9 runs from a fresh clone | Passed |
| Linux (WSL, Ubuntu 26.04), R 4.5.3, newer Bioconductor (DESeq2 1.50.2, edgeR 4.10.7, limma 3.68.5) | `validate_install.R`, 8 threads | Passed: DESeq2 identical; edgeR and limma within 0.6% |
| SLURM scripts | `run_slurm.sh` (usage error, pipeline found from the submit folder, plain options) and `run_slurm_array.sh` with SLURM variables set, no scheduler; threads taken from `SLURM_CPUS_PER_TASK`, job ID in the manifest | Passed (simulated) |
| Apptainer image | Built and validated by GitHub Actions on each push | First CI run pending |
| Real SLURM cluster | `sbatch hpc/validate_slurm.sh` | Not yet tested |
| macOS, Windows | | Not yet tested |

Run `validate_install.R` inside every new image, and `validate_slurm.sh` on every new cluster, before production use.

## 14. Troubleshooting

| Message | Meaning and fix |
|---|---|
| `no sample name of the sample sheet is a column of the count table` | The names differ (spaces, prefixes, case). Compare the two lists printed in the message; fix one file, or use `--sample-column`. |
| `'X' is not a value of column 'Y'` | Spelling or case of `--reference`/`--test`/`--contrasts`; the message lists the values found. |
| `the design ... cannot be estimated` | Two variables always change together (confounded). Remove one from `--covariates`. If it is the group itself, no analysis can separate them. |
| `each group needs at least 2 samples` | After filters and exclusions, a group is too small. Check `qc/tables/sample_selection.csv`. |
| `the output folder ... already holds results` | Add `--force`, choose another `--outdir`, or rerun later steps only with `--steps`. |
| `Quarto was not found` | Install Quarto, give `--quarto PATH`, or accept the plain HTML report. |
| Path errors on Windows | Run from a short local folder, not inside a synchronised cloud folder (Windows path-length limit). |
| `mamba env create`: `SSL certificate ... self-signed certificate in certificate chain` | A company network inspects HTTPS with its own root certificate, which Linux or WSL does not know. Keep verification on and add the trusted roots: on WSL export them from Windows (`powershell.exe` with `Get-ChildItem Cert:\LocalMachine\Root`), join them with `/etc/ssl/certs/ca-certificates.crt` into one file, then `conda config --set ssl_verify <that file>` and set `SSL_CERT_FILE` to it. On a server, ask IT for the company root certificate. |
| `only N% of the genes in the gene sets are among the ranked genes` | The gene sets and the count table use different identifiers or species. Give `--annotation` to map IDs to symbols, or `--msigdb ... --species` for another species. |
| `--msigdb ...: msigdbr could not provide these gene sets` | No internet access on first use, or a wrong collection name. List the names with `msigdbr::msigdbr_collections()`; offline, give a GMT file with `--genesets` (for example one saved in `OUTDIR/genesets/` by an earlier run). |
| `KEGG legacy gene sets are under KEGG's own licence` | Use `C2:CP:REACTOME` or `C2:CP:WIKIPATHWAYS`, or a KEGG GMT file your organisation is licensed to use. |

## 15. References

- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol 2014;15:550.
- Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data. Bioinformatics 2019;35:2084-2092.
- Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics 2010;26:139-140.
- Chen Y, Lun ATL, Smyth GK. From reads to genes to pathways. F1000Research 2016;5:1438.
- Lund SP, Nettleton D, McCarthy DJ, Smyth GK. Detecting differential expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates. Stat Appl Genet Mol Biol 2012;11:8.
- Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol 2014;15:R29.
- Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015;43:e47.
- Liu R, Holik AZ, Su S, et al. Why weight? Modelling sample and observational level variability improves power in RNA-seq analyses. Nucleic Acids Res 2015;43:e97.
- McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics 2009;25:765-771.
- Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biol 2010;11:R25.
- Benjamini Y, Hochberg Y. Controlling the false discovery rate. J R Stat Soc B 1995;57:289-300.
- Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis. Proc Natl Acad Sci USA 2005;102:15545-15550.
- Korotkevich G, Sukhov V, Budin N, et al. Fast gene set enrichment analysis. bioRxiv 2021. doi:10.1101/060012.
- Liberzon A, Birger C, Thorvaldsdottir H, et al. The Molecular Signatures Database Hallmark gene set collection. Cell Syst 2015;1:417-425.
