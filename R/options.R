# =============================================================================
# options.R: every option of the pipeline, in one table.
# The table drives the command-line parser, the YAML config, the checks and --help.
# Precedence: built-in default < --config YAML file < command line.
# =============================================================================

# type: file | str | num | int | flag | choice | list
OPTION_SPEC <- list(
  # --- Inputs ---------------------------------------------------------------------------
  list("counts", NULL, "file", "Inputs", "Count table: genes in rows, samples in columns, raw read counts (.tsv/.csv/.txt, optionally .gz; featureCounts and HTSeq output work). REQUIRED"),
  list("samples", NULL, "file", "Inputs", "Sample sheet (.csv/.tsv), one row per sample. REQUIRED"),
  list("sample_column", "sample_id", "str", "Inputs", "Sample-sheet column holding the sample names (must match the count-table columns)"),
  list("id_column", "", "str", "Inputs", "Count-table column with the gene IDs [first column]"),
  list("symbol_column", "", "str", "Inputs", "Count-table column with gene symbols, if any"),
  list("annotation", "", "file", "Inputs", "Optional table: gene ID (1st column) and gene symbol (2nd column); Ensembl version suffixes are ignored"),
  list("sample_filter", "", "str", "Inputs", "R condition selecting samples from the sheet, e.g. \"tissue == 'Tumor' & !is.na(sex)\""),
  list("exclude_samples", "", "str", "Inputs", "Samples to exclude: comma list (S1,S2) or @file with one name per line. Logged in the report"),
  # --- Design ---------------------------------------------------------------------------
  list("group", NULL, "str", "Design", "Sample-sheet column with the conditions to compare. REQUIRED"),
  list("reference", "", "str", "Design", "Reference (baseline) level of --group, e.g. Normal"),
  list("test", "", "str", "Design", "Level compared with the reference, for a single comparison"),
  list("contrasts", "", "str", "Design", "Several comparisons: \"B-A,C-A\" (numerator-denominator), \"all\" (every level vs --reference) or \"pairwise\". Overrides --test"),
  list("covariates", "", "list", "Design", "Columns to adjust for, comma separated (e.g. sex,batch). Numeric columns are centred and scaled"),
  list("pair_by", "", "str", "Design", "Column identifying related samples (e.g. patient) for a paired / blocked design"),
  # --- Filtering ------------------------------------------------------------------------
  list("filter", "filterbyexpr", "choice", "Filtering", "Gene filter: filterbyexpr (edgeR), cpm, or none", c("filterbyexpr", "cpm", "none")),
  list("min_count", 10, "num", "Filtering", "filterbyexpr: minimum count in enough samples"),
  list("min_total_count", 15, "num", "Filtering", "filterbyexpr: minimum total count across samples"),
  list("min_prop", 0.7, "num", "Filtering", "filterbyexpr: minimum proportion of samples in the smallest group"),
  list("cpm_threshold", 1, "num", "Filtering", "cpm: minimum counts per million"),
  list("min_samples", 0, "int", "Filtering", "cpm: minimum number of samples above the threshold [0 = size of the smallest group]"),
  # --- Statistics -----------------------------------------------------------------------
  list("method", "deseq2", "choice", "Statistics", "Test: deseq2 (negative binomial, Wald), edger (quasi-likelihood F test) or limma (voom)", c("deseq2", "edger", "limma")),
  list("fdr", 0.05, "num", "Statistics", "Adjusted p-value (Benjamini-Hochberg) cut-off"),
  list("lfc", 1, "num", "Statistics", "Absolute log2 fold-change cut-off for calling a gene"),
  list("lfc_test", FALSE, "flag", "Statistics", "Test against the --lfc threshold (DESeq2 lfcThreshold, edgeR glmTreat, limma treat) instead of filtering afterwards"),
  list("shrink", "apeglm", "choice", "Statistics", "deseq2: fold-change shrinkage apeglm, ashr, normal or none (falls back if not possible)", c("apeglm", "ashr", "normal", "none")),
  list("limma_weights", FALSE, "flag", "Statistics", "limma: voomWithQualityWeights (down-weights poor samples instead of removing them)"),
  # --- Enrichment -----------------------------------------------------------------------
  list("genesets", "hallmark", "list", "Enrichment", "Gene sets: hallmark (bundled MSigDB Hallmark, human symbols), GMT files (comma separated), or none"),
  list("msigdb", "", "list", "Enrichment", "Also fetch MSigDB collections with the R package msigdbr, e.g. H,C2:CP:REACTOME,C5:GO:BP (internet on first use)"),
  list("species", "Homo sapiens", "str", "Enrichment", "Species for --msigdb, e.g. 'Homo sapiens' or 'Mus musculus'"),
  list("gsea_rank", "stat", "choice", "Enrichment", "GSEA ranking: stat (test statistic), logfc, or signed_p (sign x -log10 p)", c("stat", "logfc", "signed_p")),
  list("gsea_min_size", 15, "int", "Enrichment", "Smallest gene set size"),
  list("gsea_max_size", 500, "int", "Enrichment", "Largest gene set size"),
  list("enrich_fdr", 0.05, "num", "Enrichment", "Adjusted p-value cut-off for gene sets"),
  list("ora", FALSE, "flag", "Enrichment", "Also run over-representation analysis of the up and down genes (background: tested genes)"),
  # --- Output ---------------------------------------------------------------------------
  list("outdir", "rnaseq_results", "str", "Output", "Output folder"),
  list("title", "", "str", "Output", "Report title"),
  list("fig_format", "png", "list", "Output", "Figure formats, comma separated: png, pdf, svg (PNG is always written for the report)"),
  list("dpi", 300, "int", "Output", "Resolution of PNG figures"),
  list("label_top", 15, "int", "Output", "Genes labelled on each volcano plot"),
  list("heatmap_genes", 50, "int", "Output", "Genes in each heatmap"),
  list("display_remove", "", "list", "Output", "Variables removed from heatmaps/PCA for display only [default: --pair-by]"),
  list("report", "auto", "choice", "Output", "auto (Quarto if found, else HTML), quarto, html, or none", c("auto", "quarto", "html", "none")),
  list("formats", "html,docx,pdf", "list", "Output", "Quarto report formats: html, docx, pdf"),
  list("quarto", "", "str", "Output", "Path to the quarto program if it is not on the PATH"),
  # --- Run ------------------------------------------------------------------------------
  list("steps", "all", "list", "Run", "Steps to run: all, or a subset of qc,de,enrich,report (each reads the previous step's checkpoint)"),
  list("config", "", "file", "Run", "YAML file with any of these options (command line wins)"),
  list("threads", 0, "int", "Run", "CPU threads [0 = $SLURM_CPUS_PER_TASK if set, else 1]"),
  list("seed", 2026, "int", "Run", "Random seed (GSEA permutations, plot labels)"),
  list("force", FALSE, "flag", "Run", "Overwrite results in an existing --outdir"),
  list("dry_run", FALSE, "flag", "Run", "Check inputs, design and options, print the plan, write nothing"),
  list("quiet", FALSE, "flag", "Run", "Only notes and errors on the console (the log keeps everything)")
)
OPT_NAMES <- vapply(OPTION_SPEC, `[[`, "", 1)
GENESET_KEYWORDS <- c("hallmark", "none")
OPT <- setNames(OPTION_SPEC, OPT_NAMES)
opt_type <- function(k) OPT[[k]][[3]]

help_text <- function() {
  w <- 26
  head <- c(
    paste0("rnaseq_pipeline ", PIPELINE_VERSION, ": raw RNA-Seq counts to differential expression, gene set enrichment and a report"),
    "",
    "Usage:",
    "  Rscript rnaseq_pipeline.R --counts FILE --samples FILE --group COL --reference A --test B [options]",
    "  Rscript rnaseq_pipeline.R --config my_project.yaml [options that override the file]",
    "",
    "Steps: qc (inputs, filter, normalise, QC) -> de (test each contrast) -> enrich (GSEA, ORA) -> report.",
    "Each step saves a checkpoint in OUTDIR/checkpoints, so steps can be run separately (--steps).",
    "")
  body <- character()
  for (sec in unique(vapply(OPTION_SPEC, `[[`, "", 4))) {
    body <- c(body, paste0(sec, ":"))
    for (o in Filter(function(o) o[[4]] == sec, OPTION_SPEC)) {
      flag <- paste0("--", gsub("_", "-", o[[1]]), if (o[[3]] != "flag") " X" else "")
      def <- o[[2]]
      def_txt <- if (is.null(def) || identical(def, "") || isFALSE(def) || identical(def, 0) && o[[1]] %in% c("threads", "min_samples")) "" else paste0(" [", def, "]")
      txt <- strwrap(paste0(o[[5]], def_txt), width = 100 - w)
      body <- c(body, paste0("  ", formatC(flag, width = -(w - 2), flag = "-"), txt[1]), if (length(txt) > 1) paste0(strrep(" ", w), txt[-1]))
    }
    body <- c(body, "")
  }
  tail <- c("Other:",
    "  --help                  this text          --version   pipeline version",
    "  --check                 check that all R packages and Quarto are available, then exit",
    "",
    "Examples:",
    "  # paired tumour vs normal, DESeq2, with GSEA and ORA",
    "  Rscript rnaseq_pipeline.R --counts counts.tsv.gz --samples samples.csv --group tissue \\",
    "    --reference Normal --test Tumor --pair-by patient --ora --outdir out_paired",
    "  # three groups, every level against the reference, edgeR, 8 threads",
    "  Rscript rnaseq_pipeline.R --config project.yaml --contrasts all --method edger --threads 8",
    "  # rerun only enrichment and report with other gene sets",
    "  Rscript rnaseq_pipeline.R --config project.yaml --steps enrich,report --msigdb C2:CP:REACTOME",
    "",
    "Outputs: OUTDIR/qc, OUTDIR/contrasts/<name>/{tables,figures}, OUTDIR/report.*, OUTDIR/logs (log, manifest, config).",
    "Exit status: 0 = success, 1 = problem with inputs or options, 2 = unexpected error (see logs/pipeline.log).",
    "For research use only. Not validated for clinical or diagnostic use.")
  paste(c(head, body, tail), collapse = "\n")
}

options_markdown <- function() {          # used to build the README options table
  rows <- vapply(OPTION_SPEC, function(o) sprintf("| `--%s`%s | %s | %s |", gsub("_", "-", o[[1]]),
    if (o[[3]] == "flag") "" else " X", gsub("\\|", "/", o[[5]]), if (is.null(o[[2]])) "" else as.character(o[[2]])), "")
  paste(c("| Option | Description | Default |", "|---|---|---|", rows), collapse = "\n")
}

parse_cli <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (a %in% c("-h", "--help")) { out$.help <- TRUE; i <- i + 1; next }
    if (a == "--version") { out$.version <- TRUE; i <- i + 1; next }
    if (a == "--check") { out$.check <- TRUE; i <- i + 1; next }
    if (a == "--help-markdown") { out$.help_md <- TRUE; i <- i + 1; next }
    if (!startsWith(a, "--")) die("unexpected argument '", a, "'. Options start with --; see --help.")
    a <- sub("^--", "", a)
    has_eq <- grepl("=", a)
    k <- gsub("-", "_", if (has_eq) sub("=.*$", "", a) else a)
    if (!k %in% OPT_NAMES) {
      close <- OPT_NAMES[agrepl(k, OPT_NAMES, max.distance = 0.25)]
      die("unknown option --", gsub("_", "-", k), ".", if (length(close)) paste0(" Did you mean --", gsub("_", "-", close[1]), "?") else "", " See --help.")
    }
    if (opt_type(k) == "flag") {
      v <- if (has_eq) sub("^[^=]*=", "", a) else "true"
    } else if (has_eq) {
      v <- sub("^[^=]*=", "", a)
    } else {
      if (i == length(argv)) die("option --", gsub("_", "-", k), " needs a value.")
      v <- argv[i + 1]; i <- i + 1
    }
    out[[k]] <- v; i <- i + 1
  }
  out
}

read_config <- function(path) {
  if (!file.exists(path)) die("config file not found: ", path)
  if (!requireNamespace("yaml", quietly = TRUE)) die("the R package 'yaml' is needed to read --config files.")
  y <- tryCatch(yaml::read_yaml(path), error = function(e) die("could not read the config file ", path, ": ", conditionMessage(e)))
  if (is.null(y)) return(list())
  names(y) <- gsub("-", "_", names(y))
  bad <- setdiff(names(y), OPT_NAMES)
  if (length(bad)) die("unknown option(s) in ", path, ": ", paste(bad, collapse = ", "), ". Option names are those of --help, with - or _.")
  # relative file paths in a config are relative to the folder of the config file
  base <- dirname(normalizePath(path))
  for (k in names(y)) if (opt_type(k) == "file" && is.character(y[[k]]) && nzchar(y[[k]]) && !grepl("^(/|[A-Za-z]:)", y[[k]]) &&
                          !file.exists(y[[k]]) && file.exists(file.path(base, y[[k]]))) y[[k]] <- file.path(base, y[[k]])
  if (!is.null(y$genesets)) y$genesets <- vapply(split_list(y$genesets), function(g)
    if (!tolower(g) %in% GENESET_KEYWORDS && !file.exists(g) && file.exists(file.path(base, g))) file.path(base, g) else g, "")
  if (!is.null(y$exclude_samples) && is.character(y$exclude_samples) && length(y$exclude_samples) > 1)
    y$exclude_samples <- paste(y$exclude_samples, collapse = ",")
  y
}

# Merge defaults, config and command line; convert and check types.
resolve_options <- function(cli) {
  opt <- lapply(OPT, `[[`, 2)
  if (!is.null(cli$config) && nzchar(cli$config)) {
    cfg <- read_config(cli$config)
    opt[names(cfg)] <- cfg
  }
  opt[setdiff(names(cli), c(".help", ".version", ".check", ".help_md"))] <- cli[setdiff(names(cli), c(".help", ".version", ".check", ".help_md"))]
  for (k in OPT_NAMES) {
    v <- opt[[k]]; ty <- opt_type(k)
    if (is.null(v)) next
    if (ty == "flag") {
      if (is.character(v)) { lv <- tolower(v); if (!lv %in% c("true", "false", "yes", "no", "1", "0")) die("--", gsub("_", "-", k), " takes no value (or true/false)."); v <- lv %in% c("true", "yes", "1") }
      opt[[k]] <- isTRUE(as.logical(v))
    } else if (ty %in% c("num", "int")) {
      n <- suppressWarnings(as.numeric(v))
      if (length(n) != 1 || is.na(n)) die("--", gsub("_", "-", k), " must be a number (got '", v, "').")
      if (ty == "int" && n != round(n)) die("--", gsub("_", "-", k), " must be a whole number.")
      opt[[k]] <- n
    } else if (ty == "list") {
      opt[[k]] <- paste(split_list(v), collapse = ",")
    } else {
      opt[[k]] <- paste(as.character(v), collapse = ",")
      if (ty == "choice" && !opt[[k]] %in% OPT[[k]][[6]])
        die("--", gsub("_", "-", k), " must be one of: ", paste(OPT[[k]][[6]], collapse = ", "), " (got '", opt[[k]], "').")
    }
  }
  for (k in c("counts", "samples", "group")) if (is.null(opt[[k]]) || !nzchar(opt[[k]])) die("--", k, " is required. See --help.")
  for (k in c("fdr", "enrich_fdr")) if (opt[[k]] <= 0 || opt[[k]] >= 1) die("--", gsub("_", "-", k), " must be between 0 and 1.")
  if (opt$lfc < 0) die("--lfc must be 0 or larger.")
  if (opt$min_prop <= 0 || opt$min_prop > 1) die("--min-prop must be in (0, 1].")
  bad_fmt <- setdiff(split_list(opt$fig_format), c("png", "pdf", "svg")); if (length(bad_fmt)) die("--fig-format: unknown format(s) ", paste(bad_fmt, collapse = ", "))
  bad_rep <- setdiff(split_list(opt$formats), c("html", "docx", "pdf")); if (length(bad_rep)) die("--formats: unknown format(s) ", paste(bad_rep, collapse = ", "))
  st <- split_list(opt$steps)
  if (identical(st, "all")) st <- c("qc", "de", "enrich", "report")
  bad_st <- setdiff(st, c("qc", "de", "enrich", "report")); if (length(bad_st)) die("--steps: unknown step(s) ", paste(bad_st, collapse = ", "), ". Use qc,de,enrich,report or all.")
  opt$steps <- paste(c("qc", "de", "enrich", "report")[c("qc", "de", "enrich", "report") %in% st], collapse = ",")
  if (opt$threads == 0) {
    sl <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK")))
    opt$threads <- if (!is.na(sl) && sl > 0) sl else 1
  }
  if (!nzchar(opt$test) && !nzchar(opt$contrasts)) die("give --test (with --reference) for one comparison, or --contrasts for several.")
  for (k in c("counts", "samples", "annotation", "config")) if (nzchar(opt[[k]] %||% "") && !file.exists(opt[[k]]))
    die("--", k, " file not found: ", opt[[k]])
  gs <- split_list(opt$genesets)
  if ("none" %in% tolower(gs) && length(gs) > 1) die("--genesets none cannot be combined with other gene sets.")
  for (g in gs) if (!tolower(g) %in% GENESET_KEYWORDS && !file.exists(g))
    die("--genesets file not found: ", g, ". Give a GMT file, 'hallmark' (bundled) or 'none'.")
  for (cl in split_list(opt$msigdb)) if (grepl("KEGG_LEGACY|^C2:CP:KEGG$", cl, ignore.case = TRUE))
    die("--msigdb ", cl, ": KEGG legacy gene sets are under KEGG's own licence and are not fetched. Use C2:CP:REACTOME or C2:CP:WIKIPATHWAYS, or a GMT file you are licensed to use.")
  opt
}

write_config_used <- function(opt) {
  if (!requireNamespace("yaml", quietly = TRUE)) return(invisible())
  keep <- opt[OPT_NAMES]
  keep$force <- NULL; keep$dry_run <- NULL; keep$config <- NULL
  txt <- c(paste0("# Options used by rnaseq_pipeline ", PIPELINE_VERSION, " on ", .stamp()),
           "# Repeat this run with:  Rscript rnaseq_pipeline.R --config logs/config_used.yaml --outdir NEW_FOLDER",
           yaml::as.yaml(keep))
  writeLines(txt, out_path("logs", "config_used.yaml"))
}
