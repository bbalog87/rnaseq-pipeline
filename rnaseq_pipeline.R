#!/usr/bin/env Rscript
# =============================================================================
# rnaseq_pipeline.R: raw RNA-Seq counts to differential expression, gene set
# enrichment and a report, as a reproducible command-line pipeline.
#
#   qc      read and check inputs, select samples, build the design, filter and
#           normalise genes, quality-control figures and tables
#   de      DESeq2, edgeR (quasi-likelihood) or limma-voom; one or many contrasts
#   enrich  GSEA and over-representation analysis with any GMT gene set files
#   report  Quarto report (HTML, Word, PDF) or self-contained HTML
#
# Each step writes a checkpoint (OUTDIR/checkpoints/<step>.rds), so steps can
# be run one at a time (--steps) and repeated with other options.
#
# Run:      Rscript rnaseq_pipeline.R --help
# Manual:   README.md in this folder
#
# Julien Alban Nguinkal, 2026. MIT licence.
# For research use only. Not validated for clinical or diagnostic use.
# =============================================================================

PIPELINE_VERSION <- "1.0.0"

# ---- locate this script and load the modules --------------------------------
.pipeline_dir <- local({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(dirname(normalizePath(f[1])))
  for (i in rev(seq_len(sys.nframe()))) { o <- sys.frame(i)$ofile; if (!is.null(o)) return(dirname(normalizePath(o))) }
  for (d in c("pipeline", ".")) if (file.exists(file.path(d, "rnaseq_pipeline.R"))) return(normalizePath(d))
  stop("cannot find the pipeline folder; run it as: Rscript path/to/rnaseq_pipeline.R ...")
})
for (m in c("utils", "options", "plots", "step_qc", "step_de", "step_enrich", "step_report"))
  source(file.path(.pipeline_dir, "R", paste0(m, ".R")))

# ---- options -----------------------------------------------------------------
argv <- if (exists("cli_args", envir = globalenv())) get("cli_args", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
cli <- parse_cli(argv)
if (isTRUE(cli[[".help"]]) || !length(argv)) { cat(help_text(), "\n"); if (!interactive()) quit(save = "no", status = 0) else stop("see the help above", call. = FALSE) }
if (isTRUE(cli[[".version"]])) { cat("rnaseq_pipeline", PIPELINE_VERSION, "\n"); if (!interactive()) quit(save = "no", status = 0) }
if (isTRUE(cli[[".help_md"]])) { cat(options_markdown(), "\n"); if (!interactive()) quit(save = "no", status = 0) }

check_environment <- function(verbose = TRUE) {
  req <- c("edgeR", "limma", "ggplot2", "ggrepel", "pheatmap", "matrixStats", "jsonlite", "yaml")
  opt_p <- c("DESeq2" = "--method deseq2 (default)", "apeglm" = "apeglm shrinkage", "ashr" = "ashr shrinkage", "fgsea" = "gene set enrichment", "msigdbr" = "--msigdb (optional)", "BiocParallel" = "--threads with DESeq2")
  rows <- rbind(data.frame(package = req, needed_for = "always", stringsAsFactors = FALSE),
                data.frame(package = names(opt_p), needed_for = unname(opt_p), stringsAsFactors = FALSE))
  rows$version <- vapply(rows$package, pkg_version, "")
  rows$version[is.na(rows$version)] <- ifelse(rows$needed_for[is.na(rows$version)] == "always", "MISSING", "not installed (optional)")
  q <- find_quarto(list(quarto = cli$quarto %||% ""))
  if (verbose) {
    cat("rnaseq_pipeline", PIPELINE_VERSION, "on", R.version.string, "(", R.version$platform, ")\n\n")
    print(rows, row.names = FALSE)
    cat("\nQuarto:", if (is.null(q)) "not found (reports will be plain HTML)" else q, "\n")
    cat("Cores available:", parallel::detectCores(), "\n")
    miss <- rows$package[rows$version == "MISSING"]
    message("")
    if (length(miss)) message(.col(paste(.sym("err"), "Missing required packages:", paste(miss, collapse = ", "), "(see README, Installation)"), "1;31"))
    else message(.col(paste(.sym("ok"), "All required packages found: ready to run"), "1;32"))
  }
  invisible(all(rows$version[rows$needed_for == "always"] != "MISSING"))
}
if (isTRUE(cli[[".check"]])) { ok <- check_environment(); if (!interactive()) quit(save = "no", status = if (ok) 0 else 1) }

opt <- resolve_options(cli)
.state$opt <- opt; .state$quiet <- opt$quiet
.state$steps_run <- split_list(opt$steps)
quote_arg <- function(a) if (startsWith(a, "--") || !grepl("[ '\"&|;<>()$*?]", a)) a else shQuote(a)
.script_shown <- local({ wd <- normalizePath(getwd()); p <- file.path(.pipeline_dir, "rnaseq_pipeline.R")
  if (startsWith(p, paste0(wd, "/"))) substring(p, nchar(wd) + 2) else p })     # relative to the working folder when possible
.state$command <- paste("Rscript", .script_shown, paste(vapply(argv, quote_arg, ""), collapse = " "))

# ---- packages ----------------------------------------------------------------
need <- c("edgeR", "limma", "ggplot2", "ggrepel", "pheatmap", "matrixStats", "jsonlite",
          if (opt$method == "deseq2" && any(c("qc", "de") %in% split_list(opt$steps))) "DESeq2",
          if ((any(tolower(split_list(opt$genesets)) != "none") || nzchar(opt$msigdb)) && "enrich" %in% split_list(opt$steps)) "fgsea")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) die("missing R packages: ", paste(miss, collapse = ", "), ". Install them (see README, 'Installation') or run --check.")
suppressPackageStartupMessages({ library(ggplot2) })
set.seed(opt$seed)

# ---- dry run: check everything, write nothing -------------------------------------------
if (opt$dry_run) {
  say("Dry run: checking inputs and design; nothing is written.")
  prep <- prepare_inputs(opt)
  keep <- filter_genes(prep, opt)
  cat(plan_text(prep, keep, opt), sep = "\n")
  if (length(.state$notes)) cat("Notes:\n", paste0("  - ", .state$notes, "\n"), sep = "")
  say("Dry run OK.")
  if (!interactive()) quit(save = "no", status = 0)
}

# ---- output folder, log, config ------------------------------------------------------------
steps <- split_list(opt$steps)
if ("qc" %in% steps && dir.exists(file.path(opt$outdir, "checkpoints")) && !opt$force)
  die("the output folder ", opt$outdir, " already holds results. Use --force to overwrite, another --outdir, or --steps to rerun later steps only.")
if (!"qc" %in% steps && !dir.exists(opt$outdir)) die("--outdir ", opt$outdir, " does not exist; the first step (qc) must run before ", paste(steps, collapse = ","), ".")
dir.create(file.path(opt$outdir, "logs"), recursive = TRUE, showWarnings = FALSE)
.state$log_file <- file.path(opt$outdir, "logs", "pipeline.log")
cat("\n", file = .state$log_file, append = TRUE)
if (!opt$quiet) ui_box(c(
  .col(paste0("rnaseq_pipeline ", PIPELINE_VERSION, "  ", .sym("dot"), "  RNA-Seq counts to differential expression, GSEA and report"), "1;36"),
  paste0("R ", R.version$major, ".", R.version$minor, "  |  host ", Sys.info()[["nodename"]], "  |  threads ", opt$threads,
         if (nzchar(Sys.getenv("SLURM_JOB_ID"))) paste0("  |  SLURM job ", Sys.getenv("SLURM_JOB_ID")) else ""),
  paste0("Method   ", opt$method, "     Steps   ", paste(steps, collapse = " > ")),
  paste0("Output   ", normalizePath(opt$outdir))))
log_line("INFO", "rnaseq_pipeline ", PIPELINE_VERSION, " | ", R.version.string, " | host ", Sys.info()[["nodename"]], " | threads ", opt$threads, .screen = !.ui$fancy)
say("Command: ", .state$command)
log_line("INFO", "Steps: ", paste(steps, collapse = " -> "), " | output: ", normalizePath(opt$outdir), .screen = !.ui$fancy)
write_config_used(opt)
write_manifest("running")

# ---- run the steps -------------------------------------------------------------------------
run_all <- function() {
  qc <- if ("qc" %in% steps) run_qc(opt) else load_checkpoint("qc", steps[1])
  de <- if ("de" %in% steps) run_de(qc, opt) else if (any(c("enrich", "report") %in% steps)) load_checkpoint("de", steps[steps != "qc"][1])
  en <- if ("enrich" %in% steps) run_enrich(qc, de, opt) else if ("report" %in% steps) {
    f <- file.path(opt$outdir, "checkpoints", "enrich.rds"); if (file.exists(f)) readRDS(f) else list(gsea = NULL, ora = NULL, figs = list()) }
  if ("report" %in% steps) run_report(qc, de, en, opt)
  invisible(TRUE)
}
ok <- withCallingHandlers(
  tryCatch(run_all(), error = function(e) {
    log_line("ERROR", "unexpected error: ", conditionMessage(e))
    log_line("ERROR", "call: ", paste(deparse(conditionCall(e)), collapse = " "))
    write_manifest(status = "failed", error = conditionMessage(e))
    message("\nThe run stopped with an unexpected error; details in ", .state$log_file)
    ui_box(c(.col(paste(.sym("err"), "Unexpected error (exit code 2)"), "1;31"), paste("Log:", .state$log_file),
             "Please send the log and logs/run_manifest.json to your support contact."), col = "31")
    if (!interactive()) quit(save = "no", status = 2) else stop(e)
  }),
  warning = function(w) {             # R warnings are logged with the step and the function that raised them
    cl <- conditionCall(w); fn <- if (!is.null(cl)) paste0(deparse(cl[[1]])[1], "(): ") else ""
    log_line("WARN", "[", .state$current_step %||% "setup", "] ", fn, conditionMessage(w)); invokeRestart("muffleWarning") })

writeLines(utils::capture.output(utils::sessionInfo()), file.path(opt$outdir, "logs", "sessionInfo.txt"))
m <- write_manifest(status = "success")
log_line("INFO", "Done in ", m$runtime_min, " min. Results: ", normalizePath(opt$outdir), .screen = !.ui$fancy)
if (length(.state$notes)) log_line("INFO", length(.state$notes), " note(s) for this run are listed in the report and in logs/pipeline.log", .screen = !.ui$fancy)
if (!opt$quiet) {
  reports <- list.files(opt$outdir, pattern = "^report\\.(html|docx|pdf)$")
  ui_box(c(.col(paste(.sym("ok"), "Finished successfully"), "1;32"),
           paste0("Run time   ", m$runtime_min, " min   (", paste(names(.state$step_times), paste0(round(unlist(.state$step_times) * 60), " s"), collapse = " | "), ")"),
           paste0("Results    ", normalizePath(opt$outdir)),
           paste0("Report     ", if (length(reports)) paste(reports, collapse = ", ") else "not requested"),
           paste0("Notes      ", length(.state$notes), if (length(.state$notes)) " (listed in the report and logs/pipeline.log)" else "")), col = "32")
}
