# =============================================================================
# utils.R: logging, errors, small helpers, run manifest
# Part of rnaseq_pipeline (see ../rnaseq_pipeline.R and ../README.md)
# =============================================================================

.state <- new.env()                  # run-wide state: log file, notes, timers
.state$notes <- character()
.state$log_file <- NULL
.state$quiet <- FALSE
.state$t0 <- Sys.time()
.state$step_times <- list()

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

# ---- terminal display --------------------------------------------------------------------------
# Colours, symbols, boxes and a step progress bar, on screen only and only in an interactive
# terminal (or the RStudio console). The log file, SLURM output files and piped output stay plain
# text. Switch off with the environment variable NO_COLOR=1 (or RNASEQ_PLAIN=1).
.ui <- local({
  off  <- nzchar(Sys.getenv("NO_COLOR")) || nzchar(Sys.getenv("RNASEQ_PLAIN")) || identical(Sys.getenv("TERM"), "dumb")
  term <- isatty(stderr()) || (interactive() && identical(Sys.getenv("RSTUDIO"), "1"))
  list(fancy = term && !off, utf8 = isTRUE(l10n_info()[["UTF-8"]]))
})
.col   <- function(x, code) if (.ui$fancy) paste0("\033[", code, "m", x, "\033[0m") else x
.plain <- function(x) gsub("\033\\[[0-9;]*m", "", x)
.sym <- function(name) {
  u <- .ui$utf8
  switch(name, ok = if (u) "✔" else "v", err = if (u) "✖" else "x", bullet = if (u) "•" else "*",
         rule = if (u) "─" else "-", full = if (u) "█" else "#", empty = if (u) "░" else ".",
         dot = if (u) "·" else "-", "!")
}
ui_box <- function(lines, col = "36") {             # a framed panel; lines may contain colours
  if (!.ui$fancy) return(invisible(NULL))
  u <- .ui$utf8
  h <- if (u) "─" else "-"; v <- if (u) "│" else "|"
  corner <- if (u) c("╭", "╮", "╰", "╯") else rep("+", 4)
  w <- max(nchar(.plain(lines), type = "width")) + 2
  body <- vapply(lines, function(l) paste0(.col(v, col), " ", l, strrep(" ", w - 1 - nchar(.plain(l), type = "width")), .col(v, col)), "")
  message(paste(c(.col(paste0(corner[1], strrep(h, w), corner[2]), col), body,
                   .col(paste0(corner[3], strrep(h, w), corner[4]), col)), collapse = "\n"))
}
ui_progress <- function(k, n, step) {               # "── Step 2/4: de  ██████░░░░  25%"
  if (!.ui$fancy || .state$quiet) return(invisible(NULL))
  width <- 20; done <- round(width * (k - 1) / n)
  bar <- paste0(.col(strrep(.sym("full"), done), "32"), .col(strrep(.sym("empty"), width - done), "90"))
  message("\n", .col(strrep(.sym("rule"), 2), "36"), " ", .col(sprintf("Step %d/%d: %s", k, n, step), "1;36"), "  ", bar,
          sprintf("  %3d%%", round(100 * (k - 1) / n)))
}

log_line <- function(level, ..., .screen = TRUE) {
  msg <- paste0(...)
  line <- sprintf("%s [%-5s] %s", .stamp(), level, msg)
  if (!is.null(.state$log_file)) cat(line, "\n", file = .state$log_file, append = TRUE, sep = "")
  if (.screen && !(.state$quiet && level == "INFO")) {
    if (.ui$fancy) {
      s <- switch(level, ERROR = c(.sym("err"), "1;31"), WARN = c("!", "33"), NOTE = c("!", "33"), c(.sym("bullet"), "36"))
      shown <- switch(level, ERROR = .col(msg, "1;31"), WARN = .col(msg, "33"), NOTE = .col(msg, "33"), msg)
      message(.col(format(Sys.time(), "%H:%M:%S"), "90"), " ", .col(s[1], s[2]), " ", shown)
    } else message(line)
  }
  invisible(line)
}
say  <- function(...) log_line("INFO", ...)
result <- function(...) {                     # a key result: plain in the log, highlighted on screen
  if (.ui$fancy && !.state$quiet) { log_line("INFO", ..., .screen = FALSE)
    message(.col(format(Sys.time(), "%H:%M:%S"), "90"), " ", .col(paste0(.sym("ok"), " ", trimws(paste0(...))), "1;32"))
  } else say(...)
}
note <- function(...) {                       # a caveat that also goes into the report
  msg <- paste0(...)
  .state$notes <- c(.state$notes, msg)
  log_line("NOTE", msg)
}

# Stop with a clear message. Exit status 1 = problem with the inputs or options.
die <- function(..., status = 1) {
  msg <- paste0(...)
  log_line("ERROR", msg)
  ui_box(c(.col(paste(.sym("err"), "The run stopped: a problem with the inputs or options (exit code 1)"), "1;31"),
           "Read the message above; it names what to change.",
           if (!is.null(.state$log_file)) paste("Log:", .state$log_file) else "Options: Rscript rnaseq_pipeline.R --help"), col = "31")
  if (exists("write_manifest", mode = "function") && !is.null(.state$opt))
    try(write_manifest(status = "failed", error = msg), silent = TRUE)
  if (interactive()) stop(msg, call. = FALSE)
  quit(save = "no", status = status)
}

step_timer <- function(step, start = TRUE) {
  if (start) {
    .state$step_start <- Sys.time(); .state$current_step <- step
    k <- match(step, .state$steps_run %||% step); n <- length(.state$steps_run %||% step)
    ui_progress(if (is.na(k)) 1 else k, n, step)
    log_line("INFO", "==== Step '", step, "' started ====", .screen = !.ui$fancy)
  } else {
    mins <- round(as.numeric(difftime(Sys.time(), .state$step_start, units = "mins")), 2)
    .state$step_times[[step]] <- mins
    log_line("INFO", "==== Step '", step, "' finished in ", mins, " min ====", .screen = !.ui$fancy)
    secs <- round(as.numeric(difftime(Sys.time(), .state$step_start, units = "secs")))
    if (.ui$fancy && !.state$quiet) message(.col(paste(.sym("ok"), step), "1;32"), .col(paste0("  done in ", secs, " s"), "90"))
  }
}

split_list <- function(x) {
  if (is.null(x) || !length(x)) return(character())
  x <- unlist(strsplit(paste(x, collapse = ","), ","))
  x <- trimws(x); x[nzchar(x)]
}

safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

md5 <- function(f) if (file.exists(f) && !dir.exists(f)) unname(tools::md5sum(f)) else NA_character_

pkg_version <- function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_

out_path <- function(...) file.path(.state$opt$outdir, ...)

ensure_dir <- function(...) { d <- out_path(...); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

save_checkpoint <- function(obj, step) {
  ensure_dir("checkpoints")
  f <- out_path("checkpoints", paste0(step, ".rds"))
  saveRDS(obj, f)
  say("Checkpoint written: ", f)
}
load_checkpoint <- function(step, needed_by) {
  f <- out_path("checkpoints", paste0(step, ".rds"))
  if (!file.exists(f))
    die("step '", needed_by, "' needs the results of step '", step, "', but ", f, " does not exist.\n",
        "  Run step '", step, "' first (e.g. --steps ", step, ",", needed_by, ") with the same --outdir.")
  say("Checkpoint read: ", f)
  readRDS(f)
}

# The run manifest: everything needed to trace and repeat a run.
write_manifest <- function(status = "running", error = NULL) {
  opt <- .state$opt
  if (is.null(opt$outdir) || !dir.exists(opt$outdir)) return(invisible(NULL))
  ensure_dir("logs")
  inputs <- unique(Filter(function(f) nzchar(f) && file.exists(f),
                          c(opt$counts, opt$samples, opt$annotation, vapply(.state$genesets %||% list(), `[[`, "", "file"), opt$config,
                            if (nzchar(opt$exclude_samples %||% "") && startsWith(opt$exclude_samples, "@")) substring(opt$exclude_samples, 2))))
  outs <- list.files(opt$outdir, recursive = TRUE, full.names = TRUE)
  outs <- outs[!grepl("(^|/)(logs/run_manifest\\.json|\\.quarto/)", outs)]
  pk <- c("DESeq2", "edgeR", "limma", "apeglm", "ashr", "fgsea", "msigdbr", "BiocParallel", "ggplot2", "ggrepel", "pheatmap",
          "matrixStats", "jsonlite", "yaml")
  slurm <- Sys.getenv(c("SLURM_JOB_ID", "SLURM_ARRAY_TASK_ID", "SLURM_CPUS_PER_TASK", "SLURM_JOB_PARTITION", "SLURM_SUBMIT_DIR"))
  m <- list(
    pipeline = "rnaseq_pipeline", version = PIPELINE_VERSION, status = status, error = error,
    started = format(.state$t0, "%Y-%m-%d %H:%M:%S %Z"), finished = .stamp(),
    runtime_min = round(as.numeric(difftime(Sys.time(), .state$t0, units = "mins")), 2),
    steps_run = .state$steps_run, step_minutes = .state$step_times,
    command = .state$command, working_directory = getwd(),
    host = unname(Sys.info()[["nodename"]]), platform = R.version$platform, os = utils::sessionInfo()$running,
    r_version = R.version.string, packages = as.list(setNames(vapply(pk, pkg_version, ""), pk)),
    container = list(apptainer = Sys.getenv("APPTAINER_CONTAINER"), singularity = Sys.getenv("SINGULARITY_CONTAINER"),
                     docker = file.exists("/.dockerenv")),
    slurm = as.list(slurm[nzchar(slurm)]),
    options = opt[order(names(opt))],
    gene_sets = .state$genesets,
    inputs = lapply(inputs, function(f) list(path = f, bytes = file.size(f), md5 = md5(f))),
    outputs = lapply(outs, function(f) list(path = if (startsWith(f, opt$outdir)) sub("^/", "", substring(f, nchar(opt$outdir) + 1)) else f,
                                            bytes = file.size(f), md5 = md5(f))),
    notes = .state$notes)
  if (requireNamespace("jsonlite", quietly = TRUE))
    writeLines(jsonlite::toJSON(m, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null"),
               out_path("logs", "run_manifest.json"))
  invisible(m)
}
