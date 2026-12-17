#!/usr/bin/env Rscript
# =============================================================================
# validate_install.R: check rnaseq_pipeline on THIS computer with the three
# test datasets in test_data/, and compare the results with the reference run.
#
# Run from the repository folder (or from anywhere, with the path to this script):
#   Rscript tests/validate_install.R              # 3 analyses, about 5-10 min
#   Rscript tests/validate_install.R --with-tests # + the test suite (about 6 min more)
#   Rscript tests/validate_install.R --threads 4 --outdir /scratch/validation
#
# Output: validation/<date_time>/ (or --outdir) with one folder per analysis, and
#   validation_report.txt / .csv: platform, versions, run time, numbers found
#   versus reference, PASS or FAIL for each analysis.
# Exit status 0 if everything passed, 1 otherwise.
# For research use only. Not validated for clinical or diagnostic use.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a
args <- if (exists("cli_args", envir = globalenv())) get("cli_args", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
with_tests <- "--with-tests" %in% args
threads <- if ("--threads" %in% args) args[which(args == "--threads") + 1] else "0"
root <- local({   # the repository folder: the parent of this script's folder
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else normalizePath(".")
})
pipe <- file.path(root, "rnaseq_pipeline.R")
if (!file.exists(pipe)) stop("rnaseq_pipeline.R not found in ", root, ". Run: Rscript tests/validate_install.R from the repository folder.")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
stamp <- format(Sys.time(), "%Y%m%d_%H%M")
vdir <- if ("--outdir" %in% args) args[which(args == "--outdir") + 1] else file.path("validation", stamp)
dir.create(vdir, recursive = TRUE, showWarnings = FALSE)
logf <- file.path(vdir, "validation_log.txt")
# Screen display: colours and symbols in an interactive terminal only (NO_COLOR=1 switches them off);
# the log and the report files stay plain text.
options(width = 160)                 # keep the results table on one line per row
fancy <- (isatty(stdout()) || (interactive() && identical(Sys.getenv("RSTUDIO"), "1"))) &&
  !nzchar(Sys.getenv("NO_COLOR")) && !identical(Sys.getenv("TERM"), "dumb")
utf8 <- isTRUE(l10n_info()[["UTF-8"]])
col <- function(x, code) if (fancy) paste0("\033[", code, "m", x, "\033[0m") else x
sym_ok <- if (utf8) "\u2714" else "v"; sym_err <- if (utf8) "\u2716" else "x"
say <- function(...) {
  m <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", ...)
  cat(gsub("\033\\[[0-9;]*m", "", m), "\n", file = logf, append = TRUE)
  if (fancy) {
    m <- sub("^([0-9:]+)", col("\\1", "90"), m)
    m <- gsub("\\bPASS\\b", col(paste(sym_ok, "PASS"), "1;32"), m)
    m <- gsub("\\bFAIL\\b", col(paste(sym_err, "FAIL"), "1;31"), m)
  }
  cat(m, "\n")
}

# Reference results: rnaseq_pipeline 1.0.0, Linux, R 4.4.3, DESeq2 1.46, edgeR 4.4, limma 3.62 (14 Dec 2026).
# Other package versions can change the counts slightly: a difference up to 5% passes.
REF <- data.frame(
  analysis = c("paired", "multigroup", "multigroup", "qc"),
  contrast = c("Tumor vs Normal", "LargeCell_NOS vs Adenocarcinoma", "Squamous vs Adenocarcinoma", "Tumor vs Normal"),
  up = c(1163, 1446, 2058, 718), down = c(1727, 701, 1894, 912), stringsAsFactors = FALSE)
TOL <- 0.05

run <- function(a, out) {
  t0 <- Sys.time()
  res <- suppressWarnings(system2(rscript, c(shQuote(pipe), vapply(a, shQuote, "")), stdout = out, stderr = out))
  list(status = if (is.null(res) || identical(res, 0L) || identical(res, 0)) 0L else as.integer(res),
       min = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
}

say("rnaseq_pipeline validation on ", Sys.info()[["sysname"]], " ", Sys.info()[["release"]], ", host ", Sys.info()[["nodename"]])
say(R.version.string, "; cores: ", parallel::detectCores(), "; folder: ", normalizePath(vdir))
chk <- suppressWarnings(system2(rscript, c(shQuote(pipe), "--check"), stdout = TRUE, stderr = TRUE))
writeLines(chk, file.path(vdir, "check.txt"))
if (!is.null(attr(chk, "status")) && attr(chk, "status") != 0) { say("FAIL: required packages missing; see ", file.path(vdir, "check.txt")); quit(save = "no", status = 1) }
say("Packages and Quarto: see check.txt")

rows <- list()
for (a in c("paired", "multigroup", "qc")) {
  out <- file.path(vdir, a)
  say(col(sprintf("[%d/3] Running %s", match(a, c("paired", "multigroup", "qc")), a), "1;36"), " (config/example_", a, ".yaml) ...")
  r <- run(c("--config", file.path(root, "config", paste0("example_", a, ".yaml")), "--outdir", out, "--threads", threads,
             "--report", "auto", "--formats", "html"), file.path(vdir, paste0(a, "_console.txt")))
  sf <- file.path(out, "summary", "de_summary.csv")
  ref <- REF[REF$analysis == a, ]
  if (r$status != 0 || !file.exists(sf)) {
    say("  FAIL: the run stopped (exit ", r$status, "); see ", file.path(vdir, paste0(a, "_console.txt")), " and ", file.path(out, "logs", "pipeline.log"))
    rows[[length(rows) + 1]] <- data.frame(analysis = a, contrast = ref$contrast, up = NA, down = NA, ref_up = ref$up, ref_down = ref$down, minutes = r$min, result = "FAIL")
    next
  }
  s <- read.csv(sf)
  for (i in seq_len(nrow(ref))) {
    k <- match(ref$contrast[i], s$contrast)
    up <- s$up[k]; dn <- s$down[k]
    ok <- !is.na(k) && abs(up - ref$up[i]) <= TOL * ref$up[i] && abs(dn - ref$down[i]) <= TOL * ref$down[i]
    rows[[length(rows) + 1]] <- data.frame(analysis = a, contrast = ref$contrast[i], up = up, down = dn, ref_up = ref$up[i], ref_down = ref$down[i],
                                           minutes = r$min, result = if (ok) "PASS" else "FAIL")
    say(sprintf("  %-34s up %5s (ref %5d)  down %5s (ref %5d)  %s  [%.1f min]", ref$contrast[i], up, ref$up[i], dn, ref$down[i], if (ok) "PASS" else "FAIL", r$min))
  }
  rep <- list.files(out, pattern = "^report\\.(html|pdf|docx)$")
  say("  report: ", if (length(rep)) paste(rep, collapse = ", ") else "none")
}
tab <- do.call(rbind, rows)

test_line <- "not run (add --with-tests)"
if (with_tests) {
  say("Running the test suite (tests/run_tests.R) ...")
  t0 <- Sys.time()
  tout <- suppressWarnings(system2(rscript, shQuote(file.path(root, "tests", "run_tests.R")), stdout = TRUE, stderr = TRUE))
  writeLines(tout, file.path(vdir, "test_suite.txt"))
  test_line <- paste0(grep("tests passed", tout, value = TRUE)[1] %||% "test suite did not finish", " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  say("  ", test_line)
}

pk <- c("DESeq2", "edgeR", "limma", "fgsea", "ggplot2")
ver <- vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "-", "")
all_ok <- all(tab$result == "PASS") && (!with_tests || grepl("^([0-9]+) of \\1 tests passed", test_line))
rep <- c("rnaseq_pipeline validation report", strrep("=", 34),
         paste("Date        :", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
         paste("Computer    :", Sys.info()[["nodename"]], "|", Sys.info()[["sysname"]], Sys.info()[["release"]], "|", R.version$platform),
         paste("R           :", R.version.string, "| cores:", parallel::detectCores(), "| threads used:", threads),
         paste("Packages    :", paste(pk, ver, collapse = ", ")),
         paste("SLURM job   :", if (nzchar(Sys.getenv("SLURM_JOB_ID"))) Sys.getenv("SLURM_JOB_ID") else "no"),
         paste("Container   :", if (nzchar(Sys.getenv("APPTAINER_CONTAINER"))) Sys.getenv("APPTAINER_CONTAINER") else if (file.exists("/.dockerenv")) "docker" else "no"), "",
         "Analyses (significant genes; PASS = within 5% of the reference run):",
         utils::capture.output(print(tab, row.names = FALSE)), "",
         paste("Test suite  :", test_line), "",
         paste("OVERALL     :", if (all_ok) "PASS" else "FAIL"))
writeLines(rep, file.path(vdir, "validation_report.txt"))
utils::write.csv(cbind(tab, R = R.version.string, platform = R.version$platform, host = Sys.info()[["nodename"]]), file.path(vdir, "validation_report.csv"), row.names = FALSE)
cat("\n", paste(rep, collapse = "\n"), "\n\nReport: ", normalizePath(file.path(vdir, "validation_report.txt")), "\n", sep = "")
if (fancy) {
  n_ok <- sum(tab$result == "PASS")
  msg <- if (all_ok) paste(sym_ok, sprintf("OVERALL: PASS  -  %d of %d comparisons match the reference: ready to analyse your own data", n_ok, nrow(tab)))
         else paste(sym_err, sprintf("OVERALL: FAIL  -  %d of %d comparisons match; see validation_log.txt and the console files", n_ok, nrow(tab)))
  bar <- strrep(if (utf8) "\u2501" else "=", nchar(msg) + 2)
  cat("\n", col(bar, if (all_ok) "32" else "31"), "\n ", col(msg, if (all_ok) "1;32" else "1;31"), "\n", col(bar, if (all_ok) "32" else "31"), "\n", sep = "")
}
if (!interactive()) quit(save = "no", status = if (all_ok) 0 else 1)
