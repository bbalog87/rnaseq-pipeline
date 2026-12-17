#!/usr/bin/env Rscript
# =============================================================================
# run_public_data.R: run rnaseq_pipeline on the public RNA-Seq count data in
# test_data/ with every method, and compare the methods.
#
#   GSE87340      lung adenocarcinoma vs matched normal lung, 27 pairs (paired design)
#   GSE81089      199 NSCLC tumours, large cell and squamous vs adenocarcinoma,
#                 adjusted for sex (several contrasts, a covariate, gene annotation)
#   QC example    derived from GSE87340 with known quality problems corrected:
#                 tumour vs normal, paired and adjusted for batch
#
# Each dataset is run with DESeq2, edgeR and limma-voom, with Hallmark GSEA and ORA
# and a report. The script then compares the methods (overlap of significant genes
# and of enriched gene sets) and writes a summary page with links to every report.
#
# Run from the repository folder (or from anywhere, with the path to this script):
#   Rscript tests/run_public_data.R
#   Rscript tests/run_public_data.R --threads 8 --out my_test
#   Rscript tests/run_public_data.R --methods limma --datasets paired
# Options:
#   --data PATH       folder with the public files (default: test_data/ of the repository)
#   --out PATH        output folder (default: public_data_runs/<date_time>)
#   --threads N       threads per analysis (default: up to 8 cores)
#   --methods LIST    deseq2,edger,limma (default: all three)
#   --datasets LIST   paired,multigroup,qc (default: all three)
#   --formats LIST    report formats: html,docx,pdf (default: html)
#
# Output (in --out):
#   <dataset>_<method>/            one full pipeline run each (report.html, tables, figures, logs)
#   public_data_summary.csv        significant genes per dataset, contrast and method
#   method_agreement.csv           overlap of significant genes and gene sets between methods
#   public_data_summary.html       one page with both tables and links to every report
# Exit status 0 if every run finished, 1 otherwise.
# For research use only. Not validated for clinical or diagnostic use.
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a
args <- if (exists("cli_args", envir = globalenv())) get("cli_args", envir = globalenv()) else commandArgs(trailingOnly = TRUE)
arg <- function(name, default) { k <- which(args == name); if (length(k) && k < length(args)) args[k + 1] else default }
split <- function(x) trimws(unlist(strsplit(x, ",")))

# ---- locate the pipeline (this script is in tests/) -------------------------------------------
here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("tests/run_public_data.R")) normalizePath("tests") else normalizePath(".")
})
pipe <- normalizePath(file.path(here, "..", "rnaseq_pipeline.R"), mustWork = FALSE)
if (!file.exists(pipe)) stop("cannot find rnaseq_pipeline.R next to this script's folder (", pipe, ")")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

if ("--help" %in% args || "-h" %in% args) {
  h <- readLines(file.path(here, "run_public_data.R"), n = 40)
  cat(sub("^# ?", "", h[grepl("^#", h) & !grepl("^#!", h)]), sep = "\n"); quit(save = "no", status = 0)
}

data_dir <- arg("--data", file.path(dirname(here), "test_data"))
methods  <- split(arg("--methods", "deseq2,edger,limma"))
datasets <- split(arg("--datasets", "paired,multigroup,qc"))
formats  <- arg("--formats", "html")
threads  <- arg("--threads", as.character(max(1, min(8, parallel::detectCores(), na.rm = TRUE))))
out_root <- arg("--out", file.path("public_data_runs", format(Sys.time(), "%Y%m%d_%H%M")))
bad <- c(setdiff(methods, c("deseq2", "edger", "limma")), setdiff(datasets, c("paired", "multigroup", "qc")))
if (length(bad)) stop("unknown method or dataset: ", paste(bad, collapse = ", "), " (see --help)")

# ---- screen display (plain text in files and when piped; NO_COLOR=1 switches colours off) -----
fancy <- (isatty(stdout()) || (interactive() && identical(Sys.getenv("RSTUDIO"), "1"))) &&
  !nzchar(Sys.getenv("NO_COLOR")) && !identical(Sys.getenv("TERM"), "dumb")
utf8 <- isTRUE(l10n_info()[["UTF-8"]])
col <- function(x, code) if (fancy) paste0("\033[", code, "m", x, "\033[0m") else x
S <- list(ok = if (utf8) "✔" else "v", err = if (utf8) "✖" else "x", full = if (utf8) "█" else "#",
          empty = if (utf8) "░" else ".", rule = if (utf8) "━" else "=")
options(width = 160)

# ---- inputs: check the data folder ------------------------------------------------------------
if (!dir.exists(data_dir)) stop("the data folder '", data_dir, "' does not exist. Give it with --data PATH.")
data_dir <- normalizePath(data_dir)
F <- function(...) file.path(data_dir, ...)
need <- list(
  paired       = c("GSE87340_LUAD_paired_counts.tsv.gz", "GSE87340_LUAD_paired_samples.csv"),
  multigroup   = c("GSE81089_NSCLC_counts.tsv.gz", "GSE81089_NSCLC_samples.csv", "GSE81089_gene_annotation.csv"),
  qc           = c("qc_example_counts.tsv.gz", "qc_example_samples.csv"))
gmt <- file.path(dirname(here), "genesets", "MSigDB_Hallmark_v7.5.1_symbols.gmt")
missing <- c(if (!file.exists(gmt)) basename(gmt), unlist(lapply(datasets, function(d) need[[d]][!file.exists(F(need[[d]]))])))
if (length(missing)) stop("not found in ", data_dir, ": ", paste(missing, collapse = ", "),
                          "\n  Give the data folder with --data PATH.")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
out_root <- normalizePath(out_root)
logf <- file.path(out_root, "public_data_log.txt")
say <- function(...) {
  m <- paste0(format(Sys.time(), "%H:%M:%S"), "  ", ...)
  cat(gsub("\033\\[[0-9;]*m", "", m), "\n", file = logf, append = TRUE)
  cat(if (fancy) sub("^([0-9:]+)", col("\\1", "90"), m) else m, "\n")
}

# ---- the analyses -----------------------------------------------------------------------------
design <- list(
  paired = list(title = "GSE87340: lung adenocarcinoma vs matched normal lung (paired)",
                args = c("--counts", F(need$paired[1]), "--samples", F(need$paired[2]), "--group", "tissue",
                         "--reference", "Normal", "--test", "Tumor", "--pair-by", "patient")),
  multigroup = list(title = "GSE81089: NSCLC histologies vs adenocarcinoma, adjusted for sex",
                    args = c("--counts", F(need$multigroup[1]), "--samples", F(need$multigroup[2]), "--annotation", F(need$multigroup[3]),
                             "--sample-filter", "tissue == 'Tumor'", "--group", "histology", "--reference", "Adenocarcinoma",
                             "--contrasts", "all", "--covariates", "sex")),
  qc = list(title = "QC example: tumour vs normal, paired, adjusted for batch",
            args = c("--counts", F(need$qc[1]), "--samples", F(need$qc[2]), "--group", "tissue",
                               "--reference", "Normal", "--test", "Tumor", "--pair-by", "patient", "--covariates", "batch")))
mlabel <- c(deseq2 = "DESeq2", edger = "edgeR", limma = "limma-voom")
runs <- expand.grid(method = methods, dataset = datasets, stringsAsFactors = FALSE)[, c("dataset", "method")]
N <- nrow(runs)

if (fancy) cat("\n", col(strrep(S$rule, 78), "36"), "\n ", col("rnaseq_pipeline on public data", "1;36"),
               "\n ", sprintf("%d datasets x %d methods = %d runs  |  threads %s  |  R %s.%s", length(datasets), length(methods), N, threads,
                              R.version$major, R.version$minor), "\n ", "Data    ", data_dir, "\n ", "Output  ", out_root, "\n",
               col(strrep(S$rule, 78), "36"), "\n\n", sep = "")
say("rnaseq_pipeline public-data test: ", N, " runs (", paste(datasets, collapse = ", "), " x ", paste(methods, collapse = ", "), ")")
say("data: ", data_dir, " | output: ", out_root, " | threads: ", threads)

rows <- list(); status <- character(N); t_all <- Sys.time()
for (i in seq_len(N)) {
  d <- runs$dataset[i]; m <- runs$method[i]; out <- file.path(out_root, paste0(d, "_", m))
  bar <- if (fancy) paste0(" ", col(strrep(S$full, round(20 * (i - 1) / N)), "32"), col(strrep(S$empty, 20 - round(20 * (i - 1) / N)), "90")) else ""
  say(col(sprintf("[%d/%d] %s with %s", i, N, d, mlabel[[m]]), "1;36"), bar)
  t0 <- Sys.time()
  a <- c(design[[d]]$args, "--method", m, "--genesets", gmt, "--ora", "--title", paste0(design[[d]]$title, ", ", mlabel[[m]]),
         "--outdir", out, "--threads", threads, "--report", "auto", "--formats", formats, "--force")
  res <- suppressWarnings(system2(rscript, c(shQuote(pipe), vapply(a, shQuote, "")), stdout = file.path(out_root, paste0(d, "_", m, "_console.txt")),
                                  stderr = file.path(out_root, paste0(d, "_", m, "_console.txt"))))
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  sf <- file.path(out, "summary", "de_summary.csv")
  if (!identical(as.integer(res %||% 0L), 0L) || !file.exists(sf)) {
    status[i] <- "FAIL"
    say("   ", col(paste(S$err, "FAIL"), "1;31"), " (exit ", res, "): see ", paste0(d, "_", m, "_console.txt"), " and ", file.path(basename(out), "logs", "pipeline.log"))
    next
  }
  status[i] <- "OK"
  s <- read.csv(sf, stringsAsFactors = FALSE)
  for (k in seq_len(nrow(s))) {
    say("   ", col(S$ok, "1;32"), sprintf(" %-34s %5d up  %5d down  of %6d genes", s$contrast[k], s$up[k], s$down[k], s$genes_tested[k]),
        col(sprintf("  [%.1f min]", mins), "90"))
    rows[[length(rows) + 1]] <- data.frame(dataset = d, method = m, contrast = s$contrast[k], samples = s$samples_numerator[k] + s$samples_denominator[k],
                                           genes_tested = s$genes_tested[k], up = s$up[k], down = s$down[k], minutes = mins,
                                           report = file.path(basename(out), list.files(out, pattern = "^report\\.html$")[1] %||% ""))
  }
}
tab <- if (length(rows)) do.call(rbind, rows) else data.frame()
if (nrow(tab)) write.csv(tab, file.path(out_root, "public_data_summary.csv"), row.names = FALSE)

# ---- agreement between methods: significant genes and enriched gene sets -----------------------
read_sig <- function(d, m, contrast, what) {
  dir <- file.path(out_root, paste0(d, "_", m), "contrasts", gsub("[^A-Za-z0-9._-]+", "_", contrast), "tables")
  if (what == "genes") { f <- file.path(dir, "de_results.csv"); if (!file.exists(f)) return(NULL)
    x <- read.csv(f, stringsAsFactors = FALSE); return(x$gene_id[x$significant %in% TRUE]) }
  f <- list.files(dir, pattern = "^gsea_.*\\.csv$", full.names = TRUE); if (!length(f)) return(NULL)
  x <- read.csv(f[1], stringsAsFactors = FALSE); x$pathway[!is.na(x$padj) & x$padj < 0.05]
}
agree <- list()
if (nrow(tab) && length(methods) > 1) for (d in unique(tab$dataset)) for (cn in unique(tab$contrast[tab$dataset == d])) {
  ms <- intersect(methods, tab$method[tab$dataset == d & tab$contrast == cn])
  if (length(ms) < 2) next
  for (what in c("genes", "gene sets")) {
    sets <- setNames(lapply(ms, read_sig, d = d, contrast = cn, what = what), ms)
    if (any(vapply(sets, is.null, TRUE))) next
    all_m <- Reduce(intersect, sets); any_m <- Reduce(union, sets)
    pw <- combn(ms, 2, function(p) sprintf("%s-%s %.0f%%", p[1], p[2], 100 * length(intersect(sets[[p[1]]], sets[[p[2]]])) /
                                            max(1, length(union(sets[[p[1]]], sets[[p[2]]])))))
    agree[[length(agree) + 1]] <- data.frame(dataset = d, contrast = cn, compared = what,
      per_method = paste(sprintf("%s %d", ms, lengths(sets)), collapse = ", "), found_by_all = length(all_m), found_by_any = length(any_m),
      agreement_pct = round(100 * length(all_m) / max(1, length(any_m)), 1), pairwise_overlap = paste(pw, collapse = "; "))
  }
}
agr <- if (length(agree)) do.call(rbind, agree) else data.frame()
if (nrow(agr)) write.csv(agr, file.path(out_root, "method_agreement.csv"), row.names = FALSE)

# ---- summary page (plain HTML, opens in any browser) -------------------------------------------
esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
html_table <- function(df, link_col = NULL) {
  if (!nrow(df)) return("<p>No results.</p>")
  head <- paste0("<tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>")
  body <- apply(df, 1, function(r) paste0("<tr>", paste0(vapply(names(df), function(n) {
    v <- trimws(as.character(r[[n]]))
    if (!is.null(link_col) && n == link_col && nzchar(v)) paste0("<td><a href=\"", esc(v), "\">open report</a></td>") else paste0("<td>", esc(v), "</td>")
  }, ""), collapse = ""), "</tr>"))
  paste0("<table>", head, paste(body, collapse = ""), "</table>")
}
pk <- c("DESeq2", "edgeR", "limma", "fgsea")
ver <- vapply(pk, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "-", "")
html <- c("<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>rnaseq_pipeline: public data test</title><style>",
  "body{font-family:Arial,Helvetica,sans-serif;margin:32px;color:#222;max-width:1200px}h1{color:#0072B2;font-size:26px}h2{font-size:19px;margin-top:28px}",
  "table{border-collapse:collapse;font-size:14px;margin:8px 0}th{background:#0072B2;color:#fff;text-align:left;padding:6px 10px}",
  "td{border-bottom:1px solid #ddd;padding:5px 10px}tr:nth-child(even) td{background:#f6f6f6}.meta{color:#555;font-size:14px}.ruo{color:#777;font-size:12px;margin-top:30px}",
  "</style></head><body>", "<h1>rnaseq_pipeline: test on public data</h1>",
  paste0("<p class=\"meta\">", esc(format(Sys.time(), "%d %B %Y, %H:%M")), " &middot; ", esc(Sys.info()[["nodename"]]), " &middot; ", esc(R.version.string),
         " &middot; ", esc(paste(pk, ver, collapse = ", ")), " &middot; ", N, " runs, ", sum(status == "OK"), " finished, ",
         round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), " min</p>"),
  "<h2>Significant genes per dataset, contrast and method</h2>",
  "<p class=\"meta\">Adjusted p &lt; 0.05. Each row links to the full report of that run.</p>", html_table(tab, "report"),
  "<h2>Agreement between methods</h2>",
  "<p class=\"meta\">found_by_all / found_by_any = genes or Hallmark gene sets (GSEA, adjusted p &lt; 0.05) found by every method, as a share of those found by at least one. Pairwise overlap: shared / union.</p>",
  html_table(agr), "<p class=\"ruo\">For research use only. Not validated for clinical or diagnostic use.</p></body></html>")
writeLines(html, file.path(out_root, "public_data_summary.html"))

# ---- console summary ---------------------------------------------------------------------------
cat("\n"); if (nrow(tab)) print(tab[, c("dataset", "method", "contrast", "samples", "genes_tested", "up", "down", "minutes")], row.names = FALSE)
if (nrow(agr)) { cat("\nAgreement between methods (found by all / found by any):\n")
  print(agr[, c("dataset", "contrast", "compared", "per_method", "found_by_all", "found_by_any", "agreement_pct")], row.names = FALSE) }
cat("\nSummary page: ", file.path(out_root, "public_data_summary.html"), "\n", sep = "")
ok <- all(status == "OK")
plain <- sprintf("%d of %d runs finished in %.1f min%s", sum(status == "OK"), N,
                 as.numeric(difftime(Sys.time(), t_all, units = "mins")), if (ok) "" else "; see the console files of the failed runs")
say(plain); msg <- paste(if (ok) S$ok else S$err, plain)
if (fancy) cat(col(strrep(S$rule, nchar(msg) + 2), if (ok) "32" else "31"), "\n ", col(msg, if (ok) "1;32" else "1;31"), "\n",
               col(strrep(S$rule, nchar(msg) + 2), if (ok) "32" else "31"), "\n", sep = "")
if (!interactive()) quit(save = "no", status = if (ok) 0 else 1)
