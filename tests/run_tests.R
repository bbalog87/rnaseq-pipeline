#!/usr/bin/env Rscript
# =============================================================================
# Test suite for rnaseq_pipeline. Run from the repository folder (or from anywhere):
#   Rscript tests/run_tests.R
# Builds small test data from test_data/ (so it runs in a few minutes),
# runs the pipeline in many configurations and checks exit codes, messages,
# output files and results. Prints a PASS/FAIL table; exit status 1 if any fails.
# =============================================================================
root <- local({   # the repository folder: the parent of this script's folder
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else normalizePath(".")
})
pipe <- file.path(root, "rnaseq_pipeline.R")
stopifnot(file.exists(pipe))
data_dir <- file.path(root, "test_data")
rscript <- file.path(R.home("bin"), "Rscript")
tmp <- file.path(tempdir(), "rp_tests"); unlink(tmp, recursive = TRUE); dir.create(tmp)
t_all <- Sys.time()

# ---- small test data ----------------------------------------------------------------------------
set.seed(1)
cnt <- read.delim(gzfile(file.path(data_dir, "GSE87340_LUAD_paired_counts.tsv.gz")), check.names = FALSE)
smp <- read.csv(file.path(data_dir, "GSE87340_LUAD_paired_samples.csv"))
pts <- head(unique(smp$patient[smp$patient %in% names(which(table(smp$patient) == 2))]), 6)
smp_s <- smp[smp$patient %in% pts, ]
smp_s$batch <- ifelse(smp_s$patient %in% pts[1:3], "B1", "B2")
top <- order(-rowMeans(as.matrix(cnt[, -1])))[1:4000]
cnt_s <- cnt[top, c("gene_symbol", smp_s$sample_id)]
write.table(cnt_s, gzfile(file.path(tmp, "counts.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(smp_s, file.path(tmp, "samples.csv"), row.names = FALSE)
gmt <- file.path(root, "genesets", "MSigDB_Hallmark_v7.5.1_symbols.gmt")
# three-group data from GSE81089 tumours
c2 <- read.delim(gzfile(file.path(data_dir, "GSE81089_NSCLC_counts.tsv.gz")), check.names = FALSE)
s2 <- read.csv(file.path(data_dir, "GSE81089_NSCLC_samples.csv"))
s2 <- s2[s2$tissue == "Tumor" & s2$histology %in% c("Adenocarcinoma", "Squamous", "LargeCell_NOS"), ]
s2 <- do.call(rbind, lapply(split(s2, s2$histology), function(x) x[sample(nrow(x), 6), ]))
top2 <- order(-rowMeans(as.matrix(c2[, s2$sample_id])))[1:5000]
write.table(c2[top2, c(names(c2)[1], s2$sample_id)], gzfile(file.path(tmp, "counts3.tsv.gz")), sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(s2, file.path(tmp, "samples3.csv"), row.names = FALSE)
ann <- file.path(data_dir, "GSE81089_gene_annotation.csv")

base <- c("--counts", file.path(tmp, "counts.tsv.gz"), "--samples", file.path(tmp, "samples.csv"), "--group", "tissue",
          "--reference", "Normal", "--test", "Tumor", "--report", "html", "--quiet")
base3 <- c("--counts", file.path(tmp, "counts3.tsv.gz"), "--samples", file.path(tmp, "samples3.csv"), "--annotation", ann,
           "--group", "histology", "--reference", "Adenocarcinoma", "--report", "html", "--quiet")
run <- function(a) {
  t0 <- Sys.time()
  out <- suppressWarnings(system2(rscript, c(pipe, shQuote(a)), stdout = TRUE, stderr = TRUE))
  list(status = attr(out, "status") %||% 0L, out = paste(out, collapse = "\n"), secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
}
`%||%` <- function(a, b) if (is.null(a)) b else a
res <- list()
check <- function(name, r, ok, detail = "") {
  res[[length(res) + 1]] <<- data.frame(test = name, result = if (isTRUE(ok)) "PASS" else "FAIL", seconds = r$secs %||% NA, detail = detail)
  cat(sprintf("%-58s %s (%ss) %s\n", name, if (isTRUE(ok)) "PASS" else "FAIL", r$secs %||% "-", detail))
  if (!isTRUE(ok)) cat("---- output ----\n", substr(r$out %||% "", 1, 3000), "\n----------------\n")
}
od <- function(x) file.path(tmp, x)
de_tab <- function(d, cn = "Tumor_vs_Normal") read.csv(file.path(d, "contrasts", cn, "tables", "de_results.csv"))

# ---- 1. help, version, check --------------------------------------------------------------------
r <- run("--help"); check("--help prints all sections and exits 0", r, r$status == 0 && all(sapply(c("Inputs:", "Design:", "Filtering:", "Statistics:", "Enrichment:", "Output:", "Run:"), grepl, r$out, fixed = TRUE)))
r <- run("--version"); check("--version", r, r$status == 0 && grepl("rnaseq_pipeline [0-9]", r$out))
r <- run("--check"); check("--check finds all required packages", r, r$status == 0 && !grepl("MISSING", r$out))

# ---- 2. input errors give exit 1 and a clear message ---------------------------------------------
err <- function(name, a, pattern) { if (!"--outdir" %in% a) a <- c(a, "--outdir", od(paste0("err_", length(res)))); r <- run(a); check(name, r, r$status == 1 && grepl(pattern, r$out), paste0("expects: ", pattern)) }
err("error: missing --counts", c("--samples", file.path(tmp, "samples.csv"), "--group", "tissue", "--test", "Tumor", "--reference", "Normal"), "--counts is required")
err("error: unknown option with suggestion", c(base, "--metod", "edger"), "Did you mean --method")
err("error: level not in the group column", replace(base, which(base == "Tumor"), "Tumour"), "'Tumour' is not a value of column 'tissue'")
err("error: column not in the sample sheet", c(base, "--covariates", "smoking"), "no column 'smoking'")
err("error: confounded design (batch within patient pairs)", c(base, "--pair-by", "patient", "--covariates", "batch", "--outdir", od("conf")), "cannot be estimated")
err("error: bad choice value", c(base, "--method", "voom"), "must be one of")
err("error: fdr out of range", c(base, "--fdr", "5"), "between 0 and 1")
err("error: genesets file missing", c(base, "--genesets", "nope.gmt"), "file not found")

# ---- 3. dry run ---------------------------------------------------------------------------------------
r <- run(c(base, "--pair-by", "patient", "--dry-run", "--outdir", od("dry")))
check("--dry-run prints the plan and writes nothing", r, r$status == 0 && grepl("PLAN", r$out) && !dir.exists(od("dry")))

# ---- 4. the three methods, paired, with GSEA and ORA ---------------------------------------------------
for (m in c("deseq2", "edger", "limma")) {
  d <- od(paste0("m_", m))
  r <- run(c(base, "--pair-by", "patient", "--method", m, "--genesets", gmt, "--ora", "--outdir", d))
  t <- if (r$status == 0) de_tab(d) else data.frame()
  ok <- r$status == 0 && nrow(t) > 3000 && sum(t$significant) > 50 &&
        all(file.exists(file.path(d, c("report.html", "summary/de_summary.csv", "logs/run_manifest.json", "logs/config_used.yaml", "logs/pipeline.log",
                                       "qc/figures/qc03_PCA.png", "contrasts/Tumor_vs_Normal/figures/02_volcano.png",
                                       "contrasts/Tumor_vs_Normal/tables/gsea_MSigDB_Hallmark_v7.5.1_symbols.csv",
                                       "contrasts/Tumor_vs_Normal/tables/ora_MSigDB_Hallmark_v7.5.1_symbols.csv"))))
  check(paste0("method ", m, ": paired + GSEA + ORA, all outputs"), r, ok, if (nrow(t)) paste0(sum(t$significant), " significant genes") else "")
}
sig <- lapply(c("deseq2", "edger", "limma"), function(m) { t <- de_tab(od(paste0("m_", m))); t$gene_id[t$significant] })
ov <- length(Reduce(intersect, sig)) / min(lengths(sig))
check("the three methods agree (overlap of significant genes > 70%)", list(secs = 0), ov > 0.7, sprintf("overlap %.0f%%", 100 * ov))

# ---- 5. manifest is valid and complete --------------------------------------------------------------
mf <- jsonlite::fromJSON(od("m_deseq2/logs/run_manifest.json"))
check("manifest: status, versions, input and output MD5", list(secs = 0),
      mf$status == "success" && !is.null(mf$packages$DESeq2) && all(nchar(mf$inputs$md5) == 32) && nrow(mf$outputs) > 20)

# ---- 6. steps run one at a time give the same result as one run ------------------------------------------
d <- od("steps")
r1 <- run(c(base, "--pair-by", "patient", "--method", "edger", "--steps", "qc", "--outdir", d))
r2 <- run(c(base, "--pair-by", "patient", "--method", "edger", "--steps", "de", "--outdir", d))
r3 <- run(c(base, "--pair-by", "patient", "--method", "edger", "--steps", "enrich,report", "--genesets", gmt, "--outdir", d))
same <- r3$status == 0 && isTRUE(all.equal(de_tab(d)[, c("gene_id", "padj")], de_tab(od("m_edger"))[, c("gene_id", "padj")]))
check("steps qc / de / enrich,report separately = one run", list(secs = r1$secs + r2$secs + r3$secs, out = paste(r1$out, r2$out, r3$out)), r1$status == 0 && r2$status == 0 && same)
r <- run(c(base, "--steps", "de", "--outdir", od("nothing_here")))
check("step de without a qc checkpoint stops with a clear message", r, r$status == 1 && grepl("does not exist", r$out))
r <- run(c(base, "--pair-by", "patient", "--outdir", d))
check("existing results are protected without --force", r, r$status == 1 && grepl("--force", r$out))

# ---- 7. three groups: contrasts all, pairwise, explicit ------------------------------------------------
r <- run(c(base3, "--contrasts", "all", "--covariates", "sex", "--method", "edger", "--genesets", gmt, "--outdir", od("g3_all")))
s <- if (r$status == 0) read.csv(od("g3_all/summary/de_summary.csv")) else data.frame()
check("3 groups, --contrasts all (2 contrasts) + covariate + GSEA overview", r,
      r$status == 0 && nrow(s) == 2 && file.exists(od("g3_all/summary/gsea_overview_MSigDB_Hallmark_v7.5.1_symbols.png")),
      if (nrow(s)) paste(s$contrast, s$up, s$down, collapse = "; ") else "")
r <- run(c(base3, "--contrasts", "pairwise", "--method", "limma", "--outdir", od("g3_pw")))
s <- if (r$status == 0) read.csv(od("g3_pw/summary/de_summary.csv")) else data.frame()
check("3 groups, --contrasts pairwise (3 contrasts), limma", r, r$status == 0 && nrow(s) == 3)
r <- run(c(base3, "--contrasts", "Squamous-LargeCell_NOS", "--method", "deseq2", "--outdir", od("g3_x")))
check("explicit contrast between two non-reference levels (DESeq2, shrinkage fallback)", r,
      r$status == 0 && file.exists(od("g3_x/contrasts/Squamous_vs_LargeCell_NOS/tables/de_results.csv")) && grepl("shrinkage", paste(readLines(od("g3_x/logs/pipeline.log")), collapse = " ")))

# ---- 8. options: lfc test, weights, filters, exclusion, formats --------------------------------------------
r <- run(c(base, "--pair-by", "patient", "--method", "limma", "--lfc-test", "--limma-weights", "--fig-format", "png,pdf,svg", "--outdir", od("opt1")))
check("limma treat (--lfc-test) + quality weights + png/pdf/svg figures", r,
      r$status == 0 && file.exists(od("opt1/summary/limma_sample_weights.csv")) && file.exists(od("opt1/contrasts/Tumor_vs_Normal/figures/02_volcano.svg")) &&
      file.exists(od("opt1/qc/figures/qc05_sample_correlation.pdf")))
n_treat <- sum(de_tab(od("opt1"))$significant); n_plain <- sum(de_tab(od("m_limma"))$significant)
check("testing against the fold-change threshold is stricter than filtering", list(secs = 0), n_treat < n_plain, paste(n_treat, "<", n_plain))
r <- run(c(base, "--filter", "cpm", "--cpm-threshold", "5", "--exclude-samples", paste(smp_s$sample_id[1:2], collapse = ","), "--method", "edger", "--outdir", od("opt2")))
g <- if (r$status == 0) read.csv(od("opt2/qc/tables/gene_filter.csv")) else data.frame(genes_kept = NA)
u <- if (r$status == 0) read.csv(od("opt2/qc/tables/samples_used.csv")) else data.frame()
check("CPM filter + --exclude-samples", r, r$status == 0 && g$genes_kept < 4000 && nrow(u) == 10, paste(g$genes_kept, "genes,", nrow(u), "samples"))

# ---- 9. config file and precedence -----------------------------------------------------------------
cfg <- file.path(tmp, "cfg.yaml")
writeLines(c(paste0("counts: ", file.path(tmp, "counts.tsv.gz")), paste0("samples: ", file.path(tmp, "samples.csv")),
             "group: tissue", "reference: Normal", "test: Tumor", "pair-by: patient", "method: edger", "report: html"), cfg)
r <- run(c("--config", cfg, "--method", "limma", "--outdir", od("cfg"), "--quiet"))
used <- if (r$status == 0) yaml::read_yaml(od("cfg/logs/config_used.yaml")) else list()
check("--config file, command line overrides it, config_used.yaml written", r, r$status == 0 && identical(used$method, "limma") && identical(used$pair_by, "patient"))
r <- run(c("--config", od("cfg/logs/config_used.yaml"), "--outdir", od("cfg_rerun"), "--quiet"))
check("rerun from config_used.yaml reproduces the result", r, r$status == 0 && isTRUE(all.equal(de_tab(od("cfg"))$padj, de_tab(od("cfg_rerun"))$padj)))

# ---- 10. threads give identical results ----------------------------------------------------------------
r <- run(c(base, "--pair-by", "patient", "--threads", "2", "--outdir", od("thr2")))
check("--threads 2 gives the same DESeq2 result as 1 thread", r, r$status == 0 && isTRUE(all.equal(de_tab(od("thr2"))$padj, de_tab(od("m_deseq2"))$padj, tolerance = 1e-8)))

# ---- 11. gene set sources ------------------------------------------------------------------------------
r <- run(c(base, "--pair-by", "patient", "--method", "edger", "--genesets", "none", "--outdir", od("gs_none")))
check("--genesets none skips enrichment", r, r$status == 0 && file.exists(od("gs_none/summary/de_summary.csv")) &&
      !length(list.files(od("gs_none"), pattern = "^(gsea|ora)_", recursive = TRUE)))
r <- run(c(base, "--pair-by", "patient", "--method", "edger", "--genesets", "hallmark", "--ora", "--outdir", od("gs_hallmark")))
f_kw <- od("gs_hallmark/contrasts/Tumor_vs_Normal/tables/gsea_MSigDB_Hallmark_v7.5.1_symbols.csv")
f_file <- od("m_edger/contrasts/Tumor_vs_Normal/tables/gsea_MSigDB_Hallmark_v7.5.1_symbols.csv")
same_gsea <- r$status == 0 && file.exists(f_kw) && isTRUE(all.equal(read.csv(f_kw)[, c("pathway", "NES", "padj")], read.csv(f_file)[, c("pathway", "NES", "padj")]))
mf <- if (r$status == 0) jsonlite::fromJSON(od("gs_hallmark/logs/run_manifest.json")) else list()
md5_ok <- length(mf$gene_sets$md5) == 1 && identical(unname(mf$gene_sets$md5), unname(as.character(tools::md5sum(gmt))))
check("--genesets hallmark (bundled) = the GMT file; checksum in the manifest", r, same_gsea && md5_ok)
err("error: KEGG legacy gene sets are refused", c(base, "--msigdb", "C2:CP:KEGG_LEGACY"), "KEGG")
if (!requireNamespace("msigdbr", quietly = TRUE)) {
  err("--msigdb without msigdbr installed: clear message", c(base, "--msigdb", "H"), "needs the R package msigdbr")
} else if (!identical(Sys.getenv("RNASEQ_TEST_MSIGDB"), "1")) {
  cat("  skipped: --msigdb download test (needs the internet; set RNASEQ_TEST_MSIGDB=1 to run it)\n")
} else {
  r <- run(c(base, "--pair-by", "patient", "--method", "edger", "--genesets", "none", "--msigdb", "H", "--outdir", od("gs_msigdb")))
  g <- list.files(od("gs_msigdb/genesets"), pattern = "\\.gmt$")
  check("--msigdb H via msigdbr: GSEA run and the gene sets saved with the run", r,
        r$status == 0 && length(g) == 1 && length(list.files(od("gs_msigdb/contrasts/Tumor_vs_Normal/tables"), pattern = "^gsea_MSigDB_H")) == 1, paste(g, collapse = ", "))
}

# ---- summary -------------------------------------------------------------------------------------------------
tab <- do.call(rbind, res)
cat("\n", sum(tab$result == "PASS"), " of ", nrow(tab), " tests passed in ", round(as.numeric(difftime(Sys.time(), t_all, units = "mins")), 1), " min\n", sep = "")
out_csv <- Sys.getenv("RNASEQ_TEST_RESULTS", file.path(root, "tests", "test_results.csv"))
if (file.access(dirname(out_csv), 2) != 0) out_csv <- file.path(getwd(), "test_results.csv")   # read-only image
write.csv(cbind(tab, R = R.version.string, platform = R.version$platform, date = format(Sys.time(), "%Y-%m-%d %H:%M")), out_csv, row.names = FALSE)
cat("Results written to", out_csv, "\n")
quit(save = "no", status = if (all(tab$result == "PASS")) 0 else 1)
