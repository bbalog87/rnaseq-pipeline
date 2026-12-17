# =============================================================================
# step_report.R: one report for the whole run, written as Quarto markdown
# (report.qmd -> HTML, Word, PDF) with a self-contained HTML fallback.
# The report is built from "blocks" so that both outputs carry the same content.
# =============================================================================

fmt_num <- function(d, digits = 3) {
  for (k in names(d)) if (is.numeric(d[[k]]))
    d[[k]] <- ifelse(is.na(d[[k]]), "", ifelse(abs(d[[k]]) < 1e-3 & d[[k]] != 0, formatC(d[[k]], format = "e", digits = 1), formatC(d[[k]], format = "fg", digits = digits)))
  d[] <- lapply(d, as.character); d
}
B_h <- function(level, text) list(type = "h", level = level, text = text)
B_p <- function(text) list(type = "p", text = text)
B_fig <- function(f) list(type = "fig", fig = f)
B_tab <- function(d, caption = NULL) list(type = "tab", data = d, caption = caption)
B_note <- function(items, title = "Notes") list(type = "note", items = items, title = title)
B_code <- function(text) list(type = "code", text = text)
B_list <- function(items) list(type = "list", items = items)

rel_to_out <- function(f, outdir) { o <- normalizePath(outdir, mustWork = FALSE); ff <- normalizePath(f, mustWork = FALSE); if (startsWith(ff, o)) substring(ff, nchar(o) + 2) else f }

to_qmd <- function(blocks, outdir) {
  fig_n <- 0
  out <- unlist(lapply(blocks, function(b) switch(b$type,
    h = c(paste(strrep("#", b$level), b$text), ""),
    p = c(b$text, ""),
    list = c(paste0("- ", b$items), ""),
    code = c("```bash", b$text, "```", ""),
    note = c(paste0("::: {.callout-warning title=\"", b$title, "\"}"), paste0("- ", b$items), ":::", ""),
    tab = { d <- fmt_num(b$data); d[] <- lapply(d, function(x) gsub("|", "\\|", x, fixed = TRUE))
            c(paste0("| ", paste(names(d), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
              apply(d, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "", if (!is.null(b$caption)) c(paste0(": ", b$caption), ""))},
    fig = { fig_n <<- fig_n + 1
            c(paste0("![", gsub("[][]", "", b$fig$caption), "](", rel_to_out(b$fig$file, outdir), "){width=\"",
                     if (grepl("heatmap|correlation|overview", b$fig$name)) "75%" else "90%", "\"}"), "")})))
  out
}

esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }

to_html <- function(blocks, title, subtitle) {
  fig_n <- 0
  body <- vapply(blocks, function(b) switch(b$type,
    h = sprintf("<h%d>%s</h%d>", b$level + 1, esc(b$text), b$level + 1),
    p = paste0("<p>", esc(gsub("`", "", gsub("\\*\\*", "", b$text))), "</p>"),
    list = paste0("<ul>", paste0("<li>", esc(gsub("`", "", b$items)), "</li>", collapse = ""), "</ul>"),
    code = paste0("<pre>", esc(paste(b$text, collapse = "\n")), "</pre>"),
    note = paste0("<div class='note'><b>", esc(b$title), "</b><ul>", paste0("<li>", esc(b$items), "</li>", collapse = ""), "</ul></div>"),
    tab = { d <- fmt_num(b$data)
            paste0(if (!is.null(b$caption)) paste0("<p class='cap'>", esc(b$caption), "</p>") else "", "<table><thead><tr>",
                   paste0("<th>", esc(names(d)), "</th>", collapse = ""), "</tr></thead><tbody>",
                   paste0("<tr>", apply(d, 1, function(r) paste0("<td>", esc(gsub("`", "", r)), "</td>", collapse = "")), "</tr>", collapse = ""), "</tbody></table>") },
    fig = { fig_n <<- fig_n + 1
            src <- if (requireNamespace("jsonlite", quietly = TRUE) && file.exists(b$fig$file))
              paste0("data:image/png;base64,", jsonlite::base64_enc(readBin(b$fig$file, "raw", file.info(b$fig$file)$size))) else b$fig$file
            paste0("<figure><img src='", src, "'><figcaption><b>Figure ", fig_n, ".</b> ", esc(b$fig$caption), "</figcaption></figure>") }), "")
  paste0("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>", esc(title), "</title><style>
body{font-family:Arial,Helvetica,sans-serif;max-width:1050px;margin:30px auto;padding:0 20px;color:#222;line-height:1.5;font-size:15px}
h1{font-size:27px;color:#0072B2;margin-bottom:2px} h2{font-size:21px;border-bottom:2px solid #0072B2;padding-bottom:3px;margin-top:36px}
h3{font-size:17px;margin-top:26px} .sub{color:#5B6770;margin-top:0} figure{margin:22px 0;text-align:center}
img{max-width:min(100%,850px);border:1px solid #eee} figcaption{text-align:left;font-size:13.5px;color:#333;margin-top:6px}
table{border-collapse:collapse;font-size:13px;margin:8px 0 16px} th,td{border-bottom:1px solid #ddd;padding:4px 9px;text-align:left;vertical-align:top}
th{background:#f4f4f4} .note{background:#FFF8E5;border-left:4px solid #E69F00;padding:8px 14px;margin:10px 0} .cap{font-weight:bold;margin-bottom:2px}
pre{background:#f6f6f6;padding:10px;white-space:pre-wrap;word-break:break-all;font-size:12px}
</style></head><body><h1>", esc(title), "</h1><p class='sub'>", esc(subtitle), "</p>", paste(body, collapse = "\n"), "</body></html>")
}

methods_and_refs <- function(qc, de, en, opt) {
  pv <- pkg_version
  refs <- c(bh = "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B 1995;57:289-300.",
            chen = "Chen Y, Lun ATL, Smyth GK. From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline. F1000Research 2016;5:1438.",
            tmm = "Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biol 2010;11:R25.")
  filt <- switch(qc$input_opts$filter,
    filterbyexpr = paste0("genes were filtered with edgeR::filterByExpr (min.count = ", qc$input_opts$min_count, ", min.total.count = ", qc$input_opts$min_total_count, ", min.prop = ", qc$input_opts$min_prop, "; Chen et al. 2016)"),
    cpm = paste0("genes with at least ", qc$input_opts$cpm_threshold, " count per million in at least ", if (qc$input_opts$min_samples > 0) qc$input_opts$min_samples else "as many samples as the smallest group", " were kept"),
    none = "genes with no read in any sample were removed")
  m <- paste0("Raw read counts of ", qc$n_genes_in, " genes in ", nrow(qc$samples), " samples were analysed in R ", getRversion(), ". ",
              toupper(substr(filt, 1, 1)), substring(filt, 2), ", keeping ", qc$keep_n, " genes. The design was ", deparse(qc$design),
              if (length(qc$scaled)) paste0(" (numeric covariates ", paste(qc$scaled, collapse = ", "), " centred and scaled)") else "", ". ")
  m <- paste0(m, switch(de$method,
    deseq2 = { refs["love"] <- "Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol 2014;15:550."
               sh <- unique(vapply(de$results, `[[`, "", "shrink"))
               if ("apeglm" %in% sh) refs["zhu"] <- "Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics 2019;35:2084-2092."
               if ("ashr" %in% sh) refs["stephens"] <- "Stephens M. False discovery rates: a new deal. Biostatistics 2017;18:275-294."
               paste0("Differential expression was tested with DESeq2 ", pv("DESeq2"), " (Love et al. 2014): negative binomial generalised linear models with ",
                      if (de$lfc_test) paste0("Wald tests against a log2 fold-change threshold of ", de$lfc) else "Wald tests",
                      ". Log2 fold changes were ", if (all(sh == "none")) "not shrunk" else paste0("shrunk with ", paste(setdiff(sh, "none"), collapse = "/"), if ("apeglm" %in% sh) " (Zhu et al. 2019)" else "", if ("ashr" %in% sh) " (Stephens 2017)" else ""),
                      " for ranking, plotting and calling. ") },
    edger = { refs["robinson"] <- "Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics 2010;26:139-140."
              refs["lund"] <- "Lund SP, Nettleton D, McCarthy DJ, Smyth GK. Detecting differential expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates. Stat Appl Genet Mol Biol 2012;11:8."
              if (de$lfc_test) refs["treat"] <- "McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics 2009;25:765-771."
              paste0("Differential expression was tested with edgeR ", pv("edgeR"), " (Robinson et al. 2010; Chen et al. 2016): TMM normalisation (Robinson and Oshlack 2010), robust dispersion estimation and quasi-likelihood ",
                     if (de$lfc_test) paste0("tests against a log2 fold-change threshold of ", de$lfc, " (glmTreat; McCarthy and Smyth 2009)") else "F-tests (Lund et al. 2012)", ". ") },
    limma = { refs["law"] <- "Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol 2014;15:R29."
              refs["ritchie"] <- "Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015;43:e47."
              if (isTRUE(de$opts$limma_weights)) refs["liu"] <- "Liu R, Holik AZ, Su S, et al. Why weight? Modelling sample and observational level variability improves power in RNA-seq analyses. Nucleic Acids Res 2015;43:e97."
              if (de$lfc_test) refs["treat"] <- "McCarthy DJ, Smyth GK. Testing significance relative to a fold-change threshold is a TREAT. Bioinformatics 2009;25:765-771."
              paste0("Differential expression was tested with limma ", pv("limma"), " (Ritchie et al. 2015) after TMM normalisation (Robinson and Oshlack 2010) and the voom transformation (Law et al. 2014)",
                     if (isTRUE(de$opts$limma_weights)) " with sample quality weights (Liu et al. 2015)" else "", ", using ",
                     if (de$lfc_test) paste0("moderated t-tests against a log2 fold-change threshold of ", de$lfc, " (treat; McCarthy and Smyth 2009)") else "empirical Bayes moderated t-statistics", ". ") }))
  m <- paste0(m, "P-values were adjusted with the Benjamini-Hochberg method (Benjamini and Hochberg 1995). Genes with an adjusted p-value below ", de$fdr,
              if (de$lfc_test) "" else paste0(" and an absolute log2 fold change above ", de$lfc), " were called significant. ")
  if (!is.null(en$gsea)) {
    refs["fgsea"] <- "Korotkevich G, Sukhov V, Budin N, et al. Fast gene set enrichment analysis. bioRxiv 2021. doi:10.1101/060012."
    if (any(grepl("MSigDB", en$gmts))) refs["liberzon"] <- "Liberzon A, Birger C, Thorvaldsdottir H, et al. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst 2015;1:417-425."
    refs["subramanian"] <- "Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci USA 2005;102:15545-15550."
    m <- paste0(m, "Gene set enrichment analysis (Subramanian et al. 2005) was run with fgsea ", pv("fgsea"), " (Korotkevich et al. 2021) on all tested genes ranked by ",
                c(stat = "the test statistic", logfc = "the log2 fold change", signed_p = "the sign of the fold change times -log10 p")[en$opts$gsea_rank],
                ", with gene sets of ", en$opts$gsea_min_size, " to ", en$opts$gsea_max_size, " genes from ", paste(sub(" \\(bundled\\)$", "", en$gmts), collapse = ", "), if (any(grepl("MSigDB", en$gmts))) " (Liberzon et al. 2015)" else "", ". ",
                if (!is.null(en$ora)) "Over-representation of gene sets among the significant up and down genes was tested with a hypergeometric test (fgsea::fora), with all tested genes as background. " else "")
  }
  m <- paste0(m, "Figures were drawn with ggplot2 ", pv("ggplot2"), " and pheatmap ", pv("pheatmap"), "; the analysis was run with rnaseq_pipeline ", PIPELINE_VERSION, ".")
  list(text = m, refs = unname(refs))
}

run_report <- function(qc, de, en, opt) {
  step_timer("report")
  if (opt$report == "none") { say("--report none: no report written."); step_timer("report", FALSE); return(invisible()) }
  out <- opt$outdir
  title <- if (nzchar(opt$title)) opt$title else paste("Differential expression:", paste(vapply(qc$contrasts, function(x) paste(x[1], "vs", x[2]), ""), collapse = "; "))
  subtitle <- paste0("rnaseq_pipeline ", PIPELINE_VERSION, ", ", format(Sys.time(), "%d %B %Y"), ". For research use only. Not validated for clinical or diagnostic use.")
  figs <- c(qc$figs, de$figs, en$figs)
  figs_in <- function(sec, pattern = NULL) Filter(function(f) f$section == sec && (is.null(pattern) || grepl(pattern, f$name)), figs)
  tn <- table(qc$samples[[opt$group]])
  notes <- unique(c(qc$notes_saved, de$notes_saved, en$notes_saved, .state$notes))
  bl <- list(
    B_p(paste0("**", nrow(qc$samples), " samples, ", qc$keep_n, " genes tested, ", length(qc$contrasts), " contrast(s), method ", de$method, ".** ",
               paste(vapply(de$results, function(r) paste0(r$contrast[1], " vs ", r$contrast[2], ": ", r$n_up, " up, ", r$n_down, " down"), ""), collapse = "; "), ".")),
    B_h(1, "Inputs and design"),
    B_tab(data.frame(Item = c("Count table", "Sample sheet", "Group column", "Samples per group", "Design", "Method", "Cut-offs", "Gene sets"),
                     Value = c(paste0(basename(qc$input_opts$counts), " (", qc$n_genes_in, " genes)"), basename(qc$input_opts$samples), opt$group,
                               paste(names(tn), tn, sep = ": ", collapse = ", "), deparse(qc$design), de$method,
                               paste0("adjusted p < ", de$fdr, if (de$lfc_test) paste0("; tested against |log2 FC| > ", de$lfc) else paste0(", |log2 FC| > ", de$lfc)),
                               if (length(en$gmts)) paste(en$gmts, collapse = ", ") else "none"), check.names = FALSE)),
    B_tab(qc$sample_log, "Sample selection, step by step"),
    if (length(notes)) B_note(notes),
    B_h(1, "Quality control"),
    B_p(paste0("The figures below check the input before any test: sequencing depth, expression distributions, the main sources of variation (PCA) and their association with the recorded variables, and sample-to-sample similarity.")))
  bl <- c(bl, lapply(figs_in("qc"), B_fig))
  flagged <- qc$sample_qc[qc$sample_qc$low_depth | qc$sample_qc$low_correlation, c("sample", "group", "reads_M", "genes_detected", "median_corr_within_group", "low_depth", "low_correlation")]
  names(flagged) <- c("Sample", "Group", "Reads (M)", "Genes detected", "Median r in group", "Low depth", "Low correlation")
  if (nrow(flagged)) bl <- c(bl, list(B_tab(flagged, "Samples flagged by the QC rules (kept in the analysis; full table: qc/tables/sample_qc.csv)")))
  bl <- c(bl, list(B_h(1, "Differential expression"), B_tab(setNames(de$summary[, c("contrast", "samples_numerator", "samples_denominator", "genes_tested", "up", "down")], c("Contrast", "n (num.)", "n (den.)", "Genes tested", "Up", "Down")), "Significant genes per contrast (up: higher in the numerator)")))
  bl <- c(bl, lapply(figs_in("summary", "^de_summary"), B_fig))
  for (nm in names(de$results)) {
    r <- de$results[[nm]]
    bl <- c(bl, list(B_h(2, paste(r$contrast[1], "vs", r$contrast[2])),
                     B_p(paste0(r$n_up + r$n_down, " of ", r$n_tested, " tested genes are significant: ", r$n_up, " higher in ", r$contrast[1], " and ", r$n_down, " higher in ", r$contrast[2], ". ",
                                if (r$n_na > 0) paste0(r$n_na, " genes have no adjusted p-value (count outliers or independent filtering in DESeq2). ") else "",
                                "Full table: `contrasts/", nm, "/tables/de_results.csv`."))))
    bl <- c(bl, lapply(Filter(function(f) f$section == nm && grepl("^0[1-5]_", f$name), figs), B_fig))
    top <- utils::head(r$table[r$table$significant, c("symbol", "gene_id", "mean_expr", "log2FC", "padj")], 15)
    if (nrow(top)) { names(top) <- c("Symbol", "Gene ID", "Mean expr.", "log2 FC", "Adj. p"); if (identical(top$Symbol, top$`Gene ID`)) top$`Gene ID` <- NULL
                     bl <- c(bl, list(B_tab(top, paste("Top 15 significant genes,", r$contrast[1], "vs", r$contrast[2])))) }
  }
  if (!is.null(en$gsea)) {
    bl <- c(bl, list(B_h(1, "Gene set enrichment")))
    bl <- c(bl, lapply(figs_in("summary", "^gsea_overview"), B_fig))
    for (nm in names(de$results)) {
      ef <- Filter(function(f) f$section == nm && grepl("^0[67]_", f$name), figs)
      gs <- en$gsea[en$gsea$contrast == paste(de$results[[nm]]$contrast, collapse = " vs "), ]
      if (!length(ef) && !nrow(gs)) next
      bl <- c(bl, list(B_h(2, paste(de$results[[nm]]$contrast[1], "vs", de$results[[nm]]$contrast[2]))), lapply(ef, B_fig))
      if (nrow(gs)) { tg <- utils::head(gs[order(gs$padj), c("collection", "pathway", "size", "NES", "padj")], 12)
                      tg$pathway <- pretty_set(tg$pathway); if (length(unique(en$gsea$collection)) == 1) tg$collection <- NULL
                      names(tg) <- sub("^pathway$", "Gene set", sub("^padj$", "Adj. p", sub("^size$", "Size", sub("^collection$", "Collection", names(tg)))))
                      bl <- c(bl, list(B_tab(tg, "Top gene sets (GSEA), by adjusted p-value"))) }
    }
  }
  mr <- methods_and_refs(qc, de, en, opt)
  pk <- c("DESeq2", "edgeR", "limma", "apeglm", "fgsea", "ggplot2", "pheatmap")
  bl <- c(bl, list(B_h(1, "Methods"), B_p(mr$text), B_h(2, "References"), B_list(mr$refs),
                   B_h(1, "Reproducibility"),
                   B_p("Every run writes its full log, the options it used and a manifest with checksums of all inputs and outputs. To repeat this analysis, run the command below from the same folder, or use the saved configuration file."),
                   B_code(.state$command),
                   B_list(c("`logs/config_used.yaml`: all options; rerun with `--config logs/config_used.yaml`",
                            "`logs/run_manifest.json`: versions, inputs and outputs with MD5 checksums, run time, host",
                            "`logs/pipeline.log`: every message of the run; `logs/sessionInfo.txt`: R session",
                            "`qc/`, `contrasts/<name>/`, `summary/`: figures and tables")),
                   B_tab(data.frame(Software = c("R", pk), Version = c(as.character(getRversion()), vapply(pk, pkg_version, ""))), "Software versions")))
  bl <- Filter(Negate(is.null), bl)

  qmd <- c("---", paste0("title: \"", gsub("\"", "'", title), "\""), paste0("subtitle: \"", subtitle, "\""),
           "format:", "  html:", "    theme: [cosmo, report.scss]", "    toc: true", "    embed-resources: true", "    number-sections: true",
           "  docx:", "    toc: true", "    number-sections: true",
           "  typst:", "    papersize: a4", "    margin: {x: 2cm, y: 2cm}", "    toc: true", "    number-sections: true", "    output-file: report.pdf",
           "---", "", to_qmd(bl, out))
  writeLines(qmd, file.path(out, "report.qmd"), useBytes = TRUE)
  writeLines(c("/*-- scss:defaults --*/", "$primary: #0072B2;", "$web-font-path: false;", "$link-color: #005A8C;", "$body-color: #222222;",
               "$font-family-sans-serif: Arial, Helvetica, sans-serif;", "/*-- scss:rules --*/",
               "h1.title { color: #0072B2; font-weight: 700; }", "h1, .h1 { border-bottom: 2px solid #0072B2; padding-bottom: 4px; margin-top: 2rem; }",
               "figcaption { font-size: 0.9rem; text-align: left; }", "table { font-size: 0.85rem; }"), file.path(out, "report.scss"))

  rendered <- character(); quarto_ok <- FALSE
  if (opt$report %in% c("auto", "quarto")) {
    qbin <- find_quarto(opt)
    if (is.null(qbin)) {
      if (opt$report == "quarto") die("Quarto was not found: install it (https://quarto.org), give --quarto PATH, or use --report html.")
      note("Quarto was not found: the plain HTML report was written; render report.qmd later with: quarto render report.qmd")
    } else {
      to <- sub("^pdf$", "typst", split_list(opt$formats))
      say("Quarto: rendering report.qmd to ", paste(split_list(opt$formats), collapse = ", "))
      owd <- setwd(out); on.exit(setwd(owd), add = TRUE)
      qout <- tryCatch(suppressWarnings(system2(qbin, c("render", "report.qmd", "--to", paste(to, collapse = ",")), stdout = TRUE, stderr = TRUE)),
                       error = function(e) conditionMessage(e))
      setwd(owd)
      unlink(file.path(out, ".quarto"), recursive = TRUE)
      expect <- c(html = "report.html", docx = "report.docx", typst = "report.pdf")[to]
      rendered <- expect[file.exists(file.path(out, expect))]
      writeLines(qout, file.path(out, "logs", "quarto_render.log"))
      quarto_ok <- length(rendered) > 0
      if (length(rendered) < length(expect)) {
        if (opt$report == "quarto" && !quarto_ok) die("Quarto could not render the report; see logs/quarto_render.log")
        note("Quarto rendered ", if (length(rendered)) paste(rendered, collapse = ", ") else "nothing", "; see logs/quarto_render.log.")
      }
    }
  }
  if (!quarto_ok || !"report.html" %in% rendered) {
    writeLines(to_html(bl, title, subtitle), file.path(out, if (quarto_ok) "report_plain.html" else "report.html"), useBytes = TRUE)
    rendered <- c(rendered, if (quarto_ok) "report_plain.html" else "report.html (plain HTML)")
  }
  say("Report: ", paste(rendered, collapse = ", "), " in ", normalizePath(out))
  step_timer("report", start = FALSE)
  invisible(rendered)
}

find_quarto <- function(opt) {
  cand <- c(opt$quarto, Sys.getenv("QUARTO_PATH"), unname(Sys.which("quarto")))
  if (requireNamespace("quarto", quietly = TRUE)) cand <- c(cand, tryCatch(as.character(quarto::quarto_path()), error = function(e) ""))
  rp <- Sys.getenv("RSTUDIO_PANDOC"); if (nzchar(rp)) cand <- c(cand, file.path(dirname(rp), c("quarto.exe", "quarto")))
  if (.Platform$OS.type == "windows") cand <- c(cand, file.path(Sys.getenv("ProgramFiles"), "Quarto", "bin", "quarto.exe"),
                                                file.path(Sys.getenv("LOCALAPPDATA"), "Programs", "Quarto", "bin", "quarto.exe"))
  cand <- unique(cand[!is.na(cand) & nzchar(cand) & file.exists(cand)])
  for (q in cand) {
    v <- tryCatch(suppressWarnings(system2(q, "--version", stdout = TRUE, stderr = TRUE)), error = function(e) "")
    if (length(v) && grepl("^[0-9]+\\.[0-9]+", v[1])) return(q)
  }
  NULL
}
