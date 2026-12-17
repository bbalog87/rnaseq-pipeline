# =============================================================================
# step_qc.R: read and check the inputs, build the design and the contrasts,
# filter genes, normalise, and write the quality-control figures and tables.
# =============================================================================

read_table_any <- function(path, what) {
  if (!file.exists(path)) die(what, " file not found: ", path)
  open_con <- function() if (grepl("\\.gz$", path)) gzfile(path) else file(path)
  first <- readLines(open_con(), n = 50, warn = FALSE)
  first <- first[!startsWith(first, "#")][1]                       # featureCounts writes a # line first
  if (is.na(first)) die(what, " file ", path, " is empty.")
  sep <- if (grepl("\t", first)) "\t" else if (grepl(";", first) && !grepl(",", first)) ";" else ","
  x <- tryCatch(utils::read.table(open_con(), header = TRUE, sep = sep, quote = "\"", comment.char = "#",
                                  check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA")),
                error = function(e) die("could not read ", what, " file ", path, ": ", conditionMessage(e)))
  if (!ncol(x)) die(what, " file ", path, " has no columns.")
  x
}
strip_version <- function(id) ifelse(grepl("^ENS[A-Z]*[0-9]+\\.[0-9]+$", id), sub("\\.[0-9]+$", "", id), id)

# Parse --test/--reference/--contrasts into a list of c(numerator, denominator)
parse_contrasts <- function(opt, levels_found) {
  ref <- opt$reference
  check_level <- function(lv) if (!lv %in% levels_found)
    die("'", lv, "' is not a value of column '", opt$group, "'. Values found: ", paste(sort(levels_found), collapse = ", "))
  if (nzchar(ref)) check_level(ref)
  cs <- opt$contrasts
  if (!nzchar(cs)) {
    if (!nzchar(ref)) die("--reference is needed with --test.")
    check_level(opt$test)
    if (opt$test == ref) die("--test and --reference are the same level.")
    return(list(c(opt$test, ref)))
  }
  if (cs %in% c("all", "pairwise")) {
    lv <- sort(unique(levels_found))
    if (cs == "all") {
      if (!nzchar(ref)) die("--contrasts all needs --reference.")
      return(lapply(setdiff(lv, ref), function(l) c(l, ref)))
    }
    lv <- if (nzchar(ref)) c(ref, setdiff(lv, ref)) else lv
    if (length(lv) < 2) die("--contrasts pairwise needs at least two levels in column '", opt$group, "'.")
    out <- list(); for (i in 1:(length(lv) - 1)) for (j in (i + 1):length(lv)) out[[length(out) + 1]] <- c(lv[j], lv[i])
    return(out)
  }
  lapply(split_list(cs), function(x) {
    x <- sub("_vs_", "-", x, fixed = TRUE)
    pos <- gregexpr("-", x, fixed = TRUE)[[1]]
    for (p in pos) {                                    # level names may themselves contain '-'
      a <- substr(x, 1, p - 1); b <- substr(x, p + 1, nchar(x))
      if (a %in% levels_found && b %in% levels_found) { if (a == b) die("contrast '", x, "' compares a level with itself."); return(c(a, b)) }
    }
    die("contrast '", x, "' is not of the form NUMERATOR-DENOMINATOR with two values of column '", opt$group,
        "'. Values found: ", paste(sort(levels_found), collapse = ", "))
  })
}

# Read, check and assemble everything without writing any file (used by --dry-run too)
prepare_inputs <- function(opt) {
  say("Reading the sample sheet: ", opt$samples)
  samples <- read_table_any(opt$samples, "sample sheet")
  sc <- opt$sample_column
  if (!sc %in% names(samples))
    die("the sample sheet has no column '", sc, "'. Its columns: ", paste(names(samples), collapse = ", "),
        ". Use --sample-column to name the one with the sample names.")
  samples[[sc]] <- trimws(as.character(samples[[sc]]))
  if (anyNA(samples[[sc]])) die("some sample names in column '", sc, "' are empty.")
  if (anyDuplicated(samples[[sc]])) die("duplicated sample names in the sample sheet: ", paste(unique(samples[[sc]][duplicated(samples[[sc]])]), collapse = ", "))
  covs <- split_list(opt$covariates)
  disp_rm <- split_list(opt$display_remove)
  for (v in unique(c(opt$group, covs, if (nzchar(opt$pair_by)) opt$pair_by, disp_rm)))
    if (!v %in% names(samples)) die("the sample sheet has no column '", v, "'. Its columns: ", paste(names(samples), collapse = ", "))
  if (opt$group %in% c(covs, opt$pair_by)) die("--group '", opt$group, "' cannot also be a covariate or --pair-by.")
  for (v in c(opt$group, if (nzchar(opt$pair_by)) opt$pair_by))
    if (is.character(samples[[v]])) samples[[v]] <- trimws(samples[[v]])
  log <- data.frame(step = "sample sheet", samples = nrow(samples), detail = basename(opt$samples))

  if (nzchar(opt$sample_filter)) {
    keep_s <- tryCatch(eval(str2lang(opt$sample_filter), samples, baseenv()),
                       error = function(e) die("--sample-filter could not be evaluated: ", conditionMessage(e)))
    if (!is.logical(keep_s) || length(keep_s) != nrow(samples)) die("--sample-filter must give TRUE or FALSE for every sample.")
    samples <- samples[keep_s %in% TRUE, , drop = FALSE]
    log <- rbind(log, data.frame(step = "sample filter", samples = nrow(samples), detail = opt$sample_filter))
    if (!nrow(samples)) die("no sample passes --sample-filter ", opt$sample_filter)
  }
  if (nzchar(opt$exclude_samples)) {
    ex <- if (startsWith(opt$exclude_samples, "@")) {
      f <- substring(opt$exclude_samples, 2); if (!file.exists(f)) die("--exclude-samples file not found: ", f)
      trimws(readLines(f, warn = FALSE)) } else split_list(opt$exclude_samples)
    ex <- ex[nzchar(ex) & !startsWith(ex, "#")]
    unknown <- setdiff(ex, samples[[sc]])
    if (length(unknown)) note("--exclude-samples names not in the (filtered) sample sheet: ", paste(unknown, collapse = ", "))
    samples <- samples[!samples[[sc]] %in% ex, , drop = FALSE]
    log <- rbind(log, data.frame(step = "excluded samples", samples = nrow(samples), detail = paste(ex, collapse = ", ")))
    say("Excluded on request: ", paste(ex, collapse = ", "))
  }

  levels_found <- unique(na.omit(as.character(samples[[opt$group]])))
  contrasts <- parse_contrasts(opt, levels_found)
  used_levels <- unique(unlist(contrasts))
  base <- if (nzchar(opt$reference)) opt$reference else contrasts[[1]][2]
  lv <- c(base, sort(setdiff(used_levels, base)))
  samples <- samples[as.character(samples[[opt$group]]) %in% lv, , drop = FALSE]
  log <- rbind(log, data.frame(step = "groups in the contrasts", samples = nrow(samples), detail = paste(lv, collapse = ", ")))

  design_vars <- c(if (nzchar(opt$pair_by)) opt$pair_by, covs, opt$group)
  incomplete <- !stats::complete.cases(samples[, design_vars, drop = FALSE])
  if (any(incomplete)) {
    note(sum(incomplete), " sample(s) removed because of missing values in ", paste(design_vars, collapse = ", "), ": ",
         paste(utils::head(samples[[sc]][incomplete], 10), collapse = ", "), if (sum(incomplete) > 10) ", ...")
    samples <- samples[!incomplete, , drop = FALSE]
    log <- rbind(log, data.frame(step = "complete design variables", samples = nrow(samples), detail = paste(design_vars, collapse = ", ")))
  }

  say("Reading the count table: ", opt$counts)
  ct <- read_table_any(opt$counts, "count table")
  id_col <- if (nzchar(opt$id_column)) opt$id_column else names(ct)[1]
  if (!id_col %in% names(ct)) die("the count table has no column '", id_col, "'. Its first columns: ", paste(utils::head(names(ct), 8), collapse = ", "))
  ids <- as.character(ct[[id_col]])
  htseq <- startsWith(ids, "__")
  if (any(htseq)) { note(sum(htseq), " HTSeq summary rows (", paste(ids[htseq], collapse = ", "), ") were removed from the count table."); ct <- ct[!htseq, , drop = FALSE]; ids <- ids[!htseq] }
  if (anyNA(ids) || anyDuplicated(ids)) die("gene IDs in column '", id_col, "' are missing or duplicated (", sum(duplicated(ids)), " duplicates); use --id-column to choose another column.")
  sym_in_table <- if (nzchar(opt$symbol_column)) {
    if (!opt$symbol_column %in% names(ct)) die("the count table has no column '", opt$symbol_column, "'.")
    as.character(ct[[opt$symbol_column]])
  } else NULL
  in_both <- intersect(samples[[sc]], names(ct))
  if (!length(in_both))
    die("no sample name of the sample sheet is a column of the count table.\n  Sample sheet: ",
        paste(utils::head(samples[[sc]], 5), collapse = ", "), " ...\n  Count table : ",
        paste(utils::head(setdiff(names(ct), id_col), 5), collapse = ", "), " ...\n  Rename one so that they match exactly.")
  missing_s <- setdiff(samples[[sc]], names(ct))
  if (length(missing_s)) {
    note(length(missing_s), " sample(s) of the sample sheet are not in the count table and were left out: ", paste(utils::head(missing_s, 10), collapse = ", "))
    samples <- samples[samples[[sc]] %in% in_both, , drop = FALSE]
    log <- rbind(log, data.frame(step = "present in the count table", samples = nrow(samples), detail = ""))
  }
  cnt <- as.matrix(ct[, samples[[sc]], drop = FALSE])
  if (!is.numeric(cnt)) die("the sample columns of the count table are not all numbers.")
  rownames(cnt) <- ids
  if (anyNA(cnt)) die("the count table has empty or NA values in ", sum(!stats::complete.cases(cnt)), " genes.")
  if (any(cnt < 0)) die("the count table has negative values: these are not raw counts.")
  if (any(cnt != round(cnt))) { note("the counts are not whole numbers (e.g. estimated counts from RSEM or Salmon); they were rounded. Use raw counts where possible."); cnt <- round(cnt) }
  storage.mode(cnt) <- "integer"
  n_genes_in <- nrow(cnt)
  rm(ct)

  samples[[opt$group]] <- factor(as.character(samples[[opt$group]]), levels = lv)
  if (nzchar(opt$pair_by)) {
    samples[[opt$pair_by]] <- factor(as.character(samples[[opt$pair_by]]))
    pr <- table(samples[[opt$pair_by]]); single <- names(pr)[pr < 2]
    if (length(single)) {
      note(length(single), " ", opt$pair_by, " value(s) with a single sample were removed from the paired design: ", paste(utils::head(single, 10), collapse = ", "))
      samples <- samples[!samples[[opt$pair_by]] %in% single, , drop = FALSE]
      samples[[opt$pair_by]] <- droplevels(samples[[opt$pair_by]])
      cnt <- cnt[, samples[[sc]], drop = FALSE]
      log <- rbind(log, data.frame(step = paste("complete", opt$pair_by, "sets"), samples = nrow(samples), detail = paste(single, collapse = ", ")))
    }
  }
  tab_n <- table(samples[[opt$group]])
  if (any(tab_n < 2)) die("each group needs at least 2 samples; found: ", paste(names(tab_n), tab_n, sep = " = ", collapse = ", "))
  if (any(tab_n < 3)) note("fewer than 3 samples in a group (", paste(names(tab_n), tab_n, sep = " = ", collapse = ", "), "): results are fragile.")
  scaled <- character()
  for (v in covs) {
    if (is.character(samples[[v]]) || is.logical(samples[[v]])) samples[[v]] <- factor(samples[[v]])
    if (is.factor(samples[[v]])) samples[[v]] <- droplevels(samples[[v]])
    if (is.numeric(samples[[v]])) { samples[[v]] <- as.numeric(scale(samples[[v]])); scaled <- c(scaled, v) }
    if (is.factor(samples[[v]]) && nlevels(samples[[v]]) < 2) die("covariate '", v, "' has a single value in the samples used; remove it from --covariates.")
  }
  rownames(samples) <- samples[[sc]]
  design <- stats::reformulate(design_vars)
  mm <- stats::model.matrix(design, samples)
  if (qr(mm)$rank < ncol(mm))
    die("the design ", deparse(design), " cannot be estimated: some variables are confounded (they always change together, ",
        "e.g. a batch that contains only one group, or a covariate constant within each ", if (nzchar(opt$pair_by)) opt$pair_by else "pair", "). ",
        "Remove one of them from --covariates.")
  if (nrow(mm) - ncol(mm) < 2) die("the design ", deparse(design), " leaves fewer than 2 residual degrees of freedom (", nrow(mm), " samples, ", ncol(mm), " coefficients).")
  for (v in covs) if (is.factor(samples[[v]])) {                    # warn about unbalanced covariates
    tb <- table(samples[[opt$group]], samples[[v]])
    if (any(tb == 0)) note("covariate '", v, "' is unbalanced across the groups (some combinations are missing): ",
                           paste(apply(which(tb == 0, arr.ind = TRUE), 1, function(i) paste0(rownames(tb)[i[1]], "/", colnames(tb)[i[2]])), collapse = ", "), ".")
  }

  # gene symbols
  symbol <- if (!is.null(sym_in_table)) setNames(sym_in_table, ids) else setNames(rep(NA_character_, length(ids)), ids)
  if (nzchar(opt$annotation)) {
    an <- read_table_any(opt$annotation, "annotation")
    if (ncol(an) < 2) die("the annotation file needs two columns: gene ID and gene symbol.")
    m <- match(strip_version(ids), strip_version(as.character(an[[1]])))
    symbol <- setNames(as.character(an[[2]])[m], ids)
    say("Annotation: symbols for ", sum(!is.na(symbol) & nzchar(symbol)), " of ", length(ids), " genes")
  }
  symbol[!is.na(symbol) & !nzchar(symbol)] <- NA
  if (all(is.na(symbol)) && mean(grepl("^ENS[A-Z]*[0-9]{6,}|^[0-9]+$|^N[MR]_[0-9]+", ids)) < 0.5) {
    symbol <- setNames(ids, ids); say("Gene IDs look like gene symbols; using them as symbols")
  }
  list(samples = samples, counts = cnt, symbol = symbol, design = design, design_vars = design_vars, covs = covs,
       scaled = scaled, levels = lv, contrasts = contrasts, sample_log = log, n_genes_in = n_genes_in)
}

filter_genes <- function(prep, opt) {
  cnt <- prep$counts; grp <- prep$samples[[opt$group]]
  keep <- switch(opt$filter,
    filterbyexpr = edgeR::filterByExpr(edgeR::DGEList(cnt), group = grp,
                                       min.count = opt$min_count, min.total.count = opt$min_total_count, min.prop = opt$min_prop),
    cpm = { ms <- if (opt$min_samples > 0) opt$min_samples else min(table(grp)); rowSums(edgeR::cpm(cnt) >= opt$cpm_threshold) >= ms },
    none = rowSums(cnt) > 0)
  keep
}

plan_text <- function(prep, keep, opt) {
  tn <- table(prep$samples[[opt$group]])
  c("", "==================== PLAN ====================",
    paste0("Samples used     : ", nrow(prep$samples), "  (", paste(names(tn), tn, sep = " = ", collapse = ", "), ")"),
    paste0("Design           : ", deparse(prep$design)),
    paste0("Contrasts        : ", paste(vapply(prep$contrasts, function(x) paste(x[1], "vs", x[2]), ""), collapse = "; ")),
    paste0("Genes            : ", prep$n_genes_in, " in the table, ", sum(keep), " pass the filter (", opt$filter, ")"),
    paste0("Method           : ", opt$method, if (opt$lfc_test) " (tested against |log2 FC| > --lfc)" else "",
           "; cut-offs: adjusted p < ", opt$fdr, ", |log2 FC| > ", opt$lfc),
    paste0("Enrichment       : ", local({
      src <- c(vapply(setdiff(split_list(opt$genesets), c("none", "NONE")), function(g) if (tolower(g) == "hallmark") "MSigDB Hallmark (bundled)" else basename(g), ""),
               if (nzchar(opt$msigdb)) paste0("MSigDB ", split_list(opt$msigdb), " via msigdbr (", opt$species, ")"))
      if (length(src)) paste0("GSEA", if (opt$ora) " + ORA", " with ", paste(src, collapse = ", ")) else "none" })),
    paste0("Steps            : ", opt$steps, "; threads: ", opt$threads),
    paste0("Output folder    : ", normalizePath(opt$outdir, mustWork = FALSE)),
    "==============================================", "")
}

run_qc <- function(opt) {
  step_timer("qc")
  prep <- prepare_inputs(opt)
  keep <- filter_genes(prep, opt)
  say("Gene filter (", opt$filter, "): ", sum(keep), " of ", nrow(prep$counts), " genes kept")
  if (sum(keep) < 100) die("only ", sum(keep), " genes passed the filter; relax --min-count / --cpm-threshold or use --filter none.")
  if (sum(keep) < 1000) note("only ", sum(keep), " genes passed the expression filter (a targeted panel, or low depth?).")
  cnt <- prep$counts; samples <- prep$samples; grp <- samples[[opt$group]]
  lib <- colSums(cnt)
  dge <- edgeR::DGEList(cnt[keep, ], group = grp)
  norm_fun <- if (exists("normLibSizes", asNamespace("edgeR"))) edgeR::normLibSizes else edgeR::calcNormFactors
  dge <- norm_fun(dge, method = "TMM")

  # expression values for plots: DESeq2 VST for --method deseq2, TMM log-CPM otherwise
  if (opt$method == "deseq2") {
    dds0 <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(cnt[keep, ], samples, prep$design))
    expr <- SummarizedExperiment::assay(DESeq2::vst(dds0, blind = TRUE)); expr_name <- "variance-stabilised expression (DESeq2 vst, blind)"
  } else {
    expr <- edgeR::cpm(dge, log = TRUE, prior.count = 2); expr_name <- "log2 counts per million (TMM, prior count 2)"
  }
  rm_vars <- split_list(opt$display_remove); if (!length(rm_vars) && nzchar(opt$pair_by)) rm_vars <- opt$pair_by
  expr_disp <- expr
  if (length(rm_vars)) {
    keep_mm <- stats::model.matrix(stats::reformulate(opt$group), samples)
    b1 <- samples[[rm_vars[1]]]; b2 <- if (length(rm_vars) > 1) samples[[rm_vars[2]]] else NULL
    expr_disp <- limma::removeBatchEffect(expr, batch = b1, batch2 = b2, design = keep_mm)
  }

  # sample QC table
  cc <- stats::cor(expr)
  med_cor <- vapply(seq_len(ncol(cc)), function(i) { same <- grp == grp[i]; same[i] <- FALSE; if (any(same)) stats::median(cc[same, i]) else NA_real_ }, 0)
  flag <- stats::ave(med_cor, grp, FUN = function(x) if (length(x) >= 4) x < stats::median(x) - 3 * stats::mad(x) else rep(FALSE, length(x)))
  sqc <- data.frame(sample = colnames(cnt), group = grp, reads_assigned = lib, reads_M = round(lib / 1e6, 2),
                    genes_detected = colSums(cnt > 0), tmm_factor = round(dge$samples$norm.factors, 3),
                    median_corr_within_group = round(med_cor, 4), low_depth = lib < 0.25 * stats::median(lib),
                    low_correlation = as.logical(flag), check.names = FALSE)
  if (any(sqc$low_depth)) note(sum(sqc$low_depth), " sample(s) have fewer than a quarter of the median reads: ", paste(sqc$sample[sqc$low_depth], collapse = ", "), ". Kept; check the QC figures.")
  if (any(sqc$low_correlation)) note(sum(sqc$low_correlation), " sample(s) correlate poorly with their own group (3 MADs below the group median): ", paste(sqc$sample[sqc$low_correlation], collapse = ", "), ". Kept; check the PCA.")

  # PCA and its association with the recorded variables
  top <- utils::head(order(-matrixStats::rowVars(expr)), 500)
  pc <- stats::prcomp(t(expr[top, ]))
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  vars <- unique(c(opt$group, prep$covs, if (nzchar(opt$pair_by)) opt$pair_by))
  npc <- min(5, ncol(pc$x))
  assoc <- sapply(c(vars, "log10_library_size"), function(v) {
    x <- if (v == "log10_library_size") log10(lib) else samples[[v]]
    vapply(seq_len(npc), function(k) summary(stats::lm(pc$x[, k] ~ x))$r.squared, 0) })
  assoc <- matrix(assoc, nrow = npc, dimnames = list(paste0("PC", seq_len(npc), " (", ve[seq_len(npc)], "%)"), c(vars, "log10_library_size")))

  # ---- QC figures ----
  qdir <- ensure_dir("qc", "figures"); tdir <- ensure_dir("qc", "tables")
  .figs$list <- list()
  cols <- group_colours(levels(grp)); n_s <- ncol(cnt); show_names <- n_s <= 40
  ld <- data.frame(sample = names(lib), reads = lib / 1e6, group = grp)
  ld$sample <- factor(ld$sample, levels = ld$sample[order(ld$group, ld$reads)])
  p <- ggplot2::ggplot(ld, ggplot2::aes(sample, reads, fill = group)) + ggplot2::geom_col(width = 0.85) +
    ggplot2::geom_hline(yintercept = 0.25 * stats::median(ld$reads), linetype = "dashed", colour = "grey40") +
    ggplot2::scale_fill_manual(values = cols) + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = if (show_names) NULL else paste(n_s, "samples"), y = "Reads assigned to genes (millions)") + theme_pub() +
    ggplot2::theme(axis.text.x = if (show_names) ggplot2::element_text(angle = 60, hjust = 1, size = 10) else ggplot2::element_blank(),
                   axis.ticks.x = if (show_names) ggplot2::element_line() else ggplot2::element_blank())
  save_fig(p, qdir, "qc01_library_sizes", 8, 4.8, "Reads assigned to genes per sample, sorted within each group. Dashed line: a quarter of the median; samples below it are listed in the notes.", "qc")

  dens <- data.frame(value = c(as.vector(edgeR::cpm(cnt, log = TRUE, prior.count = 2)), as.vector(edgeR::cpm(dge, log = TRUE, prior.count = 2))),
                     sample = rep(c(rep(colnames(cnt), each = nrow(cnt)), rep(colnames(cnt), each = sum(keep)))),
                     set = factor(c(rep("all genes", length(cnt)), rep("after filter, TMM", sum(keep) * ncol(cnt))), levels = c("all genes", "after filter, TMM")),
                     group = c(rep(grp, each = nrow(cnt)), rep(grp, each = sum(keep))))
  p <- ggplot2::ggplot(dens, ggplot2::aes(value, group = sample, colour = group)) + ggplot2::geom_density(linewidth = 0.3) +
    ggplot2::facet_wrap(~set, scales = "free_y") + ggplot2::scale_colour_manual(values = cols) +
    ggplot2::labs(x = "log2 counts per million", y = "Density") + theme_pub()
  save_fig(p, qdir, "qc02_expression_distributions", 10, 4.6, paste0("Distribution of log2 counts per million in every sample, for all ", nrow(cnt),
           " genes (left) and for the ", sum(keep), " genes kept by the filter after TMM normalisation (right). The filter removes the peak of unexpressed genes; after normalisation, curves should overlap."), "qc")

  shape_var <- if (length(prep$covs) && is.factor(samples[[prep$covs[1]]]) && nlevels(samples[[prep$covs[1]]]) <= 6) prep$covs[1] else NULL
  pd <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], group = grp, sample = rownames(pc$x))
  if (!is.null(shape_var)) pd$shape <- samples[[shape_var]]
  p <- ggplot2::ggplot(pd, ggplot2::aes(PC1, PC2, colour = group)) +
    (if (is.null(shape_var)) ggplot2::geom_point(size = 2.8, alpha = 0.85) else ggplot2::geom_point(ggplot2::aes(shape = shape), size = 2.8, alpha = 0.85)) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::labs(x = paste0("PC1 (", ve[1], "% of variance)"), y = paste0("PC2 (", ve[2], "% of variance)"), shape = shape_var) + theme_pub()
  if (n_s <= 30) p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = sample), size = 3.4, show.legend = FALSE, max.overlaps = Inf, seed = opt$seed)
  save_fig(p, qdir, "qc03_PCA", 7, 5.6, paste0("Principal component analysis of ", n_s, " samples on the 500 most variable genes (", expr_name, ")",
           if (!is.null(shape_var)) paste0("; shape: ", shape_var) else "", ". Samples should group by condition; isolated samples deserve a check."), "qc")

  rs <- t(assoc); rs_lab <- matrix(sprintf("%.2f", rs), nrow = nrow(rs))
  save_fig(pheatmap_to(rs, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = rs_lab, number_color = "black",
                       color = grDevices::colorRampPalette(c("white", "#FDD49E", "#D7301F"))(100), breaks = seq(0, 1, length.out = 101),
                       border_color = "grey85", fontsize = 13, fontsize_number = 12, angle_col = 0),
           qdir, "qc04_PCA_associations", 7.5, 1.6 + 0.6 * nrow(rs),
           "Share of each principal component explained by each recorded variable (R-squared of a one-variable linear model). A technical variable (batch, library size) on PC1 or PC2 should be in the design.", "qc")

  ann <- data.frame(row.names = colnames(expr), group = grp)
  save_fig(pheatmap_to(cc, annotation_col = ann, annotation_row = ann, annotation_names_row = FALSE, annotation_names_col = FALSE,
                       annotation_colors = list(group = cols), show_rownames = show_names, show_colnames = show_names, border_color = NA,
                       color = grDevices::colorRampPalette(c("#F7FBFF", "#6BAED6", "#08306B"))(100), fontsize = 12,
                       treeheight_row = 30, treeheight_col = 30),
           qdir, "qc05_sample_correlation", 8, 7, paste0("Pearson correlation between samples (", expr_name, ", all ", nrow(expr),
           " filtered genes), with hierarchical clustering. The colour bar marks the group."), "qc")

  utils::write.csv(sqc, file.path(tdir, "sample_qc.csv"), row.names = FALSE)
  utils::write.csv(data.frame(variable = colnames(assoc), round(t(assoc), 3), check.names = FALSE), file.path(tdir, "pca_associations.csv"), row.names = FALSE)
  utils::write.csv(prep$sample_log, file.path(tdir, "sample_selection.csv"), row.names = FALSE)
  utils::write.csv(data.frame(filter = opt$filter, genes_in_table = prep$n_genes_in, genes_kept = sum(keep), genes_removed = sum(!keep)),
                   file.path(tdir, "gene_filter.csv"), row.names = FALSE)
  utils::write.csv(samples, file.path(tdir, "samples_used.csv"), row.names = FALSE)
  gz <- gzfile(file.path(tdir, "expression_for_plots.csv.gz"), "w")
  utils::write.csv(data.frame(gene_id = rownames(expr), symbol = prep$symbol[rownames(expr)], round(expr, 4), check.names = FALSE), gz, row.names = FALSE); close(gz)

  qc <- c(prep[c("samples", "symbol", "design", "design_vars", "covs", "scaled", "levels", "contrasts", "sample_log", "n_genes_in")],
          list(counts = cnt[keep, , drop = FALSE], lib = lib, keep_n = sum(keep), expr = expr, expr_disp = expr_disp, expr_name = expr_name,
               rm_vars = rm_vars, sample_qc = sqc, assoc = assoc, pca_var = ve, figs = .figs$list, notes_saved = .state$notes,
               input_opts = opt[c("counts", "samples", "sample_filter", "exclude_samples", "group", "reference", "test", "contrasts",
                                  "covariates", "pair_by", "filter", "min_count", "min_total_count", "min_prop", "cpm_threshold", "min_samples", "method")]))
  save_checkpoint(qc, "qc")
  step_timer("qc", start = FALSE)
  qc
}
