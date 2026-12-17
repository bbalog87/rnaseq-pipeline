# =============================================================================
# step_de.R: differential expression for every contrast with DESeq2, edgeR or
# limma-voom, harmonised result tables, and the per-contrast figures.
# =============================================================================

contrast_name <- function(cn) safe_name(paste0(cn[1], "_vs_", cn[2]))

# contrast vector over the columns of the design matrix
contrast_vector <- function(mm, group, cn, base) {
  v <- setNames(numeric(ncol(mm)), colnames(mm))
  for (k in 1:2) if (cn[k] != base) {
    col <- paste0(group, cn[k])
    if (!col %in% colnames(mm)) die("internal: coefficient ", col, " not in the design matrix.")
    v[col] <- if (k == 1) 1 else -1
  }
  v
}

bpparam <- function(n) {
  if (n <= 1 || !requireNamespace("BiocParallel", quietly = TRUE)) return(NULL)
  if (.Platform$OS.type == "windows") BiocParallel::SnowParam(workers = n) else BiocParallel::MulticoreParam(workers = n)
}

fit_deseq2 <- function(qc, opt) {
  say("DESeq2: fitting ", nrow(qc$counts), " genes x ", ncol(qc$counts), " samples, ", opt$threads, " thread(s) (the slow step)")
  dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(qc$counts, qc$samples, qc$design))
  bp <- bpparam(opt$threads)
  dds <- if (is.null(bp)) DESeq2::DESeq(dds, quiet = TRUE) else DESeq2::DESeq(dds, quiet = TRUE, parallel = TRUE, BPPARAM = bp)
  list(model = dds, norm = DESeq2::counts(dds, normalized = TRUE), norm_name = "DESeq2-normalised count")
}

test_deseq2 <- function(fit, cn, qc, opt) {
  dds <- fit$model; g <- opt$group; base <- qc$levels[1]
  res <- DESeq2::results(dds, contrast = c(g, cn[1], cn[2]), alpha = opt$fdr,
                         lfcThreshold = if (opt$lfc_test) opt$lfc else 0, altHypothesis = "greaterAbs")
  lfc <- res$log2FoldChange; used <- "none"
  if (opt$shrink != "none") {
    type <- opt$shrink
    coef <- make.names(paste0(g, "_", cn[1], "_vs_", cn[2]))
    if (type == "apeglm" && (!requireNamespace("apeglm", quietly = TRUE) || cn[2] != base || !coef %in% DESeq2::resultsNames(dds))) {
      type <- if (requireNamespace("ashr", quietly = TRUE)) "ashr" else "normal"
      note(cn[1], " vs ", cn[2], ": apeglm shrinkage needs the denominator to be the reference level and the apeglm package; '", type, "' shrinkage used instead.")
    }
    if (type == "ashr" && !requireNamespace("ashr", quietly = TRUE)) { type <- "normal"; note("package ashr not installed: 'normal' shrinkage used.") }
    shr <- tryCatch(suppressMessages(if (type == "apeglm") DESeq2::lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
                                     else DESeq2::lfcShrink(dds, contrast = c(g, cn[1], cn[2]), type = type, quiet = TRUE)),
                    error = function(e) { note("fold-change shrinkage (", type, ") failed for ", cn[1], " vs ", cn[2], ": ", conditionMessage(e), "; unshrunk values used."); NULL })
    if (!is.null(shr)) { lfc <- shr$log2FoldChange; used <- type }
  }
  data.frame(gene_id = rownames(res), mean_expr = res$baseMean, log2FC = lfc, log2FC_raw = res$log2FoldChange,
             lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj, stringsAsFactors = FALSE) |>
    structure(shrink = used, mean_name = "mean normalised count (DESeq2 baseMean)", stat_name = "Wald statistic")
}

fit_edger <- function(qc, opt) {
  say("edgeR: quasi-likelihood fit of ", nrow(qc$counts), " genes x ", ncol(qc$counts), " samples")
  mm <- stats::model.matrix(qc$design, qc$samples)
  y <- edgeR::DGEList(qc$counts)
  norm_fun <- if (exists("normLibSizes", asNamespace("edgeR"))) edgeR::normLibSizes else edgeR::calcNormFactors
  y <- norm_fun(y, method = "TMM")
  y <- edgeR::estimateDisp(y, mm, robust = TRUE)
  fit <- edgeR::glmQLFit(y, mm, robust = TRUE)
  list(model = fit, mm = mm, norm = edgeR::cpm(y), norm_name = "counts per million (TMM)", bcv = sqrt(y$common.dispersion))
}

test_edger <- function(fit, cn, qc, opt) {
  cv <- contrast_vector(fit$mm, opt$group, cn, qc$levels[1])
  tt <- if (opt$lfc_test) edgeR::glmTreat(fit$model, contrast = cv, lfc = opt$lfc) else edgeR::glmQLFTest(fit$model, contrast = cv)
  r <- edgeR::topTags(tt, n = Inf, sort.by = "none")$table
  stat <- if ("F" %in% names(r)) sign(r$logFC) * sqrt(pmax(r$F, 0)) else sign(r$logFC) * stats::qnorm(r$PValue / 2, lower.tail = FALSE)
  data.frame(gene_id = rownames(r), mean_expr = r$logCPM, log2FC = r$logFC, log2FC_raw = r$logFC, lfcSE = NA_real_,
             stat = stat, pvalue = r$PValue, padj = r$FDR, stringsAsFactors = FALSE) |>
    structure(shrink = "none", mean_name = "average log2 CPM", stat_name = "signed square root of the QL F statistic")
}

fit_limma <- function(qc, opt) {
  say("limma-voom", if (opt$limma_weights) " with sample quality weights", ": ", nrow(qc$counts), " genes x ", ncol(qc$counts), " samples")
  mm <- stats::model.matrix(qc$design, qc$samples)
  y <- edgeR::DGEList(qc$counts)
  norm_fun <- if (exists("normLibSizes", asNamespace("edgeR"))) edgeR::normLibSizes else edgeR::calcNormFactors
  y <- norm_fun(y, method = "TMM")
  v <- if (opt$limma_weights) limma::voomWithQualityWeights(y, mm) else limma::voom(y, mm)
  fit <- limma::lmFit(v, mm)
  sw <- if (opt$limma_weights) setNames(round(v$targets$sample.weights, 3), colnames(v)) else NULL
  list(model = fit, mm = mm, norm = edgeR::cpm(y), norm_name = "counts per million (TMM)", sample_weights = sw)
}

test_limma <- function(fit, cn, qc, opt) {
  cv <- contrast_vector(fit$mm, opt$group, cn, qc$levels[1])
  f2 <- limma::contrasts.fit(fit$model, matrix(cv, ncol = 1, dimnames = list(names(cv), "c")))
  if (opt$lfc_test) {
    f2 <- tryCatch(limma::treat(f2, lfc = opt$lfc), error = function(e) limma::treat(f2, fc = 2^opt$lfc))
    r <- limma::topTreat(f2, coef = 1, number = Inf, sort.by = "none")
  } else {
    f2 <- limma::eBayes(f2)
    r <- limma::topTable(f2, coef = 1, number = Inf, sort.by = "none")
  }
  data.frame(gene_id = rownames(r), mean_expr = r$AveExpr, log2FC = r$logFC, log2FC_raw = r$logFC, lfcSE = NA_real_,
             stat = r$t, pvalue = r$P.Value, padj = r$adj.P.Val, stringsAsFactors = FALSE) |>
    structure(shrink = "none", mean_name = "average log2 CPM (voom)", stat_name = "moderated t")
}

run_de <- function(qc, opt) {
  step_timer("de")
  if (!identical(qc$input_opts$method, opt$method) && opt$method == "deseq2")
    note("the qc step used --method ", qc$input_opts$method, " (log-CPM for the QC plots); the de step uses deseq2.")
  .figs$list <- list()
  fit <- switch(opt$method, deseq2 = fit_deseq2(qc, opt), edger = fit_edger(qc, opt), limma = fit_limma(qc, opt))
  tester <- switch(opt$method, deseq2 = test_deseq2, edger = test_edger, limma = test_limma)
  results <- list(); summ <- list()
  for (cn in qc$contrasts) {
    nm <- contrast_name(cn)
    say("Contrast ", cn[1], " vs ", cn[2])
    tab <- tester(fit, cn, qc, opt)
    attrs <- attributes(tab)[c("shrink", "mean_name", "stat_name")]
    tab$symbol <- unname(qc$symbol[tab$gene_id])
    tab$significant <- !is.na(tab$padj) & tab$padj < opt$fdr & (opt$lfc_test | abs(tab$log2FC) > opt$lfc)
    tab$direction <- ifelse(!tab$significant, "not significant", ifelse(tab$log2FC > 0, paste("higher in", cn[1]), paste("higher in", cn[2])))
    tab <- tab[order(tab$padj, -abs(tab$stat), na.last = TRUE), c("gene_id", "symbol", "mean_expr", "log2FC", "log2FC_raw", "lfcSE", "stat", "pvalue", "padj", "significant", "direction")]
    for (k in c("mean_expr", "log2FC", "log2FC_raw", "lfcSE")) tab[[k]] <- round(tab[[k]], 4)
    n_up <- sum(tab$significant & tab$log2FC > 0); n_dn <- sum(tab$significant & tab$log2FC < 0)
    result("  significant: ", n_up, " higher in ", cn[1], ", ", n_dn, " higher in ", cn[2], " (", sum(!is.na(tab$padj)), " genes tested)")
    if (n_up + n_dn == 0) note(cn[1], " vs ", cn[2], ": no gene passes the cut-offs.")
    cdir <- ensure_dir("contrasts", nm, "tables")
    utils::write.csv(tab, file.path(cdir, "de_results.csv"), row.names = FALSE)
    utils::write.csv(utils::head(tab[tab$significant, ], 100), file.path(cdir, "top100_significant.csv"), row.names = FALSE)
    results[[nm]] <- c(list(table = tab, contrast = cn, n_up = n_up, n_down = n_dn, n_tested = sum(!is.na(tab$padj)),
                            n_na = sum(is.na(tab$padj))), attrs)
    summ[[nm]] <- data.frame(contrast = paste(cn[1], "vs", cn[2]), numerator = cn[1], denominator = cn[2],
                             samples_numerator = sum(qc$samples[[opt$group]] == cn[1]), samples_denominator = sum(qc$samples[[opt$group]] == cn[2]),
                             genes_tested = sum(!is.na(tab$padj)), up = n_up, down = n_dn, method = opt$method, fold_change_shrinkage = attrs$shrink)
    de_figures(tab, cn, nm, qc, fit, attrs, opt)
  }
  summary <- do.call(rbind, summ); rownames(summary) <- NULL
  sdir <- ensure_dir("summary")
  utils::write.csv(summary, file.path(sdir, "de_summary.csv"), row.names = FALSE)
  gz <- gzfile(file.path(sdir, "normalised_expression.csv.gz"), "w")
  utils::write.csv(data.frame(gene_id = rownames(fit$norm), symbol = qc$symbol[rownames(fit$norm)], round(fit$norm, 3), check.names = FALSE), gz, row.names = FALSE); close(gz)
  if (!is.null(fit$sample_weights)) utils::write.csv(data.frame(sample = names(fit$sample_weights), voom_quality_weight = fit$sample_weights), file.path(sdir, "limma_sample_weights.csv"), row.names = FALSE)
  if (length(qc$contrasts) > 1) {
    sl <- rbind(data.frame(contrast = summary$contrast, n = summary$up, dir = "up (higher in numerator)"),
                data.frame(contrast = summary$contrast, n = -summary$down, dir = "down (higher in denominator)"))
    p <- ggplot2::ggplot(sl, ggplot2::aes(n, contrast, fill = dir)) + ggplot2::geom_col(width = 0.7) + ggplot2::geom_vline(xintercept = 0) +
      ggplot2::scale_fill_manual(values = c("#0072B2", "#D55E00")) + ggplot2::scale_x_continuous(labels = abs) +
      ggplot2::labs(x = "Significant genes", y = NULL) + theme_pub()
    save_fig(p, file.path(sdir), "de_summary", 8.5, 1.8 + 0.6 * nrow(summary), paste0("Number of significant genes per contrast (adjusted p < ", opt$fdr,
             if (!opt$lfc_test) paste0(", |log2 FC| > ", opt$lfc) else paste0(", tested against |log2 FC| > ", opt$lfc), ", ", opt$method, ")."), "summary")
  }
  de <- list(results = results, summary = summary, method = opt$method, fdr = opt$fdr, lfc = opt$lfc, lfc_test = opt$lfc_test,
             norm_name = fit$norm_name, bcv = fit$bcv, sample_weights = fit$sample_weights, figs = .figs$list, notes_saved = .state$notes,
             opts = opt[c("method", "fdr", "lfc", "lfc_test", "shrink", "limma_weights")])
  save_checkpoint(de, "de")
  step_timer("de", start = FALSE)
  de
}

de_figures <- function(tab, cn, nm, qc, fit, attrs, opt) {
  fdir <- file.path(opt$outdir, "contrasts", nm, "figures"); sec <- nm
  dcol <- direction_colours(cn[1], cn[2])
  md <- tab[!is.na(tab$padj), ]; md <- md[order(md$significant), ]
  lab_axis <- bquote(log[2]~"fold change ("*.(cn[1])*" / "*.(cn[2])*")")
  md$xm <- if (opt$method == "deseq2") log10(md$mean_expr + 1) else md$mean_expr
  p <- ggplot2::ggplot(md, ggplot2::aes(xm, log2FC, colour = direction)) + ggplot2::geom_point(size = 0.9, alpha = 0.7) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey30") + ggplot2::scale_colour_manual(values = dcol) +
    ggplot2::labs(x = if (opt$method == "deseq2") expression(log[10]~"mean normalised count") else "Average log2 CPM", y = lab_axis) +
    theme_pub() + ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1)))
  save_fig(p, fdir, "01_MA_plot", 7, 5.2, paste0("MA plot (M = log2 fold change, A = average expression) for ", nrow(md), " tested genes. ",
           if (attrs$shrink != "none") paste0("Fold changes shrunk with ", attrs$shrink, ", so noisy low-count genes do not show large changes. ") else "",
           "Coloured: significant. The cloud should be centred on zero."), sec)

  vd <- md; vd$mlp <- -log10(vd$padj); cap <- max(vd$mlp[is.finite(vd$mlp)], 1); vd$mlp[!is.finite(vd$mlp)] <- cap
  lab <- utils::head(vd[vd$significant, ], opt$label_top); lab$label <- ifelse(is.na(lab$symbol), lab$gene_id, lab$symbol)
  p <- ggplot2::ggplot(vd, ggplot2::aes(log2FC, mlp, colour = direction)) + ggplot2::geom_point(size = 1, alpha = 0.7) +
    ggplot2::geom_hline(yintercept = -log10(opt$fdr), linetype = "dashed", colour = "grey50") +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = label), size = 4, fontface = "italic", colour = "black", max.overlaps = Inf,
                             box.padding = 0.6, min.segment.length = 0, segment.colour = "grey40", seed = opt$seed, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = dcol) + ggplot2::labs(x = lab_axis, y = expression(-log[10]~"adjusted p-value")) +
    theme_pub() + ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1)))
  if (opt$lfc > 0 && !opt$lfc_test) p <- p + ggplot2::geom_vline(xintercept = c(-opt$lfc, opt$lfc), linetype = "dashed", colour = "grey50")
  n_up <- sum(tab$significant & tab$log2FC > 0); n_dn <- sum(tab$significant & tab$log2FC < 0)
  save_fig(p, fdir, "02_volcano", 7.5, 6, paste0("Volcano plot of ", cn[1], " vs ", cn[2], ": ", n_up, " genes higher in ", cn[1], " and ", n_dn,
           " higher in ", cn[2], ". Dashed lines: cut-offs. Labelled: up to ", opt$label_top, " significant genes with the smallest adjusted p-values."), sec)

  p <- ggplot2::ggplot(tab[!is.na(tab$pvalue), ], ggplot2::aes(pvalue)) + ggplot2::geom_histogram(breaks = seq(0, 1, 0.025), fill = "grey55", colour = "white") +
    ggplot2::labs(x = "p-value", y = "Genes") + theme_pub()
  save_fig(p, fdir, "03_pvalue_histogram", 6.5, 4.4, "Distribution of p-values: a flat part (genes without a difference) with a peak at 0 (genes with a difference) indicates a well-specified model. A hump in the middle or a peak at 1 suggests a missing covariate or a wrong model.", sec)

  in_c <- qc$samples[[opt$group]] %in% cn
  ids <- utils::head(tab$gene_id[tab$significant], opt$heatmap_genes); if (length(ids) < 2) ids <- utils::head(tab$gene_id[!is.na(tab$padj)], opt$heatmap_genes)
  z <- qc$expr_disp[ids, in_c, drop = FALSE]; z <- t(scale(t(z))); z[is.na(z)] <- 0; z[z > 3] <- 3; z[z < -3] <- -3
  rownames(z) <- make.unique(ifelse(is.na(qc$symbol[ids]), ids, qc$symbol[ids]))
  gsub_ <- droplevels(qc$samples[[opt$group]][in_c]); ord <- order(factor(gsub_, levels = rev(cn)))
  ann <- data.frame(row.names = colnames(z), group = gsub_)
  save_fig(pheatmap_to(z[, ord, drop = FALSE], cluster_cols = FALSE, annotation_col = ann, annotation_names_col = FALSE,
                       annotation_colors = list(group = group_colours(qc$levels)[levels(gsub_)]), show_colnames = sum(in_c) <= 40,
                       color = grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101), breaks = seq(-3, 3, length.out = 102),
                       border_color = NA, fontsize = 12, fontsize_row = if (length(ids) > 60) 7 else 10, treeheight_row = 25,
                       gaps_col = sum(gsub_ == cn[2])),
           fdir, "04_heatmap_top_genes", 8, max(6, 0.17 * length(ids) + 2), paste0("The ", length(ids), " most significant genes (rows, clustered) as z-scores of ",
           qc$expr_name, " (capped at +/-3), samples ordered by group", if (length(qc$rm_vars)) paste0("; differences between ", paste(qc$rm_vars, collapse = ", "), " values removed for display only (the test models them)") else "",
           ". Genes selected by this comparison will separate the groups: the figure shows the pattern, it is not independent evidence."), sec)

  t6 <- utils::head(tab$gene_id[tab$significant], 6); if (!length(t6)) t6 <- utils::head(tab$gene_id, 6)
  nn <- fit$norm[t6, in_c, drop = FALSE]
  bd <- data.frame(gene = rep(ifelse(is.na(qc$symbol[t6]), t6, qc$symbol[t6]), times = sum(in_c)), value = as.vector(nn) + 1,
                   group = rep(gsub_, each = length(t6)))
  bd$gene <- factor(bd$gene, levels = unique(ifelse(is.na(qc$symbol[t6]), t6, qc$symbol[t6])))
  p <- ggplot2::ggplot(bd, ggplot2::aes(group, value, colour = group)) + ggplot2::geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey30") +
    ggplot2::geom_jitter(width = 0.18, size = 1.4, alpha = 0.7) + ggplot2::scale_y_log10() + ggplot2::facet_wrap(~gene, scales = "free_y", nrow = 2) +
    ggplot2::scale_colour_manual(values = group_colours(qc$levels)) + ggplot2::labs(x = NULL, y = paste0(sub("^(.)", "\\U\\1", fit$norm_name, perl = TRUE), " + 1 (log scale)")) +
    theme_pub() + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  save_fig(p, fdir, "05_top_genes", 9, 6, paste0(sub("^(.)", "\\U\\1", fit$norm_name, perl = TRUE), "s of the ", length(t6), " most significant genes; boxes: median and interquartile range; points: samples."), sec)
}
