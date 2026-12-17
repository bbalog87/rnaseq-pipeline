# =============================================================================
# step_enrich.R: gene set enrichment for every contrast and every gene set collection:
#   GSEA (fgsea, all tested genes ranked) and, with --ora, over-representation
#   analysis (fgsea::fora) of the up and the down genes against the tested genes.
# =============================================================================

pretty_set <- function(x) gsub("_", " ", sub("^(HALLMARK|KEGG|KEGG_MEDICUS|REACTOME|WP|BIOCARTA|PID|GOBP|GOCC|GOMF)_", "", x))
collection_name <- function(f) safe_name(sub("\\.gmt$", "", basename(f), ignore.case = TRUE))

# ---- gene set sources -------------------------------------------------------------------------
# Every source becomes one collection: list(name, sets, label, file, md5).
#   hallmark      the MSigDB Hallmark collection bundled in genesets/ (human gene symbols, offline)
#   <file>.gmt    a GMT file of the user (any collection, any species, gene symbols)
#   --msigdb X    MSigDB collections fetched with msigdbr (internet on first use); each fetched
#                 collection is also written to <outdir>/genesets/ so the run can be repeated offline.
HALLMARK_GMT <- "MSigDB_Hallmark_v7.5.1_symbols.gmt"
bundled_hallmark <- function() file.path(.pipeline_dir, "genesets", HALLMARK_GMT)

md5_of <- function(f) unname(as.character(tools::md5sum(f)))

write_gmt <- function(sets, f, desc = "msigdbr")
  writeLines(vapply(names(sets), function(n) paste(c(n, desc, sets[[n]]), collapse = "\t"), ""), f)

fetch_msigdb <- function(spec, species) {
  if (!requireNamespace("msigdbr", quietly = TRUE))
    die("--msigdb needs the R package msigdbr (install.packages('msigdbr'); included in the conda environment and the container). ",
        "Alternatively give GMT files with --genesets.")
  parts <- strsplit(spec, ":", fixed = TRUE)[[1]]
  coll <- toupper(parts[1]); sub <- if (length(parts) > 1) toupper(paste(parts[-1], collapse = ":")) else NULL
  f <- names(formals(msigdbr::msigdbr))
  args <- list(species = species)
  if ("collection" %in% f) { args$collection <- coll; if (!is.null(sub)) args$subcollection <- sub }
  else { args$category <- coll; if (!is.null(sub)) args$subcategory <- sub }
  df <- tryCatch(suppressMessages(do.call(msigdbr::msigdbr, args)), error = function(e)
    die("--msigdb ", spec, ": msigdbr could not provide these gene sets (", conditionMessage(e), "). ",
        "Check the name with msigdbr::msigdbr_collections() and the internet connection (needed on first use)."))
  if (!nrow(df)) die("--msigdb ", spec, ": no gene sets found for species '", species, "'. List the collections with msigdbr::msigdbr_collections().")
  kegg <- grepl("^KEGG_", df$gs_name) & !grepl("^KEGG_MEDICUS_", df$gs_name)
  if (any(kegg)) { note("--msigdb ", spec, ": ", length(unique(df$gs_name[kegg])), " KEGG legacy gene sets removed (KEGG licence)."); df <- df[!kegg, ] }
  sets <- lapply(split(df$gene_symbol, df$gs_name), function(x) sort(unique(x[!is.na(x) & nzchar(x)])))
  name <- safe_name(paste0("MSigDB_", gsub(":", "_", spec), "_", gsub(" ", "_", species)))
  f_out <- file.path(ensure_dir("genesets"), paste0(name, ".gmt")); write_gmt(sets, f_out)
  list(name = name, sets = sets, file = f_out, md5 = md5_of(f_out),
       label = paste0("MSigDB ", spec, " (", species, "; msigdbr ", utils::packageVersion("msigdbr"), ")"))
}

resolve_genesets <- function(opt) {
  out <- list()
  for (g in split_list(opt$genesets)) {
    if (tolower(g) == "none") next
    f <- if (tolower(g) == "hallmark") bundled_hallmark() else g
    if (!file.exists(f)) die("gene set file not found: ", f)
    sets <- fgsea::gmtPathways(f)
    out[[length(out) + 1]] <- list(name = collection_name(f), sets = sets, file = normalizePath(f), md5 = md5_of(f),
      label = if (tolower(g) == "hallmark") "MSigDB Hallmark v7.5.1 (bundled)" else basename(f))
  }
  for (spec in split_list(opt$msigdb)) out[[length(out) + 1]] <- fetch_msigdb(spec, opt$species)
  out
}

rank_vector <- function(tab, how) {
  m <- switch(how, stat = tab$stat, logfc = tab$log2FC, signed_p = sign(tab$log2FC) * -log10(pmax(tab$pvalue, 1e-300)))
  ok <- !is.na(m) & !is.na(tab$symbol) & nzchar(tab$symbol)
  d <- data.frame(symbol = tab$symbol[ok], m = m[ok])
  d <- d[order(-abs(d$m)), ]; d <- d[!duplicated(d$symbol), ]
  setNames(d$m, d$symbol)
}

run_enrich <- function(qc, de, opt) {
  step_timer("enrich")
  .figs$list <- list()
  wanted <- setdiff(tolower(split_list(opt$genesets)), "none")
  if (!length(wanted) && !length(split_list(opt$msigdb))) {
    say("--genesets none: enrichment skipped."); out <- list(gsea = NULL, ora = NULL, figs = list(), gmts = NULL, genesets = list())
    save_checkpoint(out, "enrich"); step_timer("enrich", FALSE); return(out) }
  if (!requireNamespace("fgsea", quietly = TRUE)) die("package fgsea is needed for gene set enrichment. Install it (BiocManager::install('fgsea')) or run with --genesets none.")
  collections <- resolve_genesets(opt)
  .state$genesets <- lapply(collections, function(x) list(name = x$name, label = x$label, file = x$file, md5 = x$md5, n_sets = length(x$sets)))
  set.seed(opt$seed)
  all_gsea <- list(); all_ora <- list()
  for (cl in collections) {
    coll <- cl$name
    sets <- cl$sets
    say("Gene sets: ", cl$label, " (", length(sets), " sets)")
    for (nm in names(de$results)) {
      r <- de$results[[nm]]; tab <- r$table; cn <- r$contrast
      rk <- rank_vector(tab, opt$gsea_rank)
      cdir <- ensure_dir("contrasts", nm, "tables"); fdir <- file.path(opt$outdir, "contrasts", nm, "figures")
      if (length(rk) < 500) { note(nm, ": fewer than 500 genes with a symbol; enrichment skipped (give --annotation or --symbol-column)."); next }
      set_genes <- unique(unlist(sets)); cov <- mean(set_genes %in% names(rk))
      if (cov < 0.3) note(nm, " / ", coll, ": only ", round(100 * cov), "% of the genes in the gene sets are among the ranked genes; check that both use gene symbols of the same species.")
      invisible(utils::capture.output(gs <- suppressWarnings(fgsea::fgsea(sets, rk, minSize = opt$gsea_min_size, maxSize = opt$gsea_max_size, eps = 0, nproc = opt$threads))))
      gs <- as.data.frame(gs); gs <- gs[order(gs$padj, -abs(gs$NES)), ]
      gs$leadingEdge <- vapply(gs$leadingEdge, function(x) paste(utils::head(x, 25), collapse = ";"), "")
      gs <- data.frame(contrast = paste(cn[1], "vs", cn[2]), collection = coll, gs[, c("pathway", "size", "NES", "pval", "padj", "leadingEdge")], check.names = FALSE)
      utils::write.csv(gs, file.path(cdir, paste0("gsea_", coll, ".csv")), row.names = FALSE)
      all_gsea[[paste(nm, coll)]] <- gs
      n_sig <- sum(gs$padj < opt$enrich_fdr, na.rm = TRUE)
      result("  ", nm, ": ", n_sig, " of ", nrow(gs), " gene sets with adjusted p < ", opt$enrich_fdr)
      sig <- gs[!is.na(gs$padj) & gs$padj < opt$enrich_fdr, ]
      pick <- rbind(utils::head(sig[sig$NES > 0, ], 10), utils::head(sig[sig$NES < 0, ], 10))
      if (nrow(pick)) {
        pick$name <- factor(pretty_set(pick$pathway), levels = unique(pretty_set(pick$pathway)[order(pick$NES)]))
        pick$dir <- ifelse(pick$NES > 0, paste("higher in", cn[1]), paste("higher in", cn[2]))
        p <- ggplot2::ggplot(pick, ggplot2::aes(NES, name, fill = dir)) + ggplot2::geom_col(width = 0.75) + ggplot2::geom_vline(xintercept = 0, colour = "grey30") +
          ggplot2::scale_fill_manual(values = direction_colours(cn[1], cn[2])) + ggplot2::labs(x = "Normalised enrichment score (NES)", y = NULL) +
          theme_pub() + ggplot2::theme(axis.text.y = ggplot2::element_text(size = 11))
        save_fig(p, fdir, paste0("06_GSEA_", coll), 9, max(4, 0.32 * nrow(pick) + 1.8), paste0("Gene set enrichment analysis (fgsea), ", coll, ": genes ranked by ",
                 c(stat = "the test statistic", logfc = "log2 fold change", signed_p = "sign x -log10 p-value")[opt$gsea_rank], ". Shown: gene sets with adjusted p < ", opt$enrich_fdr,
                 " (up to 10 per direction); ", n_sig, " of ", nrow(gs), " tested sets pass."), nm)
      } else note(nm, " / ", coll, ": no gene set reached adjusted p < ", opt$enrich_fdr, " in GSEA.")

      if (opt$ora && exists("fora", asNamespace("fgsea"))) {
        univ <- unique(tab$symbol[!is.na(tab$padj) & !is.na(tab$symbol)])
        oras <- list()
        for (d in c("up", "down")) {
          genes <- unique(tab$symbol[tab$significant & !is.na(tab$symbol) & (if (d == "up") tab$log2FC > 0 else tab$log2FC < 0)])
          if (length(genes) < 5) { note(nm, ": fewer than 5 ", d, " genes with a symbol; ORA (", d, ") skipped."); next }
          o <- as.data.frame(fgsea::fora(sets, genes, univ, minSize = opt$gsea_min_size, maxSize = opt$gsea_max_size))
          o$overlapGenes <- vapply(o$overlapGenes, function(x) paste(utils::head(x, 25), collapse = ";"), "")
          oras[[d]] <- data.frame(contrast = paste(cn[1], "vs", cn[2]), collection = coll,
                                  genes = paste0(d, " (higher in ", if (d == "up") cn[1] else cn[2], ")"), n_genes = length(genes),
                                  o[, c("pathway", "size", "overlap", "pval", "padj", "overlapGenes")], check.names = FALSE)
        }
        if (length(oras)) {
          o <- do.call(rbind, oras); o <- o[order(o$padj), ]
          utils::write.csv(o, file.path(cdir, paste0("ora_", coll, ".csv")), row.names = FALSE)
          all_ora[[paste(nm, coll)]] <- o
          os <- o[!is.na(o$padj) & o$padj < opt$enrich_fdr, ]
          os <- do.call(rbind, lapply(split(os, os$genes), function(x) utils::head(x, 10)))
          if (!is.null(os) && nrow(os)) {
            os$name <- pretty_set(os$pathway); os$ratio <- os$overlap / os$size
            p <- ggplot2::ggplot(os, ggplot2::aes(-log10(padj), stats::reorder(name, -log10(padj)), size = overlap, colour = ratio)) + ggplot2::geom_point() +
              ggplot2::facet_wrap(~genes, scales = "free_y", ncol = 1) + ggplot2::scale_colour_gradient(low = "#9ECAE1", high = "#08519C", name = "overlap / size") +
              ggplot2::labs(x = expression(-log[10]~"adjusted p-value"), y = NULL, size = "genes in overlap") + theme_pub() +
              ggplot2::theme(axis.text.y = ggplot2::element_text(size = 11), legend.title = ggplot2::element_text(size = 12), legend.position = "right")
            save_fig(p, fdir, paste0("07_ORA_", coll), 9.5, max(4, 0.3 * nrow(os) + 2.5), paste0("Over-representation analysis (hypergeometric test, fgsea::fora), ", coll,
                     ": gene sets enriched among the significant up and down genes, against all tested genes as background. Adjusted p < ", opt$enrich_fdr, "; up to 10 per direction."), nm)
          }
        }
      } else if (opt$ora) note("this fgsea version has no fora(): ORA skipped. Update fgsea.")
    }
    # cross-contrast overview of one collection
    gl <- Filter(function(x) x$collection[1] == coll, all_gsea)
    if (length(gl) > 1) {
      allg <- do.call(rbind, gl)
      sig_sets <- unique(allg$pathway[!is.na(allg$padj) & allg$padj < opt$enrich_fdr])
      if (length(sig_sets) >= 2) {
        best <- tapply(allg$padj, allg$pathway, min, na.rm = TRUE)
        sig_sets <- utils::head(sig_sets[order(best[sig_sets])], 40)
        nes <- sapply(gl, function(x) x$NES[match(sig_sets, x$pathway)])
        pad <- sapply(gl, function(x) x$padj[match(sig_sets, x$pathway)])
        nes <- matrix(nes, nrow = length(sig_sets)); pad <- matrix(pad, nrow = length(sig_sets))
        colnames(nes) <- vapply(gl, function(x) x$contrast[1], ""); rownames(nes) <- pretty_set(sig_sets)
        nes[is.na(nes)] <- 0; star <- ifelse(!is.na(pad) & pad < opt$enrich_fdr, "*", "")
        lim <- max(abs(nes))
        col_lab <- sub(" vs ", "\nvs ", colnames(nes))
        save_fig(pheatmap_to(nes, display_numbers = star, number_color = "black", cluster_cols = ncol(nes) > 2, border_color = "grey85",
                             color = grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(101), breaks = seq(-lim, lim, length.out = 102),
                             fontsize = 11, fontsize_number = 14, angle_col = 0, labels_col = col_lab, cellwidth = 9 * max(nchar(sub(" vs .*", "", colnames(nes))), 16)),
                 ensure_dir("summary"), paste0("gsea_overview_", coll), 2.8 + 0.125 * ncol(nes) * max(nchar(sub(" vs .*", "", colnames(nes))), 16) + 0.075 * max(nchar(rownames(nes))), 2.4 + 0.22 * nrow(nes),
                 paste0("GSEA normalised enrichment scores of ", coll, " gene sets across the contrasts (red: higher in the numerator). Shown: up to 40 sets significant in at least one contrast; * adjusted p < ", opt$enrich_fdr, "."), "summary")
      }
    }
  }
  gsea <- if (length(all_gsea)) do.call(rbind, all_gsea) else NULL
  ora <- if (length(all_ora)) do.call(rbind, all_ora) else NULL
  if (!is.null(gsea)) { rownames(gsea) <- NULL; utils::write.csv(gsea, file.path(ensure_dir("summary"), "gsea_all_contrasts.csv"), row.names = FALSE) }
  if (!is.null(ora)) { rownames(ora) <- NULL; utils::write.csv(ora, file.path(ensure_dir("summary"), "ora_all_contrasts.csv"), row.names = FALSE) }
  out <- list(gsea = gsea, ora = ora, figs = .figs$list, gmts = vapply(collections, `[[`, "", "label"), genesets = .state$genesets,
              notes_saved = .state$notes, opts = opt[c("genesets", "msigdb", "species", "gsea_rank", "gsea_min_size", "gsea_max_size", "enrich_fdr", "ora")])
  save_checkpoint(out, "enrich")
  step_timer("enrich", start = FALSE)
  out
}
