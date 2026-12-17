# =============================================================================
# plots.R: figure style, colours and saving (PNG always, plus PDF/SVG on request)
# =============================================================================

OKABE_ITO <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")

group_colours <- function(levels) {
  cols <- if (length(levels) <= length(OKABE_ITO)) OKABE_ITO[seq_along(levels)] else grDevices::hcl.colors(length(levels), "Dark 3")
  setNames(cols, levels)
}

theme_pub <- function() {
  ggplot2::theme_classic(base_size = 15) +
    ggplot2::theme(axis.text = ggplot2::element_text(colour = "black", size = 13),
                   axis.title = ggplot2::element_text(size = 15),
                   legend.position = "top", legend.title = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 13),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 14, face = "italic"),
                   plot.margin = ggplot2::margin(8, 14, 8, 8))
}

# Registry of figures for the report: one entry per figure
.figs <- new.env(); .figs$list <- list()

# p: a ggplot, or a function(file, width, height) that draws to the file (pheatmap)
save_fig <- function(p, dir, name, w, h, caption, section) {
  opt <- .state$opt
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  formats <- unique(c("png", split_list(opt$fig_format)))
  for (fmt in formats) {
    f <- file.path(dir, paste0(name, ".", fmt))
    ok <- tryCatch({
      if (inherits(p, "ggplot")) {
        dev <- switch(fmt, png = "png", pdf = grDevices::cairo_pdf, svg = grDevices::svg)
        if (fmt == "png") ggplot2::ggsave(f, p, width = w, height = h, dpi = opt$dpi, bg = "white")
        else ggplot2::ggsave(f, p, width = w, height = h, device = dev)
      } else p(f, w, h)
      TRUE
    }, error = function(e) { note("figure ", basename(f), " could not be written: ", conditionMessage(e)); FALSE })
  }
  png_file <- file.path(dir, paste0(name, ".png"))
  .figs$list[[length(.figs$list) + 1]] <- list(file = png_file, caption = caption, section = section, name = name)
  invisible(png_file)
}

# pheatmap draws to a file chosen by its extension; svg needs grDevices::svg
pheatmap_to <- function(...) {
  args <- list(...)
  function(f, w, h) {
    if (grepl("\\.svg$", f)) {
      grDevices::svg(f, width = w, height = h); on.exit(grDevices::dev.off())
      args$filename <- NULL; args$silent <- FALSE
      do.call(pheatmap::pheatmap, args)
    } else {
      args$filename <- f; args$width <- w; args$height <- h
      do.call(pheatmap::pheatmap, args)
    }
    invisible()
  }
}

direction_colours <- function(test, ref) setNames(c("#D55E00", "#0072B2", "grey75"),
                                                   c(paste("higher in", test), paste("higher in", ref), "not significant"))
