plot_family <- function() {
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    for (f in c("Arial", "Helvetica")) {
      hit <- tryCatch(systemfonts::match_fonts(f), error = function(e) NULL)
      if (!is.null(hit) && nrow(hit) && grepl(f, basename(hit$path[1]), ignore.case = TRUE)) return(f)
    }
  }
  "sans"
}

plot_font <- function(width_mm) {
  if (width_mm < 120) list(tick = 7, axis = 7.5, legend = 7, title = 8, tag = 9)
  else list(tick = 7, axis = 8, legend = 7, title = 8.5, tag = 10)
}

plot_colors <- function(levels) {
  palette_map <- c(
    "Reference" = "#384D7A",
    "Short only" = "#C4615A",
    "Restless only" = "#65B9B7",
    "Short+restless" = "#E7D894",
    "Long only" = "#8A6CAA",
    "Long+restless" = "#9B9B9B",
    "Wave 1" = "#7E9C5B",
    "Wave 2" = "#D99A6C",
    "Wave 3" = "#384D7A",
    "Pooled (GEE)" = "#C4615A",
    "Not frequent" = "#8A6CAA",
    "Frequent" = "#9B9B9B",
    "Stable negative" = "#7E9C5B",
    "Incident" = "#D99A6C",
    "Reversal" = "#384D7A",
    "Stable positive" = "#C4615A"
  )
  setNames(unname(palette_map[as.character(levels)]), as.character(levels))
}

theme_pub <- function(width_mm, base_family = plot_family()) {
  f <- plot_font(width_mm)
  lw <- 0.5 / .pt * 2
  theme_classic(base_family = base_family) +
    theme(
      text = element_text(size = f$tick, colour = "black", family = base_family),
      axis.text = element_text(size = f$tick, colour = "black"),
      axis.title = element_text(size = f$axis),
      legend.text = element_text(size = f$legend),
      legend.title = element_text(size = f$legend),
      plot.title = element_text(size = f$title, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = f$legend, colour = "grey30", hjust = 0, margin = margin(b = 1.5, unit = "mm")),
      plot.title.position = "panel",
      strip.text = element_text(size = f$axis, face = "bold"),
      strip.background = element_blank(),
      plot.tag = element_text(size = f$tag, face = "bold", hjust = 0, vjust = 1),
      plot.tag.position = "topleft",
      axis.line = element_line(linewidth = lw, colour = "black"),
      axis.ticks = element_line(linewidth = lw, colour = "black"),
      axis.ticks.length = unit(1, "mm"),
      panel.grid = element_blank(),
      panel.background = element_blank(),
      plot.background = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.size = unit(3, "mm"),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
}

compose_panels <- function(..., design, widths = NULL, heights = NULL, tag = "A", legend = "keep") {
  ps <- list(...)
  if ("free" %in% getNamespaceExports("patchwork")) {
    grid <- do.call(rbind, strsplit(trimws(strsplit(trimws(design), "\n")[[1]]), ""))
    for (i in seq_along(ps)) {
      if (inherits(ps[[i]], "ggplot") && length(unique(which(grid == LETTERS[i], arr.ind = TRUE)[, 2])) > 1) {
        ps[[i]] <- patchwork::free(ps[[i]])
      }
    }
  }
  gmode <- if (legend == "collect") "collect" else "keep"
  patchwork::wrap_plots(ps, design = design, widths = widths, heights = heights, guides = gmode) +
    patchwork::plot_annotation(tag_levels = tag)
}
