# Publication-style genotype and CnTV1 inheritance heatmap
#
# This script:
#   1. keeps the two parental strains at the top of each panel;
#   2. orders progeny deterministically by CnTV1, MAT, QIP1, and AGO1;
#   3. uses separate, color-blind-friendly encodings for mating type,
#      gene state, and virus status;
#   4. exports vector PDF plus high-resolution TIFF and PNG files.

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(grid)
})

if (!requireNamespace("ragg", quietly = TRUE)) {
  stop("Package 'ragg' is required for high-resolution TIFF/PNG export.")
}
if (!requireNamespace("svglite", quietly = TRUE)) {
  stop("Package 'svglite' is required for editable-text SVG export.")
}

# ---- File locations ----------------------------------------------------------

data_dir <- "data"
figure_dir <- "output"

input_files <- file.path(
  data_dir,
  c(
    "20241114_progeny_data_corrected_noMT.csv",
    "20250107progeny_data_ago1_noMT.csv",
    "20250107progeny_data_qip1_noMT.csv",
    "20250107progeny_data_qip15028repair_noMT.csv"
  )
)

panel_titles <- c(
  "(A) NRHc5028\n\u00d7 KN99a",
  "(B) NRHc5028\n\u00d7 KN99a ago1",
  "(C) NRHc5028\n\u00d7 KN99a qip1",
  "(D) NRHc5028-repair\n\u00d7 KN99a qip1"
)

# Choose "square" for the standard heatmap or "circle" for the comparison
# version. The circle version uses a separate filename and does not overwrite
# the approved square figure.
cell_shape <- "square"
stopifnot(cell_shape %in% c("square", "circle"))
output_suffix <- if (cell_shape == "circle") "_circles" else ""
page_width_in <- 6
page_height_in <- 4.95
layout_suffix <- ""
output_stem <- file.path(
  figure_dir,
  paste0(
    "20260728_inheritance_noR2_BCstacked_tight",
    layout_suffix,
    output_suffix
  )
)

missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files) > 0) {
  stop("Missing input file(s):\n", paste(missing_files, collapse = "\n"))
}
dir.create(figure_dir, showWarnings = FALSE)

# ---- Visual encoding ---------------------------------------------------------

# Preserve the exact color mapping used in the original script.
state_colors <- c(
  "MATalpha" = "#7fc97f",
  "MATa"     = "#beaed4",
  "mutant"   = "#fdc086",
  "wildtype" = "#ffff99",
  "present"  = "#e31a1c",
  "absent"   = "#999999"
)

# "MAT" is kept short here to prevent overlap; the legend spells out "MAT locus".
column_labels <- c("MAT", "QIP1", "AGO1", "CnTV1")
base_font_family <- "Arial"
base_font_size <- 6
# A common square size keeps every genotype/status tile comparable while the
# complete four-panel row remains readable at Arial 6 pt.
cell_size_mm <- 2.3

# ComplexHeatmap calculates some text widths before an output device opens.
# Register an Arial-named metrics alias for that null-device calculation, plus
# the actual installed Arial TrueType faces for the macOS Quartz PDF device.
pdfFonts(Arial = pdfFonts("Helvetica")[[1]])
quartzFonts(
  Arial = quartzFont(
    c("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")
  )
)

# Translate the numeric codes in the CSV files to plotting states.
code_to_state <- c(
  "0" = "mutant",
  "1" = "wildtype",
  "2" = "MATalpha",
  "3" = "MATa",
  "4" = "present",
  "5" = "absent"
)

# ---- Data preparation --------------------------------------------------------

prepare_panel <- function(file) {
  dat <- read.csv(
    file,
    row.names = 1,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  required_columns <- c("MAT locus", "QIP1", "AGO1", "CnTV1", "F1 order")
  if (!all(required_columns %in% colnames(dat))) {
    stop(
      basename(file),
      " does not contain all required columns: ",
      paste(required_columns, collapse = ", ")
    )
  }

  if (nrow(dat) < 3) {
    stop(basename(file), " must contain two parents and at least one progeny.")
  }

  parents <- dat[1:2, , drop = FALSE]
  progeny <- dat[3:nrow(dat), , drop = FALSE]

  # Stable biological ordering:
  # CnTV1+ before CnTV1-, then MATalpha before MATa, wild type before mutant,
  # and finally the original progeny number to break ties reproducibly.
  progeny_number <- suppressWarnings(
    as.integer(sub("^P", "", progeny[["F1 order"]]))
  )
  progeny_number[is.na(progeny_number)] <- seq_len(sum(is.na(progeny_number)))

  progeny_order <- order(
    match(as.character(progeny[["CnTV1"]]), c("4", "5")),
    match(as.character(progeny[["MAT locus"]]), c("2", "3")),
    match(as.character(progeny[["QIP1"]]), c("1", "0")),
    match(as.character(progeny[["AGO1"]]), c("1", "0")),
    progeny_number,
    na.last = TRUE
  )
  progeny <- progeny[progeny_order, , drop = FALSE]

  ordered_dat <- rbind(parents, progeny)
  plot_codes <- as.matrix(
    ordered_dat[, c("MAT locus", "QIP1", "AGO1", "CnTV1"), drop = FALSE]
  )
  plot_matrix <- matrix(
    unname(code_to_state[as.character(plot_codes)]),
    nrow = nrow(plot_codes),
    ncol = ncol(plot_codes),
    dimnames = dimnames(plot_codes)
  )

  if (anyNA(plot_matrix)) {
    stop(
      "Unrecognized genotype/status code in ",
      basename(file),
      ". Expected values 0-5."
    )
  }

  # Use two row slices so one bracket can span every F1 progeny. Virus-positive
  # and virus-negative progeny remain adjacent because of the ordering above.
  split_values <- c(
    rep("Parents", nrow(parents)),
    rep("F1 progeny", nrow(progeny))
  )
  split_levels <- c("Parents", "F1 progeny")
  row_split <- factor(split_values, levels = split_levels)

  n_present <- sum(as.character(progeny[["CnTV1"]]) == "4")
  n_absent <- sum(as.character(progeny[["CnTV1"]]) == "5")
  virus_boundary <- if (n_present > 0 && n_absent > 0) {
    nrow(parents) + n_present
  } else {
    NA_integer_
  }

  list(
    matrix = plot_matrix,
    row_split = row_split,
    virus_boundary = virus_boundary
  )
}

panel_data <- lapply(input_files, prepare_panel)

# ---- Heatmap construction ----------------------------------------------------

make_progeny_bracket <- function() {
  rowAnnotation(
    progeny = anno_block(
      which = "row",
      width = unit(10, "mm"),
      panel_fun = function(index, levels) {
        if (any(as.character(levels) == "F1 progeny")) {
          # Vertical bracket with short arms pointing toward the heatmap.
          grid.lines(
            x = unit(c(0.34, 0.34), "npc"),
            y = unit(c(0, 1), "npc"),
            gp = gpar(col = "#4D4D4D", lwd = 0.8)
          )
          grid.lines(
            x = unit(c(0.06, 0.34), "npc"),
            y = unit(c(0, 0), "npc"),
            gp = gpar(col = "#4D4D4D", lwd = 0.8)
          )
          grid.lines(
            x = unit(c(0.06, 0.34), "npc"),
            y = unit(c(1, 1), "npc"),
            gp = gpar(col = "#4D4D4D", lwd = 0.8)
          )
          grid.text(
            "F1 progeny",
            x = unit(0.72, "npc"),
            y = unit(0.5, "npc"),
            rot = 270,
            gp = gpar(
              fontsize = base_font_size,
              fontfamily = base_font_family
            )
          )
        }
      }
    ),
    show_annotation_name = FALSE
  )
}

make_panel_heatmap <- function(panel, title, index) {
  Heatmap(
    panel$matrix,
    name = paste0("state_", index),
    col = state_colors,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_order = seq_len(nrow(panel$matrix)),
    column_order = seq_len(ncol(panel$matrix)),

    row_split = panel$row_split,
    row_title = NULL,
    row_gap = unit(1.4, "mm"),
    right_annotation = make_progeny_bracket(),

    show_row_names = TRUE,
    row_names_side = "left",
    row_names_gp = gpar(
      fontsize = base_font_size,
      fontfamily = base_font_family
    ),
    row_names_max_width = unit(24, "mm"),

    show_column_names = TRUE,
    column_labels = column_labels,
    column_names_side = "top",
    # Vertical headers prevent overlap in the compact four-panel row while
    # preserving Arial 6 pt.
    column_names_rot = 90,
    column_names_gp = gpar(
      fontsize = base_font_size,
      fontfamily = base_font_family,
      fontface = "bold"
    ),

    column_title = title,
    column_title_side = "top",
    column_title_gp = gpar(
      fontsize = base_font_size,
      fontfamily = base_font_family,
      fontface = "bold"
    ),

    # Fix both dimensions so every genotype/status tile is the same true square
    # in all panels. Add the single row-slice gap to the total body height.
    width = unit(ncol(panel$matrix) * cell_size_mm, "mm"),
    height = unit(nrow(panel$matrix) * cell_size_mm + 1.4, "mm"),
    rect_gp = if (cell_shape == "circle") {
      gpar(type = "none")
    } else {
      gpar(col = "white", lwd = 0.6)
    },
    show_heatmap_legend = FALSE,

    # A dark divider separates the virus-status column from genotype columns.
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (cell_shape == "circle") {
        grid.circle(
          x = x,
          y = y,
          r = unit.pmin(width, height) * 0.44,
          gp = gpar(fill = fill, col = "white", lwd = 0.35)
        )
      }
      if (j == 4) {
        grid.lines(
          x = unit.c(x - width / 2, x - width / 2),
          y = unit.c(y - height / 2, y + height / 2),
          gp = gpar(col = "#666666", lwd = 1.2)
        )
      }
      if (!is.na(panel$virus_boundary) && i == panel$virus_boundary) {
        grid.lines(
          x = unit.c(x - width / 2, x + width / 2),
          y = unit.c(y - height / 2, y - height / 2),
          gp = gpar(col = "white", lwd = 3.5)
        )
      }
    }
  )
}

heatmaps <- Map(
  make_panel_heatmap,
  panel_data,
  panel_titles,
  seq_along(panel_data)
)

# Separate legends communicate that the colors represent three distinct
# biological variables, rather than a single continuous scale.
mat_legend <- Legend(
  title = "MAT locus",
  labels = c("MAT\u03b1", "MATa"),
  legend_gp = gpar(fill = state_colors[c("MATalpha", "MATa")], col = NA),
  nrow = 1,
  grid_width = unit(4, "mm"),
  grid_height = unit(4, "mm"),
  labels_gp = gpar(fontsize = base_font_size, fontfamily = base_font_family),
  title_gp = gpar(
    fontsize = base_font_size,
    fontfamily = base_font_family,
    fontface = "bold"
  ),
  title_position = "topcenter"
)

gene_legend <- Legend(
  title = "QIP1 / AGO1",
  labels = c("Wild type", "Mutant allele"),
  legend_gp = gpar(fill = state_colors[c("wildtype", "mutant")], col = "#BDBDBD"),
  nrow = 1,
  grid_width = unit(4, "mm"),
  grid_height = unit(4, "mm"),
  labels_gp = gpar(fontsize = base_font_size, fontfamily = base_font_family),
  title_gp = gpar(
    fontsize = base_font_size,
    fontfamily = base_font_family,
    fontface = "bold"
  ),
  title_position = "topcenter"
)

virus_legend <- Legend(
  title = "CnTV1",
  labels = c("Present", "Absent"),
  legend_gp = gpar(fill = state_colors[c("present", "absent")], col = NA),
  nrow = 1,
  grid_width = unit(4, "mm"),
  grid_height = unit(4, "mm"),
  labels_gp = gpar(fontsize = base_font_size, fontfamily = base_font_family),
  title_gp = gpar(
    fontsize = base_font_size,
    fontfamily = base_font_family,
    fontface = "bold"
  ),
  title_position = "topcenter"
)

draw_figure <- function() {
  # Compact three-column layout:
  #   column 1: A = standard cross;
  #   column 2: B = ago1 above C = qip1;
  #   column 3: D = QIP1-repair cross.
  # The compact legend occupies the unused space below panel D.
  page_layout <- grid.layout(
    nrow = 1,
    ncol = 3,
    widths = unit(rep(1, 3), "null")
  )

  grid.newpage()
  pushViewport(viewport(layout = page_layout))

  panel_columns <- c(1, 2, 2, 3)
  panel_heights_mm <- vapply(
    panel_data,
    function(x) nrow(x$matrix) * cell_size_mm + 1.4 + 21,
    numeric(1)
  )
  panel_gap_mm <- 1.2
  panel_offsets_mm <- c(
    0,
    0,
    panel_heights_mm[2] + panel_gap_mm,
    0
  )

  for (i in seq_along(heatmaps)) {
    pushViewport(viewport(
      layout.pos.row = 1,
      layout.pos.col = panel_columns[i]
    ))
    # ComplexHeatmap centers a fixed-height heatmap in its viewport by default.
    # Use content-sized top-anchored viewports so A, B, and D start together.
    pushViewport(viewport(
      y = unit(1, "npc") - unit(panel_offsets_mm[i], "mm"),
      height = unit(panel_heights_mm[i], "mm"),
      just = c("center", "top")
    ))
    draw(
      heatmaps[[i]],
      newpage = FALSE,
      padding = unit(c(1, 1, 1, 1), "mm")
    )
    popViewport(2)
  }

  packed_legends <- packLegend(
    mat_legend,
    gene_legend,
    virus_legend,
    direction = "vertical",
    gap = unit(1.5, "mm")
  )
  pushViewport(
    viewport(
      layout.pos.row = 1,
      layout.pos.col = 3
    )
  )
  pushViewport(viewport(
    y = unit(1, "npc") -
      unit(panel_heights_mm[4] + panel_gap_mm, "mm"),
    height = unit(32, "mm"),
    just = c("center", "top")
  ))
  draw(
    packed_legends,
    x = unit(0.5, "npc"),
    y = unit(0.5, "npc"),
    just = c("center", "center")
  )
  popViewport(3)
}

# Remove the structural objects that Adobe Illustrator otherwise imports as
# page-sized frames, clipping masks, or enclosing groups. svglite already writes
# every label as a live <text> element and does not create <use> instances.
clean_svg_for_illustrator <- function(path) {
  svg <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")

  # Remove the transparent canvas rectangle and ComplexHeatmap's four white
  # panel-background rectangles; colored data rectangles are preserved.
  svg <- gsub(
    "<rect width='100%' height='100%' style='stroke: none; fill: none;'\\s*/>",
    "",
    svg,
    perl = TRUE
  )
  svg <- gsub(
    "<rect[^>]*style='[^']*fill: #FFFFFF;[^']*'\\s*/>",
    "",
    svg,
    perl = TRUE
  )

  # The only svglite clip path is the page boundary, so it can be removed
  # without changing any visible content.
  svg <- gsub(
    "<defs>\\s*<clipPath[\\s\\S]*?</clipPath>\\s*</defs>",
    "",
    svg,
    perl = TRUE
  )
  svg <- gsub("\\s+clip-path='url\\([^']+\\)'", "", svg, perl = TRUE)

  # Make the stylesheet independent of the outer svglite group, then unwrap all
  # remaining bare groups so Illustrator selects each object directly.
  svg <- gsub("\\.svglite\\s+", "", svg, perl = TRUE)
  svg <- gsub("<g\\b[^>]*>", "", svg, perl = TRUE)
  svg <- gsub("</g>", "", svg, fixed = TRUE)

  writeLines(svg, path, useBytes = TRUE)

  count_matches <- function(pattern) {
    hits <- gregexpr(pattern, svg, perl = TRUE)[[1]]
    if (length(hits) == 1L && hits[[1]] == -1L) 0L else length(hits)
  }
  checks <- c(
    clipPath_defs = count_matches("<clipPath"),
    clip_path_refs = count_matches("clip-path="),
    white_background_rects = count_matches(
      "<rect[^>]*fill: #FFFFFF"
    ),
    use_symbol_instances = count_matches("<use\\b"),
    group_nesting = count_matches("<g\\b"),
    live_text_elements = count_matches("<text\\b")
  )
  required_zero <- checks[names(checks) != "live_text_elements"]
  if (any(required_zero != 0L) || checks[["live_text_elements"]] == 0L) {
    stop(
      "Illustrator SVG verification failed: ",
      paste(names(checks), checks, sep = "=", collapse = ", ")
    )
  }
  checks
}

# ---- Export ------------------------------------------------------------------

pdf_file <- paste0(output_stem, ".pdf")
tiff_file <- paste0(output_stem, ".tiff")
png_file <- paste0(output_stem, ".png")
rstudio_clean_stem <- paste0(output_stem, "_Rstudio_clean")
clean_pdf_file <- paste0(rstudio_clean_stem, ".pdf")
svg_file <- paste0(rstudio_clean_stem, ".svg")

# Quartz embeds Arial as editable TrueType text in the vector PDF.
quartz(
  type = "pdf",
  file = pdf_file,
  width = page_width_in,
  height = page_height_in,
  pointsize = base_font_size,
  family = base_font_family,
  bg = "white"
)
draw_figure()
dev.off()

ragg::agg_tiff(
  tiff_file,
  width = page_width_in,
  height = page_height_in,
  units = "in",
  res = 600,
  pointsize = base_font_size,
  compression = "lzw",
  background = "white"
)
draw_figure()
dev.off()

ragg::agg_png(
  png_file,
  width = page_width_in,
  height = page_height_in,
  units = "in",
  res = 300,
  pointsize = base_font_size,
  background = "white"
)
draw_figure()
dev.off()

# Transparent R-native vector exports for editing in Adobe Illustrator.
# Arial remains live text in the svglite output and TrueType text in Quartz PDF.
quartz(
  type = "pdf",
  file = clean_pdf_file,
  width = page_width_in,
  height = page_height_in,
  pointsize = base_font_size,
  family = base_font_family,
  bg = "transparent"
)
draw_figure()
dev.off()

svglite::svglite(
  file = svg_file,
  width = page_width_in,
  height = page_height_in,
  bg = "transparent",
  pointsize = base_font_size,
  standalone = TRUE,
  fix_text_size = FALSE
)
draw_figure()
dev.off()
svg_checks <- clean_svg_for_illustrator(svg_file)

message(
  "Saved:\n",
  paste(
    c(pdf_file, tiff_file, png_file, clean_pdf_file, svg_file),
    collapse = "\n"
  ),
  "\nSVG verification:\n",
  paste(names(svg_checks), svg_checks, sep = "=", collapse = ", ")
)
