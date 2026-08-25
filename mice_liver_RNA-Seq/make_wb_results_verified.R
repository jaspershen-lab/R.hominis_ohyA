#!/usr/bin/env Rscript

# Rebuild the Western-blot composite and densitometry from the verified raw
# membrane images in WB_results. Image operations are limited to grayscale
# reading, ROI measurement, and cropping for layout; bands are not generated,
# removed, retouched, or contrast-enhanced.

suppressPackageStartupMessages({
  library(jpeg)
  library(png)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

project_dir <- normalizePath(getwd())
default_source_dir <- file.path(dirname(dirname(project_dir)), "WB_results")
source_dir <- Sys.getenv("WB_RESULTS_DIR", unset = default_source_dir)
source_dir <- normalizePath(source_dir, mustWork = FALSE)
output_dir <- file.path(project_dir, "results", "WB_results_verified_analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

genes <- c("PPARα", "SCD1", "CYP4A14", "HMGCS2", "ACOX1", "ACSL1")
image_files <- c(
  "PPARα" = "PPARα marker.jpg",
  "SCD1" = "SCD1 marker.png",
  "CYP4A14" = "CYP4A14 marker.jpg",
  "HMGCS2" = "HMGCS2 marker.jpg",
  "ACOX1" = "ACOX1 marker.jpg",
  "ACSL1" = "ACSl1 marker.jpg",
  "GAPDH" = "GAPDH marker.jpg"
)

required_files <- file.path(source_dir, unname(image_files))
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop("Missing verified WB image(s): ", paste(missing_files, collapse = ", "))
}

sample_ids <- c(
  "WF025", "WF027", "WF028", "WF029", "WF031", "WF033",
  "WF037", "WF038", "WF039", "WF040", "WF043", "WF046"
)
groups <- factor(
  rep(c("HFD", "HFD+10-HSA"), each = 6),
  levels = c("HFD", "HFD+10-HSA")
)

read_gray <- function(path) {
  ext <- tolower(tools::file_ext(path))
  image <- if (ext %in% c("jpg", "jpeg")) readJPEG(path) else readPNG(path)
  if (length(dim(image)) == 3L) {
    image <- image[, , seq_len(min(3L, dim(image)[3])), drop = FALSE]
    image <- apply(image, c(1, 2), mean)
  }
  image <- pmin(pmax(image, 0), 1)
  storage.mode(image) <- "double"
  image
}

moving_average <- function(x, width) {
  width <- as.integer(width)
  if (width %% 2L == 0L) width <- width + 1L
  as.numeric(stats::filter(x, rep(1 / width, width), sides = 2))
}

# Detect the dominant sample-band row and fit a 12-lane, approximately regular
# grid to the horizontal band signal. Each center is then locally refined.
locate_band_and_lanes <- function(gray, protein = NULL) {
  nr <- nrow(gray)
  nc <- ncol(gray)
  x_for_y <- seq.int(round(0.08 * nc), round(0.90 * nc))
  # Start below the membrane boundary so a dark/tilted upper edge cannot be
  # mistaken for a biological band (important for the HMGCS2 membrane).
  y_search <- seq.int(round(0.23 * nr), round(0.68 * nr))

  row_signal <- vapply(y_search, function(y) {
    v <- gray[y, x_for_y]
    n_dark <- max(10L, round(length(v) * 0.18))
    median(v, na.rm = TRUE) - mean(sort(v, partial = n_dark)[seq_len(n_dark)])
  }, numeric(1))
  row_signal_smooth <- moving_average(row_signal, 9L)
  row_signal_smooth[!is.finite(row_signal_smooth)] <- -Inf
  y_peak <- y_search[which.max(row_signal_smooth)]

  profile_half_height <- max(8L, round(0.012 * nr))
  band_rows <- seq.int(
    max(1L, y_peak - profile_half_height),
    min(nr, y_peak + profile_half_height)
  )
  profile <- colMeans(gray[band_rows, , drop = FALSE])
  fine <- moving_average(profile, max(7L, round(0.007 * nc)))
  baseline <- moving_average(profile, max(101L, round(0.11 * nc)))
  signal <- baseline - fine
  signal[!is.finite(signal) | signal < 0] <- 0

  starts <- seq(0.075 * nc, 0.20 * nc, by = max(1, 0.002 * nc))
  steps <- seq(0.052 * nc, 0.075 * nc, by = max(0.5, 0.0007 * nc))
  best_score <- -Inf
  best_centers <- NULL

  for (start in starts) {
    for (step in steps) {
      centers <- start + (0:11) * step
      if (centers[12] > 0.90 * nc) next
      half_window <- max(3L, round(0.14 * step))
      score <- sum(vapply(centers, function(center) {
        idx <- seq.int(
          max(1L, round(center) - half_window),
          min(nc, round(center) + half_window)
        )
        mean(signal[idx], na.rm = TRUE)
      }, numeric(1)))
      if (is.finite(score) && score > best_score) {
        best_score <- score
        best_centers <- centers
      }
    }
  }

  if (is.null(best_centers)) stop("Could not locate 12 sample lanes")

  # The ACSL1 right-hand marker is unusually dark and can attract a completely
  # unconstrained 12-lane grid. Its sample-lane span was therefore fixed from
  # the visibly separated first and twelfth sample bands, followed by the same
  # local peak refinement used for all other membranes.
  if (identical(protein, "ACSL1")) {
    best_centers <- seq(0.105 * nc, 0.840 * nc, length.out = 12)
  }
  display_centers <- best_centers
  fitted_step <- median(diff(best_centers))
  refine_radius <- max(4L, round(0.20 * fitted_step))
  centers <- vapply(best_centers, function(center) {
    idx <- seq.int(
      max(1L, round(center) - refine_radius),
      min(nc, round(center) + refine_radius)
    )
    idx[which.max(signal[idx])]
  }, numeric(1))

  # Preserve lane order and prevent adjacent refined centers from collapsing.
  for (i in 2:12) {
    if (centers[i] - centers[i - 1] < 0.45 * fitted_step) {
      centers[i] <- round(best_centers[i])
    }
  }

  list(
    y = as.integer(y_peak),
    x = as.integer(round(centers)),
    display_x = as.integer(round(display_centers)),
    step = fitted_step,
    profile_half_height = profile_half_height,
    score = best_score
  )
}

# Background-corrected integrated optical density. The local background is the
# median of equal-width rectangles immediately above and below the band ROI.
measure_lane_iod <- function(gray, location) {
  nr <- nrow(gray)
  nc <- ncol(gray)
  half_width <- max(10L, round(0.27 * location$step))
  half_height <- max(8L, round(0.015 * nr))
  bg_inner <- max(half_height + 7L, round(0.030 * nr))
  bg_outer <- max(bg_inner + 8L, round(0.052 * nr))

  values <- vapply(location$x, function(x_center) {
    x_idx <- seq.int(max(1L, x_center - half_width), min(nc, x_center + half_width))
    band_y <- seq.int(
      max(1L, location$y - half_height),
      min(nr, location$y + half_height)
    )
    bg_y <- c(
      seq.int(max(1L, location$y - bg_outer), max(1L, location$y - bg_inner)),
      seq.int(min(nr, location$y + bg_inner), min(nr, location$y + bg_outer))
    )
    band_pixels <- gray[band_y, x_idx, drop = FALSE]
    background <- median(gray[bg_y, x_idx, drop = FALSE], na.rm = TRUE)
    sum(pmax(background - band_pixels, 0), na.rm = TRUE)
  }, numeric(1))

  if (length(values) != 12L || any(!is.finite(values)) || any(values <= 0)) {
    stop("Invalid lane IOD values")
  }
  values
}

images <- lapply(image_files, function(file) read_gray(file.path(source_dir, file)))
locations <- lapply(names(images), function(protein) {
  locate_band_and_lanes(images[[protein]], protein = protein)
})
names(locations) <- names(images)
iod <- lapply(names(images), function(protein) {
  measure_lane_iod(images[[protein]], locations[[protein]])
})
names(iod) <- names(images)

densitometry <- do.call(rbind, lapply(genes, function(gene) {
  ratio <- iod[[gene]] / iod[["GAPDH"]]
  relative <- ratio / mean(ratio[seq_len(6)])
  data.frame(
    protein = gene,
    lane = seq_len(12),
    sample = sample_ids,
    group = groups,
    target_IOD = iod[[gene]],
    GAPDH_IOD = iod[["GAPDH"]],
    target_over_GAPDH = ratio,
    relative_abundance = relative,
    stringsAsFactors = FALSE
  )
}))
densitometry$protein <- factor(densitometry$protein, levels = genes)
densitometry$group <- factor(densitometry$group, levels = levels(groups))

statistics <- do.call(rbind, lapply(genes, function(gene) {
  d <- densitometry[densitometry$protein == gene, , drop = FALSE]
  test <- t.test(relative_abundance ~ group, data = d, var.equal = FALSE)
  hfd <- d$relative_abundance[d$group == "HFD"]
  treated <- d$relative_abundance[d$group == "HFD+10-HSA"]
  data.frame(
    protein = gene,
    n_HFD = length(hfd),
    n_HFD_10_HSA = length(treated),
    mean_HFD = mean(hfd),
    sd_HFD = sd(hfd),
    mean_HFD_10_HSA = mean(treated),
    sd_HFD_10_HSA = sd(treated),
    fold_change_HFD_10_HSA_over_HFD = mean(treated) / mean(hfd),
    welch_t = unname(test$statistic),
    degrees_of_freedom = unname(test$parameter),
    raw_p_value = test$p.value,
    stringsAsFactors = FALSE
  )
}))

write.csv(
  densitometry,
  file.path(output_dir, "verified_WB_image_densitometry_per_mouse.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  statistics,
  file.path(output_dir, "verified_WB_Welch_statistics_raw_P.csv"),
  row.names = FALSE,
  quote = TRUE
)

# Crop one continuous display strip using the fitted first-to-last lane grid.
# Every membrane is shown as one uninterrupted image; drawing all strips at the
# same width applies only one whole-strip affine scaling, so corresponding lanes
# occupy the same columns without lane-by-lane cutting or reassembly.
crop_continuous_aligned_strip <- function(gray, location) {
  nr <- nrow(gray)
  nc <- ncol(gray)
  y_pad <- max(20L, round(0.035 * nr))
  y_min <- max(1L, location$y - y_pad)
  y_max <- min(nr, location$y + y_pad)
  x_pad <- round(0.50 * location$step)
  x_min <- max(1L, location$display_x[1] - x_pad)
  x_max <- min(nc, location$display_x[12] + x_pad)
  crop <- gray[y_min:y_max, x_min:x_max, drop = FALSE]
  as.raster(matrix(
    gray(as.vector(crop)),
    nrow = nrow(crop),
    ncol = ncol(crop)
  ))
}

strips <- lapply(names(images), function(protein) {
  crop_continuous_aligned_strip(images[[protein]], locations[[protein]])
})
names(strips) <- names(images)

protein_mw <- c(
  "PPARα" = "~52 kDa",
  "SCD1" = "37 kDa",
  "CYP4A14" = "~59 kDa",
  "HMGCS2" = "50 kDa",
  "ACOX1" = "~74 kDa",
  "ACSL1" = "78 kDa",
  "GAPDH" = "36 kDa"
)

make_label_panel <- function(protein) {
  ggplot() +
    annotate(
      "text", x = 1, y = 0.64, label = protein,
      hjust = 1, size = 4.1, fontface = "bold"
    ) +
    annotate(
      "text", x = 1, y = 0.27, label = protein_mw[[protein]],
      hjust = 1, size = 3.1, color = "#444444"
    ) +
    coord_cartesian(xlim = c(0, 1.05), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 7, 0, 0))
}

make_strip_panel <- function(raster_image) {
  grob <- rasterGrob(
    raster_image,
    width = unit(1, "npc"),
    height = unit(1, "npc"),
    interpolate = TRUE
  )
  ggplot() +
    annotation_custom(grob, xmin = 0, xmax = 1, ymin = 0.08, ymax = 0.92) +
    annotate(
      "rect", xmin = 0, xmax = 1, ymin = 0.08, ymax = 0.92,
      fill = NA, color = "black", linewidth = 0.38
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0, 2, 0, 2))
}

protein_order <- c(genes, "GAPDH")
blot_panel <- ggplot()
for (i in seq_along(protein_order)) {
  protein <- protein_order[i]
  y_center <- length(protein_order) - i + 1
  strip_grob <- rasterGrob(
    strips[[protein]],
    width = unit(1, "npc"),
    height = unit(1, "npc"),
    interpolate = TRUE
  )
  blot_panel <- blot_panel +
    annotation_custom(
      strip_grob,
      xmin = 0.19, xmax = 1.00,
      ymin = y_center - 0.36, ymax = y_center + 0.36
    ) +
    annotate(
      "rect",
      xmin = 0.19, xmax = 1.00,
      ymin = y_center - 0.36, ymax = y_center + 0.36,
      fill = NA, color = "black", linewidth = 0.38
    ) +
    annotate(
      "text", x = 0.175, y = y_center + 0.12,
      label = protein, hjust = 1, size = 4.0, fontface = "bold"
    ) +
    annotate(
      "text", x = 0.175, y = y_center - 0.17,
      label = protein_mw[[protein]], hjust = 1, size = 3.0,
      color = "#444444"
    )
}

blot_panel <- blot_panel +
  annotate(
    "text", x = 0.3925, y = 7.82, label = "HFD",
    size = 4.3, fontface = "bold"
  ) +
  annotate(
    "text", x = 0.7975, y = 7.82, label = "HFD+10-HSA",
    size = 4.3, fontface = "bold"
  ) +
  annotate(
    "segment", x = 0.205, xend = 0.58, y = 7.50, yend = 7.50,
    linewidth = 0.65
  ) +
  annotate(
    "segment", x = 0.61, xend = 0.985, y = 7.50, yend = 7.50,
    linewidth = 0.65
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.50, 8.05), expand = FALSE, clip = "off") +
  theme_void() +
  theme(plot.margin = margin(4, 4, 4, 4))

format_p <- function(p) {
  if (p < 0.001) "P < 0.001" else sprintf("P = %.3f", p)
}

statistics$protein <- factor(statistics$protein, levels = genes)
statistics$x <- match(as.character(statistics$protein), genes)
max_by_protein <- aggregate(
  relative_abundance ~ protein,
  data = densitometry,
  FUN = max
)
statistics$bracket_y <- max_by_protein$relative_abundance[
  match(as.character(statistics$protein), as.character(max_by_protein$protein))
] + 0.18
statistics$label_y <- statistics$bracket_y + 0.09
statistics$p_label <- vapply(statistics$raw_p_value, format_p, character(1))

group_colors <- c("HFD" = "#f1616a", "HFD+10-HSA" = "#f4a1b0")
combined_boxplot <- ggplot(
  densitometry,
  aes(x = protein, y = relative_abundance, fill = group)
) +
  geom_boxplot(
    aes(group = interaction(protein, group)),
    width = 0.62,
    position = position_dodge(width = 0.72),
    outlier.shape = NA,
    alpha = 0.78,
    color = "black",
    linewidth = 0.48
  ) +
  geom_point(
    aes(group = group),
    shape = 21,
    size = 2.25,
    stroke = 0.35,
    color = "black",
    position = position_jitterdodge(
      jitter.width = 0.08,
      jitter.height = 0,
      dodge.width = 0.72,
      seed = 20260817
    )
  ) +
  geom_segment(
    data = statistics,
    aes(x = x - 0.19, xend = x + 0.19, y = bracket_y, yend = bracket_y),
    inherit.aes = FALSE,
    linewidth = 0.42
  ) +
  geom_segment(
    data = statistics,
    aes(x = x - 0.19, xend = x - 0.19, y = bracket_y, yend = bracket_y - 0.06),
    inherit.aes = FALSE,
    linewidth = 0.42
  ) +
  geom_segment(
    data = statistics,
    aes(x = x + 0.19, xend = x + 0.19, y = bracket_y, yend = bracket_y - 0.06),
    inherit.aes = FALSE,
    linewidth = 0.42
  ) +
  geom_text(
    data = statistics,
    aes(x = x, y = label_y, label = p_label),
    inherit.aes = FALSE,
    size = 3.0
  ) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, max(statistics$label_y) + 0.20),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Protein",
    y = "Target/GAPDH (relative to HFD mean)",
    fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    legend.justification = "right",
    legend.key.height = unit(0.45, "cm"),
    legend.key.width = unit(0.65, "cm"),
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(size = 10, face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.line = element_line(linewidth = 0.5),
    axis.ticks = element_line(linewidth = 0.45),
    plot.margin = margin(4, 8, 4, 8)
  )

# Standalone horizontal version requested for the manuscript: proteins on the
# y-axis, relative abundance on the x-axis, and significance shown as stars.
significance_stars <- function(p) {
  if (p < 0.0001) {
    "****"
  } else if (p < 0.001) {
    "***"
  } else if (p < 0.01) {
    "**"
  } else if (p < 0.05) {
    "*"
  } else {
    "ns"
  }
}

horizontal_genes <- genes[genes != "HMGCS2"]
horizontal_data <- densitometry[
  densitometry$protein %in% horizontal_genes,
  ,
  drop = FALSE
]
horizontal_statistics <- statistics[
  statistics$protein %in% horizontal_genes,
  ,
  drop = FALSE
]

horizontal_data$protein_y <- length(horizontal_genes) - match(
  as.character(horizontal_data$protein), horizontal_genes
) + 1
horizontal_data$plot_y <- horizontal_data$protein_y + ifelse(
  horizontal_data$group == "HFD", 0.18, -0.18
)

horizontal_statistics$protein_y <- length(horizontal_genes) - match(
  as.character(horizontal_statistics$protein), horizontal_genes
) + 1
horizontal_statistics$star <- vapply(
  horizontal_statistics$raw_p_value,
  significance_stars,
  character(1)
)
horizontal_statistics$bracket_x_horizontal <- max_by_protein$relative_abundance[
  match(
    as.character(horizontal_statistics$protein),
    as.character(max_by_protein$protein)
  )
] + 0.36
horizontal_statistics$star_x <- horizontal_statistics$bracket_x_horizontal + 0.18

horizontal_boxplot <- ggplot(
  horizontal_data,
  aes(x = relative_abundance, y = plot_y, fill = group)
) +
  geom_boxplot(
    aes(group = interaction(protein, group)),
    orientation = "y",
    width = 0.30,
    outlier.shape = NA,
    alpha = 0.78,
    color = "black",
    linewidth = 0.52
  ) +
  geom_point(
    shape = 21,
    size = 2.55,
    stroke = 0.38,
    color = "black",
    position = position_jitter(width = 0, height = 0.035, seed = 20260817)
  ) +
  geom_segment(
    data = horizontal_statistics,
    aes(
      x = bracket_x_horizontal, xend = bracket_x_horizontal,
      y = protein_y - 0.18, yend = protein_y + 0.18
    ),
    inherit.aes = FALSE,
    linewidth = 0.48
  ) +
  geom_segment(
    data = horizontal_statistics,
    aes(
      x = bracket_x_horizontal, xend = bracket_x_horizontal - 0.10,
      y = protein_y - 0.18, yend = protein_y - 0.18
    ),
    inherit.aes = FALSE,
    linewidth = 0.48
  ) +
  geom_segment(
    data = horizontal_statistics,
    aes(
      x = bracket_x_horizontal, xend = bracket_x_horizontal - 0.10,
      y = protein_y + 0.18, yend = protein_y + 0.18
    ),
    inherit.aes = FALSE,
    linewidth = 0.48
  ) +
  geom_text(
    data = horizontal_statistics,
    aes(x = star_x, y = protein_y, label = star),
    inherit.aes = FALSE,
    hjust = 0,
    size = 4.2,
    fontface = "bold"
  ) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  scale_y_continuous(
    breaks = seq_along(horizontal_genes),
    labels = rev(horizontal_genes),
    limits = c(0.48, length(horizontal_genes) + 0.52),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_x_continuous(
    limits = c(0, max(horizontal_statistics$star_x) + 0.60),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Target/GAPDH (relative to HFD mean)",
    y = NULL,
    fill = NULL,
    caption = "* P < 0.05; ** P < 0.01; *** P < 0.001; **** P < 0.0001"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.justification = "right",
    legend.key.height = unit(0.48, "cm"),
    legend.key.width = unit(0.70, "cm"),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 11, face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.line = element_line(linewidth = 0.55),
    axis.ticks = element_line(linewidth = 0.48),
    plot.caption = element_text(hjust = 0, size = 9.5, color = "#333333"),
    plot.margin = margin(7, 18, 7, 8)
  )

combined <- blot_panel / combined_boxplot +
  plot_layout(heights = c(1.48, 1.0)) +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(8, 8, 8, 8)
    )
  )

png_file <- file.path(output_dir, "verified_WB_single_GAPDH_combined_boxplot.png")
pdf_file <- file.path(output_dir, "verified_WB_single_GAPDH_combined_boxplot.pdf")
tiff_file <- file.path(output_dir, "verified_WB_single_GAPDH_combined_boxplot_600dpi.tiff")
boxplot_png_file <- file.path(output_dir, "verified_WB_densitometry_boxplot_standalone.png")
boxplot_pdf_file <- file.path(output_dir, "verified_WB_densitometry_boxplot_standalone.pdf")
boxplot_tiff_file <- file.path(output_dir, "verified_WB_densitometry_boxplot_standalone_600dpi.tiff")

ggsave(png_file, combined, width = 10.5, height = 10.2, dpi = 400, bg = "white")
ggsave(pdf_file, combined, width = 10.5, height = 10.2, device = cairo_pdf, bg = "white")
tiff(
  tiff_file,
  width = 10.5,
  height = 10.2,
  units = "in",
  res = 600,
  compression = "lzw",
  type = "cairo",
  bg = "white"
)
print(combined)
dev.off()

# Standalone vertical boxplot for use as an independent manuscript panel.
ggsave(
  boxplot_png_file,
  horizontal_boxplot,
  width = 8.8,
  height = 6.8,
  dpi = 400,
  bg = "white"
)
ggsave(
  boxplot_pdf_file,
  horizontal_boxplot,
  width = 8.8,
  height = 6.8,
  device = cairo_pdf,
  bg = "white"
)
tiff(
  boxplot_tiff_file,
  width = 8.8,
  height = 6.8,
  units = "in",
  res = 600,
  compression = "lzw",
  type = "cairo",
  bg = "white"
)
print(horizontal_boxplot)
dev.off()

# ROI overlay for auditability of the automated densitometry.
qc_file <- file.path(output_dir, "verified_WB_densitometry_ROI_QC.png")
png(qc_file, width = 2400, height = 2100, res = 220, bg = "white")
par(mfrow = c(4, 2), mar = c(1.2, 1.2, 2.2, 0.5), oma = c(0, 0, 1, 0))
for (protein in names(images)) {
  gray_image <- images[[protein]]
  loc <- locations[[protein]]
  plot.new()
  plot.window(xlim = c(1, ncol(gray_image)), ylim = c(nrow(gray_image), 1), asp = 1)
  rasterImage(as.raster(matrix(
    gray(as.vector(gray_image)),
    nrow = nrow(gray_image),
    ncol = ncol(gray_image)
  )), 1, nrow(gray_image), ncol(gray_image), 1)
  half_width <- max(10L, round(0.27 * loc$step))
  half_height <- max(8L, round(0.015 * nrow(gray_image)))
  for (x_center in loc$x) {
    rect(
      x_center - half_width,
      loc$y - half_height,
      x_center + half_width,
      loc$y + half_height,
      border = "#e41a1c",
      lwd = 1.2
    )
  }
  title(main = protein, line = 0.4, cex.main = 1.0)
  box()
}
plot.new()
text(
  0.02, 0.88,
  paste0(
    "Red rectangles: measured band ROIs\n",
    "Local background: equal-width regions above and below each ROI\n",
    "12 lanes: HFD (1–6), HFD+10-HSA (7–12)"
  ),
  adj = c(0, 1), cex = 0.9
)
dev.off()

location_table <- do.call(rbind, lapply(names(locations), function(protein) {
  loc <- locations[[protein]]
  data.frame(
    protein = protein,
    band_y_pixel = loc$y,
    lane = seq_len(12),
    lane_x_pixel = loc$x,
    fitted_lane_spacing_pixels = loc$step,
    stringsAsFactors = FALSE
  )
}))
write.csv(
  location_table,
  file.path(output_dir, "verified_WB_detected_ROI_coordinates.csv"),
  row.names = FALSE,
  quote = TRUE
)

notes <- c(
  "Input images: verified raw membrane images in the configured WB_RESULTS_DIR.",
  "Lane order: lanes 1–6 = HFD (WF025, WF027, WF028, WF029, WF031, WF033); lanes 7–12 = HFD+10-HSA (WF037, WF038, WF039, WF040, WF043, WF046).",
  "Densitometry: automated 12-lane detection followed by local-background-corrected integrated optical density (IOD) from each raw grayscale membrane image.",
  "Normalization: target IOD/GAPDH IOD per mouse; values were then divided by the HFD mean for each target.",
  "Statistics: two-sided Welch t-test using independent mice; raw P values; n = 6/group.",
  "Boxplot: center line = median; box = interquartile range; whiskers = 1.5×IQR; points = individual mice.",
  "Image handling for the composite: each protein is displayed as one continuous 12-lane strip cropped from the fitted first-to-last lane span and drawn at a common width; lanes were not cut apart or individually reassembled.",
  "The whole-strip display alignment does not change lane order or band intensity. No bands were generated, removed, retouched, or contrast-enhanced, and all densitometry used the original full-membrane ROIs.",
  "The ROI overlay PNG and coordinate CSV are included so every measured region can be visually audited."
)
writeLines(notes, file.path(output_dir, "verified_WB_analysis_methods_and_QC.txt"))

message("Created: ", png_file)
message("Created: ", pdf_file)
message("Created: ", tiff_file)
message("Created: ", boxplot_png_file)
message("Created: ", boxplot_pdf_file)
message("Created: ", boxplot_tiff_file)
message("Created: ", qc_file)
