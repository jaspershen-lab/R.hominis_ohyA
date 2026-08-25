suppressPackageStartupMessages({
  library(vegan)
  library(ape)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

set.seed(20260716)

root <- normalizePath(file.path(getwd(), "../.."), mustWork = TRUE)
out_dir <- file.path(root, "outputs", "alpha_diversity")
vis_dir <- file.path(out_dir, "previews")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(vis_dir, recursive = TRUE, showWarnings = FALSE)

filtered <- read.csv(
  file.path(out_dir, "filtered_bacterial_top1000_counts.csv"),
  check.names = FALSE
)
metadata <- read.csv(
  file.path(out_dir, "alpha_diversity_by_sample.csv"),
  check.names = FALSE
) %>%
  select(sample, Subject, Week, Treatment)

sample_names <- metadata$sample
stopifnot(all(sample_names %in% names(filtered)))

counts <- as.matrix(filtered[, sample_names, drop = FALSE])
storage.mode(counts) <- "numeric"
rownames(counts) <- filtered$Taxon_ID

sample_counts <- t(counts)
rarefaction_depth <- min(rowSums(sample_counts))
rarefied <- rrarefy(sample_counts, sample = rarefaction_depth)
bray <- vegdist(rarefied, method = "bray")

# Lingoes correction avoids misleading axes when Bray-Curtis has negative
# eigenvalues in an unconstrained principal-coordinate analysis.
pcoa_fit <- pcoa(bray, correction = "lingoes")
pcoa_coords <- as.data.frame(pcoa_fit$vectors[, 1:2, drop = FALSE])
names(pcoa_coords) <- c("Axis1", "Axis2")
pcoa_coords$sample <- rownames(pcoa_coords)

relative_eig <- pcoa_fit$values$Rel_corr_eig
pcoa_axis1_pct <- 100 * relative_eig[1]
pcoa_axis2_pct <- 100 * relative_eig[2]

nmds_fit <- metaMDS(
  rarefied,
  distance = "bray",
  k = 2,
  trymax = 200,
  autotransform = FALSE,
  trace = 0
)
nmds_coords <- as.data.frame(scores(nmds_fit, display = "sites"))
names(nmds_coords) <- c("NMDS1", "NMDS2")
nmds_coords$sample <- rownames(nmds_coords)

group_labels <- c(
  "ND" = "ND-Con",
  "ND+10-HSA" = "ND-10-HSA",
  "HFD" = "HFD-Con",
  "HFD+10-HSA" = "HFD-10-HSA"
)
group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)
time_shapes <- c("W1" = 16, "W4" = 17, "W8" = 15)

metadata_plot <- metadata %>%
  mutate(
    Treatment = factor(
      unname(group_labels[Treatment]),
      levels = unname(group_labels)
    ),
    Week = factor(Week, levels = c("W1", "W4", "W8"))
  )

pcoa_df <- left_join(pcoa_coords, metadata_plot, by = "sample")
nmds_df <- left_join(nmds_coords, metadata_plot, by = "sample")

theme_ordination <- theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(color = "#4B5563", size = 9.5),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.35),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold"),
    aspect.ratio = 1
  )

p_pcoa <- ggplot(
  pcoa_df,
  aes(x = Axis1, y = Axis2, color = Treatment, shape = Week)
) +
  geom_hline(yintercept = 0, color = "#D1D5DB", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "#D1D5DB", linewidth = 0.35) +
  stat_ellipse(
    data = pcoa_df,
    aes(x = Axis1, y = Axis2, group = Treatment, color = Treatment),
    type = "t",
    level = 0.80,
    linewidth = 0.65,
    linetype = 2,
    alpha = 0.7,
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  geom_point(size = 3.0, alpha = 0.86, stroke = 0.6) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_shape_manual(values = time_shapes, drop = FALSE) +
  labs(
    title = "Bray–Curtis PCoA",
    subtitle = "Dashed curves show 80% treatment-group ellipses",
    x = sprintf("PCoA1 (%.1f%%)", pcoa_axis1_pct),
    y = sprintf("PCoA2 (%.1f%%)", pcoa_axis2_pct),
    color = "Treatment",
    shape = "Time point"
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 1),
    shape = guide_legend(order = 2, nrow = 1)
  ) +
  theme_ordination

p_nmds <- ggplot(
  nmds_df,
  aes(x = NMDS1, y = NMDS2, color = Treatment, shape = Week)
) +
  geom_hline(yintercept = 0, color = "#D1D5DB", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "#D1D5DB", linewidth = 0.35) +
  stat_ellipse(
    data = nmds_df,
    aes(x = NMDS1, y = NMDS2, group = Treatment, color = Treatment),
    type = "t",
    level = 0.80,
    linewidth = 0.65,
    linetype = 2,
    alpha = 0.7,
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  geom_point(size = 3.0, alpha = 0.86, stroke = 0.6) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_shape_manual(values = time_shapes, drop = FALSE) +
  labs(
    title = "Bray–Curtis NMDS",
    subtitle = sprintf(
      "2-dimensional solution; stress = %.3f",
      nmds_fit$stress
    ),
    x = "NMDS1",
    y = "NMDS2",
    color = "Treatment",
    shape = "Time point"
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 1),
    shape = guide_legend(order = 2, nrow = 1)
  ) +
  theme_ordination

combined <- (p_pcoa + p_nmds) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Bray–Curtis beta diversity",
    subtitle = paste0(
      "Top 1,000 filtered bacterial species; rarefied to ",
      format(rarefaction_depth, big.mark = ","),
      " reads/sample. Color = treatment; shape = time point."
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(color = "#4B5563", size = 10)
    )
  ) &
  theme(legend.position = "bottom")

combined_png <- file.path(out_dir, "bray_curtis_PCoA_NMDS.png")
combined_pdf <- file.path(out_dir, "bray_curtis_PCoA_NMDS.pdf")
pcoa_png <- file.path(out_dir, "bray_curtis_PCoA.png")
nmds_png <- file.path(out_dir, "bray_curtis_NMDS.png")

ggsave(combined_png, combined, width = 13, height = 7.4, dpi = 300, bg = "white")
ggsave(combined_pdf, combined, width = 13, height = 7.4, device = cairo_pdf)
ggsave(pcoa_png, p_pcoa, width = 7.2, height = 7.0, dpi = 300, bg = "white")
ggsave(nmds_png, p_nmds, width = 7.2, height = 7.0, dpi = 300, bg = "white")

write.csv(
  pcoa_df,
  file.path(out_dir, "bray_curtis_PCoA_coordinates.csv"),
  row.names = FALSE
)
write.csv(
  nmds_df,
  file.path(out_dir, "bray_curtis_NMDS_coordinates.csv"),
  row.names = FALSE
)
writeLines(
  c(
    paste0("Rarefaction depth: ", rarefaction_depth),
    "Distance: Bray-Curtis",
    "PCoA correction: Lingoes",
    sprintf("PCoA1 explained: %.4f%%", pcoa_axis1_pct),
    sprintf("PCoA2 explained: %.4f%%", pcoa_axis2_pct),
    sprintf("NMDS stress: %.6f", nmds_fit$stress),
    paste0("NMDS converged: ", nmds_fit$converged),
    "Random seed: 20260716"
  ),
  file.path(out_dir, "bray_curtis_ordination_stats.txt")
)

image_uri <- base64enc::dataURI(file = combined_png, mime = "image/png")
writeLines(
  c(
    '<div id="bray-ordination">',
    paste0(
      '  <img alt="Side-by-side Bray-Curtis PCoA and NMDS plots. Point color represents treatment group and point shape represents W1, W4, or W8." src="',
      image_uri,
      '">'
    ),
    '</div>',
    '<style>',
    '#bray-ordination { width: 100%; }',
    '#bray-ordination img { display: block; width: 100%; height: auto; }',
    '</style>'
  ),
  file.path(vis_dir, "bray-pcoa-nmds.html")
)

cat("PCoA1:", pcoa_axis1_pct, "\n")
cat("PCoA2:", pcoa_axis2_pct, "\n")
cat("NMDS stress:", nmds_fit$stress, "\n")
cat(combined_png, "\n")
