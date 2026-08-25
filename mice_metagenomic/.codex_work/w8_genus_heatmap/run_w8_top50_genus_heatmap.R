suppressPackageStartupMessages({
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

root <- normalizePath(".", mustWork = TRUE)
input_dir <- file.path(root, "outputs", "reanalysis_corrected_metadata")
output_dir <- file.path(root, "outputs", "W8_top50_genus_heatmap")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

counts <- read.csv(
  file.path(input_dir, "filtered_bacterial_top1000_counts.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
metadata <- read.csv(
  file.path(input_dir, "alpha_diversity_by_sample.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
) |>
  filter(Week == "W8") |>
  select(sample, Treatment, Subject)

group_order <- c("ND", "ND+10-HSA", "HFD", "HFD+10-HSA")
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

metadata <- metadata |>
  mutate(
    Treatment = factor(Treatment, levels = group_order),
    Group = factor(group_labels[as.character(Treatment)],
      levels = unname(group_labels[group_order])
    )
  ) |>
  arrange(Treatment, Subject)

samples <- metadata$sample
stopifnot(all(samples %in% colnames(counts)))

counts$Genus <- sub("^g__", "", counts$genus)
counts$Family <- sub("^f__", "", counts$family)
counts$Genus[counts$Genus %in% c("", "NA", "unclassified", "uncultured")] <- NA
counts$Family[counts$Family %in% c("", "NA", "unclassified", "uncultured")] <- "Unclassified"

genus_counts <- counts |>
  filter(!is.na(Genus)) |>
  select(Genus, all_of(samples)) |>
  group_by(Genus) |>
  summarise(across(all_of(samples), sum), .groups = "drop")

genus_matrix <- as.matrix(genus_counts[, samples, drop = FALSE])
storage.mode(genus_matrix) <- "numeric"
rownames(genus_matrix) <- genus_counts$Genus

relative_pct <- sweep(genus_matrix, 2, colSums(genus_matrix), "/") * 100
mean_relative_pct <- rowMeans(relative_pct)
top50_names <- names(sort(mean_relative_pct, decreasing = TRUE))[1:50]
top50_relative_pct <- relative_pct[top50_names, samples, drop = FALSE]

# Log transform before row-wise standardization to limit domination by extreme counts.
log_relative <- log10(top50_relative_pct + 1e-4)
row_zscore <- t(scale(t(log_relative)))
row_zscore[!is.finite(row_zscore)] <- 0
row_zscore_clipped <- pmax(pmin(row_zscore, 2.5), -2.5)

genus_family <- counts |>
  filter(!is.na(Genus)) |>
  mutate(W8_Total = rowSums(across(all_of(samples)))) |>
  group_by(Genus, Family) |>
  summarise(W8_Total = sum(W8_Total), .groups = "drop") |>
  arrange(Genus, desc(W8_Total)) |>
  group_by(Genus) |>
  slice_head(n = 1) |>
  ungroup() |>
  select(Genus, Family)

top50_family <- genus_family$Family[match(top50_names, genus_family$Genus)]

top50_table <- data.frame(
  Rank = seq_along(top50_names),
  Genus = top50_names,
  Family = top50_family,
  Mean_Relative_Abundance_pct = mean_relative_pct[top50_names],
  Prevalence_pct = rowMeans(top50_relative_pct > 0) * 100,
  stringsAsFactors = FALSE
)

# Cluster mice separately within each treatment group, then concatenate the
# four group-specific orders. Dendrograms are intentionally not displayed.
clustered_samples <- unlist(lapply(
  levels(metadata$Group),
  function(group_name) {
    group_samples <- metadata$sample[metadata$Group == group_name]
    group_hclust <- hclust(
      dist(t(row_zscore_clipped[, group_samples, drop = FALSE])),
      method = "complete"
    )
    group_samples[group_hclust$order]
  }
), use.names = FALSE)

metadata <- metadata[match(clustered_samples, metadata$sample), , drop = FALSE]
top50_relative_pct <- top50_relative_pct[, clustered_samples, drop = FALSE]
row_zscore_clipped <- row_zscore_clipped[, clustered_samples, drop = FALSE]

relative_output <- data.frame(
  Genus = rownames(top50_relative_pct),
  top50_relative_pct,
  check.names = FALSE
)
zscore_output <- data.frame(
  Genus = rownames(row_zscore_clipped),
  row_zscore_clipped,
  check.names = FALSE
)
sample_annotation <- metadata |>
  transmute(
    Cluster_Order = row_number(),
    Sample = sample,
    Mouse = Subject,
    Group = as.character(Group)
  )

write.csv(
  top50_table,
  file.path(output_dir, "W8_top50_genera_summary.csv"),
  row.names = FALSE
)
write.csv(
  relative_output,
  file.path(output_dir, "W8_top50_genera_relative_abundance_pct.csv"),
  row.names = FALSE
)
write.csv(
  zscore_output,
  file.path(output_dir, "W8_top50_genera_log10_row_Zscore.csv"),
  row.names = FALSE
)
write.csv(
  sample_annotation,
  file.path(output_dir, "W8_sample_group_annotation.csv"),
  row.names = FALSE
)

column_labels <- metadata$Subject
column_groups <- metadata$Group
row_family <- top50_family[match(rownames(row_zscore_clipped), top50_names)]

top_annotation <- HeatmapAnnotation(
  Group = column_groups,
  col = list(Group = group_colors),
  annotation_name_side = "left",
  simple_anno_size = unit(4.5, "mm"),
  gp = gpar(col = NA),
  show_legend = TRUE
)

family_levels <- sort(unique(row_family))
family_colors <- setNames(
  hcl.colors(length(family_levels), palette = "Dynamic"),
  family_levels
)
if ("Unclassified" %in% family_levels) {
  family_colors["Unclassified"] <- "#BDBDBD"
}

family_annotation <- rowAnnotation(
  Family = factor(row_family, levels = family_levels),
  col = list(Family = family_colors),
  simple_anno_size = unit(5.5, "mm"),
  gp = gpar(col = "#FFFFFF", lwd = 0.35),
  show_legend = TRUE,
  annotation_legend_param = list(
    Family = list(
      title = "Family",
      ncol = 2,
      by_row = TRUE,
      grid_height = unit(3.5, "mm"),
      grid_width = unit(3.5, "mm"),
      labels_gp = gpar(fontsize = 7)
    )
  ),
  show_annotation_name = TRUE,
  annotation_name_rot = 90,
  annotation_name_gp = gpar(fontsize = 10, fontface = "bold"),
  width = unit(7, "mm")
)

heatmap_colors <- colorRamp2(
  c(-2.5, 0, 2.5),
  c("#2166AC", "#F7F7F7", "#B2182B")
)

ht <- Heatmap(
  row_zscore_clipped,
  name = "Row Z-score",
  col = heatmap_colors,
  top_annotation = top_annotation,
  left_annotation = family_annotation,
  column_split = column_groups,
  cluster_rows = TRUE,
  show_row_dend = FALSE,
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "complete",
  cluster_columns = FALSE,
  show_column_dend = FALSE,
  column_labels = column_labels,
  column_names_rot = 60,
  column_names_gp = gpar(fontsize = 8),
  row_names_gp = gpar(fontsize = 8, fontface = "italic"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  row_title = "Top 50 genera",
  row_title_gp = gpar(fontsize = 11, fontface = "bold"),
  column_gap = unit(2.5, "mm"),
  border = TRUE,
  rect_gp = gpar(col = "#F3F4F6", lwd = 0.25),
  heatmap_legend_param = list(
    title = "log10 abundance\nrow Z-score",
    at = c(-2, -1, 0, 1, 2),
    legend_height = unit(42, "mm")
  )
)

draw_heatmap <- function() {
  draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    column_title = "Week 8: Top 50 genera across individual mice",
    column_title_gp = gpar(fontsize = 16, fontface = "bold"),
    padding = unit(c(10, 10, 10, 10), "mm")
  )
}

png(
  file.path(output_dir, "W8_top50_genus_individual_mouse_heatmap.png"),
  width = 4600,
  height = 5200,
  res = 320,
  bg = "white"
)
draw_heatmap()
dev.off()

pdf(
  file.path(output_dir, "W8_top50_genus_individual_mouse_heatmap.pdf"),
  width = 14.5,
  height = 16.5,
  useDingbats = FALSE
)
draw_heatmap()
dev.off()

notes <- c(
  "Input: corrected metadata and the filtered top 1000 bacterial species.",
  "Time point: W8 only; four groups, n=10 per group.",
  "Species counts were summed to genus level; unclassified genera were excluded.",
  "The family assigned to each genus is the family contributing the largest W8 read total for that genus and is displayed as a colored row annotation block.",
  "Top 50 genera were selected by mean relative abundance across all 40 W8 samples.",
  "Heatmap values: log10(relative abundance percentage + 1e-4), then Z-score within each genus; displayed values clipped to [-2.5, 2.5].",
  "Mice were hierarchically clustered independently within each treatment group using Euclidean distance and complete linkage.",
  "Genera were hierarchically clustered using Euclidean distance and complete linkage.",
  "All row and column dendrograms are hidden; only the resulting order is displayed.",
  "Group colors: ND-Con #65bab7; ND-10-HSA #a6cfce; HFD-Con #f1616a; HFD-10-HSA #f4a1b0."
)
writeLines(notes, file.path(output_dir, "W8_top50_genus_heatmap_notes.txt"))

print(top50_table)
