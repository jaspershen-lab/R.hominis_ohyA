#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggnewscale)
  library(ggforce)
  library(scales)
})

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
project_dir <- normalizePath(file.path(script_directory, ".."), mustWork = TRUE)

input_dir <- file.path(
  project_dir,
  "results",
  "HFD10_vs_HFD_DEG_FDR0.05_absLog2FC0.5_enrichment_PCA4groups"
)
output_dir <- file.path(
  project_dir,
  "results",
  "HFD10_upregulated_KEGG_gene_network_heatmap_26clean"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

pathway_file <- file.path(
  input_dir,
  "HFD10_upregulated_66_DEGs_metabolic_top10_KEGG_bubble_data.csv"
)
edge_file <- file.path(
  input_dir,
  "HFD10_upregulated_66_DEGs_metabolic_top10_spaced_sankey_bubble_gene_pathway_edges.csv"
)
de_file <- file.path(input_dir, "HFD10_vs_HFD_all_tested_genes_limma.csv")
fpkm_file <- file.path(project_dir, "All_gene_fpkm.xlsx")
metadata_file <- file.path(project_dir, "Metadata.xlsx")

# Samples previously designated as potential tissue contamination.
# WF033 and WF046 are intentionally retained, following the prior analysis.
excluded_samples <- c(
  "WF005", "WF007", "WF009", "WF012", "WF018", "WF020", "WF032",
  "WF034", "WF035", "WF036", "WF041", "WF042", "WF044", "WF047"
)

group_levels <- c("ND-Con", "ND-10-HSA", "HFD-Con", "HFD-10-HSA")
group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)

parse_gene_ratio <- function(x) {
  parts <- strsplit(x, "/", fixed = TRUE)
  vapply(parts, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
}

pathways <- read_csv(pathway_file, show_col_types = FALSE) %>%
  mutate(
    pathway_rank = row_number(),
    gene_ratio_value = parse_gene_ratio(GeneRatio),
    pathway_log10_p = -log10(pmax(pvalue, .Machine$double.xmin)),
    key_pathway = Description %in% c(
      "Linoleic acid metabolism",
      "Fatty acid degradation",
      "PPAR signaling pathway"
    )
  )

edges <- read_csv(edge_file, show_col_types = FALSE) %>%
  distinct(gene_id, symbol, pathway_id, pathway, pathway_rank, .keep_all = TRUE)

de_results <- read_csv(de_file, show_col_types = FALSE) %>%
  select(gene_id, symbol_de = symbol, logFC, P.Value, adj.P.Val)

ppara_de <- de_results %>%
  filter(tolower(symbol_de) == "ppara") %>%
  slice(1)

stopifnot(nrow(ppara_de) == 1L)

# Ppara is added as the upstream receptor/regulator requested by the user.
# It belongs to the PPAR pathway but is not one of the 66 FDR-significant,
# |log2FC| >= 0.5 upregulated genes.
edges <- bind_rows(
  edges,
  tibble(
    gene_id = ppara_de$gene_id,
    symbol = "Ppara",
    logFC = ppara_de$logFC,
    adj.P.Val = ppara_de$adj.P.Val,
    pathway_id = "ko03320",
    pathway = "PPAR signaling pathway",
    pathway_rank = pathways$pathway_rank[pathways$ID == "ko03320"]
  )
) %>%
  distinct(gene_id, symbol, pathway_id, .keep_all = TRUE)

gene_stats <- edges %>%
  distinct(gene_id, symbol) %>%
  left_join(de_results, by = "gene_id") %>%
  mutate(
    symbol = coalesce(symbol, symbol_de),
    gene_log10_p = -log10(pmax(P.Value, .Machine$double.xmin))
  ) %>%
  select(-symbol_de)

# Barycentric ordering reduces line crossings while keeping pathways in the
# enrichment order used in the original dot plot.
gene_order <- edges %>%
  group_by(gene_id, symbol) %>%
  summarise(
    mean_pathway_rank = mean(pathway_rank),
    first_pathway_rank = min(pathway_rank),
    pathway_degree = n_distinct(pathway_id),
    .groups = "drop"
  ) %>%
  arrange(mean_pathway_rank, first_pathway_rank, desc(pathway_degree), symbol) %>%
  mutate(gene_order = row_number())

n_gene <- nrow(gene_order)
gene_nodes <- gene_order %>%
  left_join(gene_stats, by = c("gene_id", "symbol")) %>%
  mutate(
    x = 1.12,
    y = n_gene - gene_order + 1,
    is_ppara = tolower(symbol) == "ppara"
  )

pathway_nodes <- pathways %>%
  transmute(
    pathway_id = ID,
    pathway = Description,
    pathway_rank,
    gene_ratio = gene_ratio_value,
    enrichment_p = pvalue,
    pathway_log10_p,
    Count,
    key_pathway,
    x = 0,
    y = scales::rescale(
      rev(pathway_rank),
      to = c(1.7, n_gene - 0.7),
      from = range(rev(pathway_rank))
    )
  )

edge_plot <- edges %>%
  left_join(
    pathway_nodes %>% select(pathway_id, path_x = x, path_y = y),
    by = "pathway_id"
  ) %>%
  left_join(
    gene_nodes %>% select(gene_id, gene_x = x, gene_y = y),
    by = "gene_id"
  )

# Four control points define a cubic Bezier curve with horizontal tangents at
# both nodes. This gives a soft, flowing network rather than circular arcs.
edge_bezier <- edge_plot %>%
  mutate(edge_id = row_number()) %>%
  rowwise() %>%
  reframe(
    edge_id = edge_id,
    point_order = 1:4,
    x = c(
      path_x + 0.03,
      path_x + 0.39,
      gene_x - 0.39,
      gene_x - 0.025
    ),
    y = c(path_y, path_y, gene_y, gene_y)
  ) %>%
  ungroup()

metadata <- read_excel(metadata_file) %>%
  mutate(
    sample = as.character(sample),
    group = case_when(
      Treatment == "ND" ~ "ND-Con",
      Treatment == "ND+10-HSA" ~ "ND-10-HSA",
      Treatment == "HFD" ~ "HFD-Con",
      Treatment == "HFD+10-HSA" ~ "HFD-10-HSA",
      TRUE ~ NA_character_
    ),
    group = factor(group, levels = group_levels)
  ) %>%
  filter(!sample %in% excluded_samples, !is.na(group))

stopifnot(nrow(metadata) == 26L)

fpkm <- read_excel(fpkm_file, sheet = "All_gene_fpkm") %>%
  rename(gene_id = `#ID`)

sample_columns <- intersect(metadata$sample, names(fpkm))
stopifnot(length(sample_columns) == 26L)

expression_rows <- fpkm %>%
  filter(gene_id %in% gene_nodes$gene_id) %>%
  distinct(gene_id, .keep_all = TRUE)

missing_genes <- setdiff(gene_nodes$gene_id, expression_rows$gene_id)
if (length(missing_genes) > 0) {
  stop("Genes missing from FPKM matrix: ", paste(missing_genes, collapse = ", "))
}

expression_rows <- expression_rows[
  match(gene_nodes$gene_id, expression_rows$gene_id),
  ,
  drop = FALSE
]

expression_matrix <- as.matrix(expression_rows[, sample_columns, drop = FALSE])
storage.mode(expression_matrix) <- "double"
rownames(expression_matrix) <- gene_nodes$symbol
log_expression <- log2(expression_matrix + 1)
row_z <- t(scale(t(log_expression)))
row_z[!is.finite(row_z)] <- 0
row_z <- pmax(pmin(row_z, 2.5), -2.5)

# Cluster samples only within each biological group, preserving group order.
group_hclust <- setNames(lapply(group_levels, function(g) {
  group_samples <- metadata$sample[metadata$group == g]
  if (length(group_samples) <= 2) {
    return(NULL)
  }
  hclust(dist(t(row_z[, group_samples, drop = FALSE])))
}), group_levels)

ordered_by_group <- setNames(lapply(group_levels, function(g) {
  group_samples <- metadata$sample[metadata$group == g]
  hc <- group_hclust[[g]]
  if (is.null(hc)) group_samples else group_samples[hc$order]
}), group_levels)

ordered_samples <- unlist(ordered_by_group, use.names = FALSE)

heat_step <- 0.105
group_gap <- 0.18
heat_cursor <- 1.55
sample_annotation_list <- vector("list", length(group_levels))
for (i in seq_along(group_levels)) {
  g <- group_levels[i]
  samples_g <- ordered_by_group[[g]]
  x_g <- heat_cursor + (seq_along(samples_g) - 1) * heat_step
  sample_annotation_list[[i]] <- tibble(
    sample = samples_g,
    group = factor(g, levels = group_levels),
    heat_x = x_g
  )
  heat_cursor <- max(x_g) + heat_step + group_gap
}

sample_annotation <- bind_rows(sample_annotation_list) %>%
  left_join(metadata %>% select(sample, Treatment), by = "sample") %>%
  mutate(sample_index = row_number())

gene_y_lookup <- setNames(gene_nodes$y, gene_nodes$symbol)
heatmap_long <- as.data.frame(row_z[, ordered_samples, drop = FALSE]) %>%
  mutate(symbol = rownames(.)) %>%
  pivot_longer(-symbol, names_to = "sample", values_to = "row_z") %>%
  left_join(
    sample_annotation %>% select(sample, group, sample_index, heat_x),
    by = "sample"
  ) %>%
  mutate(gene_y = unname(gene_y_lookup[symbol]))

group_spans <- sample_annotation %>%
  group_by(group) %>%
  summarise(
    xmin = min(heat_x) - 0.0525,
    xmax = max(heat_x) + 0.0525,
    xmid = mean(c(xmin, xmax)),
    .groups = "drop"
  )

build_dendrogram_segments <- function(hc, x_lookup, y_base, y_top, group_name) {
  if (is.null(hc)) {
    return(tibble())
  }
  n_merge <- nrow(hc$merge)
  node_x <- rep(NA_real_, n_merge)
  segment_list <- vector("list", n_merge)

  child_position <- function(index) {
    if (index < 0) {
      sample_name <- hc$labels[-index]
      return(list(x = unname(x_lookup[sample_name]), height = 0))
    }
    list(x = node_x[index], height = hc$height[index])
  }

  for (i in seq_len(n_merge)) {
    left <- child_position(hc$merge[i, 1])
    right <- child_position(hc$merge[i, 2])
    parent_height <- hc$height[i]
    node_x[i] <- mean(c(left$x, right$x))
    segment_list[[i]] <- tibble(
      x = c(left$x, right$x, left$x),
      xend = c(left$x, right$x, right$x),
      height = c(left$height, right$height, parent_height),
      height_end = c(parent_height, parent_height, parent_height)
    )
  }

  max_height <- max(hc$height)
  bind_rows(segment_list) %>%
    mutate(
      y = y_base + height / max_height * (y_top - y_base),
      yend = y_base + height_end / max_height * (y_top - y_base),
      group = group_name
    )
}

x_lookup <- setNames(sample_annotation$heat_x, sample_annotation$sample)
dendrogram_segments <- bind_rows(lapply(group_levels, function(g) {
  build_dendrogram_segments(
    group_hclust[[g]],
    x_lookup,
    y_base = n_gene + 1.0,
    y_top = n_gene + 2.0,
    group_name = g
  )
}))

heat_x_min <- min(sample_annotation$heat_x) - 0.0525
heat_x_max <- max(sample_annotation$heat_x) + 0.0525

write_csv(pathway_nodes, file.path(output_dir, "pathway_nodes.csv"))
write_csv(gene_nodes, file.path(output_dir, "gene_nodes_with_DE_statistics.csv"))
write_csv(edge_plot, file.path(output_dir, "pathway_gene_edges.csv"))
write_csv(sample_annotation, file.path(output_dir, "sample_annotation_26clean.csv"))
write_csv(
  heatmap_long,
  file.path(output_dir, "top10_metabolic_KEGG_gene_expression_row_zscores_26clean.csv")
)

pathway_size_breaks <- c(0.08, 0.12, 0.16)
gene_p_breaks <- c(2, 4, 6, 8)

p <- ggplot() +
  ggforce::geom_bezier(
    data = edge_bezier,
    aes(x = x, y = y, group = edge_id),
    color = "#9CA2A8",
    linewidth = 0.40,
    alpha = 0.28,
    lineend = "round"
  ) +
  geom_point(
    data = pathway_nodes,
    aes(x = x, y = y, size = gene_ratio, fill = pathway_log10_p),
    shape = 21,
    color = "#7F3B12",
    stroke = 0.35
  ) +
  geom_text(
    data = pathway_nodes,
    aes(
      x = x - 0.07,
      y = y,
      label = pathway,
      color = key_pathway
    ),
    hjust = 1,
    size = 3.35,
    fontface = "bold",
    lineheight = 0.95,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(`TRUE` = "#CC1F1A", `FALSE` = "#25292D")) +
  scale_size_area(
    name = "Pathway GeneRatio",
    breaks = pathway_size_breaks,
    labels = percent_format(accuracy = 1),
    max_size = 14,
    guide = guide_legend(order = 1)
  ) +
  scale_fill_gradient(
    name = expression(-log[10]("KEGG raw P")),
    low = "#FDCB58",
    high = "#C53A08",
    guide = guide_colorbar(order = 2, barwidth = unit(36, "mm"))
  ) +
  ggnewscale::new_scale("size") +
  ggnewscale::new_scale_fill() +
  geom_point(
    data = gene_nodes,
    aes(x = x, y = y, size = gene_log10_p),
    shape = 24,
    fill = "#8E6BB5",
    color = "#2C3034",
    stroke = 0.38
  ) +
  geom_text(
    data = gene_nodes,
    aes(
      x = x + 0.045,
      y = y,
      label = ifelse(is_ppara, "Ppara\u2020", symbol)
    ),
    hjust = 0,
    size = 3.0,
    fontface = "italic",
    color = "#22262A"
  ) +
  scale_size_area(
    name = expression("Gene " * -log[10]("DE raw P")),
    breaks = gene_p_breaks,
    max_size = 6.4,
    guide = guide_legend(order = 3)
  ) +
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = heatmap_long,
    aes(x = heat_x, y = gene_y, fill = row_z),
    width = 0.102,
    height = 0.88,
    color = "#F4F4F4",
    linewidth = 0.16
  ) +
  scale_fill_gradient2(
    name = "Row Z-score",
    low = "#377EB8",
    mid = "#F7F7F7",
    high = "#E64B35",
    midpoint = 0,
    limits = c(-2.5, 2.5),
    oob = squish,
    guide = guide_colorbar(order = 4, barwidth = unit(36, "mm"))
  ) +
  ggnewscale::new_scale_fill() +
  geom_rect(
    data = group_spans,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = n_gene + 0.55,
      ymax = n_gene + 0.93,
      fill = group
    ),
    color = NA
  ) +
  scale_fill_manual(values = group_colors, guide = "none") +
  geom_rect(
    data = group_spans,
    aes(xmin = xmin, xmax = xmax, ymin = 0.55, ymax = n_gene + 0.48),
    inherit.aes = FALSE,
    fill = NA,
    color = "#202124",
    linewidth = 0.62
  ) +
  geom_text(
    data = group_spans,
    aes(x = xmid, y = n_gene + 1.28, label = group),
    fontface = "bold",
    size = 3.3,
    color = "#22262A"
  ) +
  geom_text(
    data = sample_annotation,
    aes(x = heat_x, y = 0.15, label = sample),
    angle = 58,
    hjust = 1,
    vjust = 0.5,
    size = 2.15,
    color = "#4A4F54"
  ) +
  annotate(
    "text",
    x = 0,
    y = n_gene + 2.05,
    label = "Metabolism-related KEGG pathways",
    fontface = "bold",
    size = 4.0,
    color = "#202124"
  ) +
  annotate(
    "text",
    x = 1.12,
    y = n_gene + 2.05,
    label = "Pathway-associated genes",
    fontface = "bold",
    size = 4.0,
    color = "#202124"
  ) +
  annotate(
    "text",
    x = mean(c(heat_x_min, heat_x_max)),
    y = n_gene + 2.05,
    label = "Liver expression in 26 contamination-filtered mice",
    fontface = "bold",
    size = 4.0,
    color = "#202124"
  ) +
  coord_cartesian(
    xlim = c(-1.28, heat_x_max + 0.28),
    ylim = c(-0.45, n_gene + 2.55),
    clip = "off"
  ) +
  labs(
    title = "KEGG pathway–gene network integrated with four-group liver expression",
    subtitle = paste0(
      "Pathway circles: size = GeneRatio and color = enrichment P; ",
      "gene triangles: size = HFD-10-HSA versus HFD-Con differential P"
    ),
    caption = "\u2020 Ppara was added as the upstream PPAR-pathway regulator (log2FC = 0.29, raw P = 0.011, FDR = 0.125).",
    x = NULL,
    y = NULL
  ) +
  theme_void(base_family = "Arial") +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0,
      margin = margin(b = 4)
    ),
    plot.subtitle = element_text(
      size = 10.5,
      color = "#60676F",
      hjust = 0,
      margin = margin(b = 9)
    ),
    plot.caption = element_text(
      size = 8.5,
      color = "#60676F",
      hjust = 0,
      margin = margin(t = 5)
    ),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.box.just = "left",
    legend.spacing.x = unit(4, "mm"),
    legend.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 8),
    plot.margin = margin(12, 18, 12, 14)
  )

png_file <- file.path(
  output_dir,
  "KEGG_pathway_gene_smooth_network_heatmap_with_Ppara_26clean.png"
)
pdf_file <- file.path(
  output_dir,
  "KEGG_pathway_gene_smooth_network_heatmap_with_Ppara_26clean.pdf"
)
tiff_file <- file.path(
  output_dir,
  "KEGG_pathway_gene_smooth_network_heatmap_with_Ppara_26clean_600dpi.tiff"
)

ggsave(
  png_file,
  p,
  width = 18,
  height = 11,
  units = "in",
  dpi = 400,
  bg = "white"
)
ggsave(
  pdf_file,
  p,
  width = 18,
  height = 11,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
ggsave(
  tiff_file,
  p,
  width = 18,
  height = 11,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

writeLines(
  c(
    "Figure: smooth Bezier KEGG pathway–gene network and four-group heatmap",
    paste0("Pathways: ", nrow(pathway_nodes)),
    paste0("Unique genes: ", nrow(gene_nodes)),
    paste0("Pathway–gene edges: ", nrow(edge_plot)),
    paste0("Clean samples: ", nrow(sample_annotation)),
    "Pathway bubble area: GeneRatio",
    "Pathway bubble color: -log10(raw KEGG enrichment P)",
    "Gene triangle area: -log10(raw limma P for HFD-10-HSA vs HFD-Con)",
    "Heatmap: per-gene Z-score of log2(FPKM + 1)",
    "Samples: four separated panels; no dendrograms are displayed",
    "Group annotation: one continuous color bar per treatment group",
    "Ppara added to the PPAR signaling pathway: log2FC=0.2895, raw P=0.01125, FDR=0.1245",
    "WF033 and WF046 retained; 14 previously flagged samples excluded"
  ),
  file.path(output_dir, "figure_method_summary.txt")
)

message("Saved: ", png_file)
message("Saved: ", pdf_file)
message("Saved: ", tiff_file)
