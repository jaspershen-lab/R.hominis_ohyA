#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(scales)
})

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
metabolome_directory <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}

input_file <- file.path(
  metabolome_directory,
  "results_seven_genes_liver_metabolite_correlation_26clean",
  "seven_genes_liver41_metabolite_correlations_26clean.csv"
)

output_dir <- file.path(
  metabolome_directory,
  "results_seven_genes_liver_metabolite_correlation_26clean",
  "partial_correlation_network"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

gene_order <- c("Scd1", "Cyp4a14", "Cyp3a11", "Hmgcs2", "Acox1", "Acsl1", "Ppara")
category_order <- c(
  "Fatty acids / derivatives",
  "Acylcarnitines",
  "Phosphatidylcholines"
)

category_colors <- c(
  "Fatty acids / derivatives" = "#F28E2B",
  "Acylcarnitines" = "#4E79A7",
  "Phosphatidylcholines" = "#59A14F"
)
edge_colors <- c(
  "Positive" = "#C95F63",
  "Negative" = "#4E86A6"
)

all_results <- read_csv(input_file, show_col_types = FALSE) %>%
  mutate(
    gene = factor(gene, levels = gene_order),
    category = factor(category, levels = category_order)
  )

edges <- all_results %>%
  filter(partial_spearman_raw_p_group_adjusted < 0.05) %>%
  transmute(
    gene = as.character(gene),
    metabolite,
    category = as.character(category),
    n,
    partial_rho = partial_spearman_rho_group_adjusted,
    raw_p = partial_spearman_raw_p_group_adjusted,
    global_FDR = partial_spearman_FDR_BH_global_287_pairs,
    direction = if_else(partial_rho > 0, "Positive", "Negative"),
    abs_rho = abs(partial_rho),
    edge_alpha = rescale(-log10(raw_p), to = c(0.34, 0.86))
  )

# Only connected genes are displayed. This automatically removes Ppara, which
# has no group-adjusted partial-Spearman association with raw P < 0.05.
connected_genes <- gene_order[gene_order %in% unique(edges$gene)]

metabolite_order_table <- all_results %>%
  filter(metabolite %in% unique(edges$metabolite)) %>%
  mutate(category_rank = match(as.character(category), category_order)) %>%
  group_by(metabolite, category, category_rank) %>%
  summarise(
    best_p = min(partial_spearman_raw_p_group_adjusted, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(category_rank, best_p, metabolite)

# Insert angular gaps between the three metabolite classes.
category_gap <- 1.35
metabolite_order_table <- metabolite_order_table %>%
  mutate(
    category = as.character(category),
    category_index = match(category, category_order)
  ) %>%
  arrange(category_index, best_p, metabolite) %>%
  mutate(
    position = row_number() + (category_index - 1) * category_gap
  )

circle_units <- nrow(metabolite_order_table) + length(category_order) * category_gap
start_angle <- 96

metabolite_nodes <- metabolite_order_table %>%
  mutate(
    theta_deg = start_angle - 360 * (position - 0.5) / circle_units,
    theta = theta_deg * pi / 180,
    x = cos(theta),
    y = sin(theta),
    label_radius = 1.10,
    label_x = label_radius * cos(theta),
    label_y = label_radius * sin(theta),
    label_angle = if_else(cos(theta) < 0, theta_deg + 180, theta_deg),
    label_hjust = if_else(cos(theta) < 0, 1, 0)
  )

gene_angles_deg <- start_angle - seq(
  0,
  360 - 360 / length(connected_genes),
  length.out = length(connected_genes)
)
gene_radius <- 0.45
gene_nodes <- tibble(
  gene = connected_genes,
  theta_deg = gene_angles_deg,
  theta = theta_deg * pi / 180,
  x = gene_radius * cos(theta),
  y = gene_radius * sin(theta),
  label_x = 0.315 * cos(theta),
  label_y = 0.315 * sin(theta),
  label_hjust = if_else(cos(theta) < -0.15, 1, if_else(cos(theta) > 0.15, 0, 0.5))
)

gene_degree <- edges %>%
  count(gene, name = "degree")
metabolite_degree <- edges %>%
  count(metabolite, name = "degree")

gene_nodes <- gene_nodes %>%
  left_join(gene_degree, by = "gene") %>%
  mutate(node_size = rescale(degree, to = c(7.5, 11.5)))

metabolite_nodes <- metabolite_nodes %>%
  left_join(metabolite_degree, by = "metabolite") %>%
  mutate(node_size = rescale(degree, to = c(4.3, 7.3)))

edge_coordinates <- edges %>%
  left_join(
    gene_nodes %>% select(gene, gene_x = x, gene_y = y),
    by = "gene"
  ) %>%
  left_join(
    metabolite_nodes %>% select(metabolite, metabolite_x = x, metabolite_y = y),
    by = "metabolite"
  ) %>%
  mutate(edge_id = row_number())

make_bezier <- function(edge_row, n_points = 80) {
  t <- seq(0, 1, length.out = n_points)
  p0x <- edge_row$gene_x
  p0y <- edge_row$gene_y
  p1x <- edge_row$gene_x * 0.42
  p1y <- edge_row$gene_y * 0.42
  p2x <- edge_row$metabolite_x * 0.56
  p2y <- edge_row$metabolite_y * 0.56
  p3x <- edge_row$metabolite_x * 0.975
  p3y <- edge_row$metabolite_y * 0.975

  tibble(
    edge_id = edge_row$edge_id,
    t = t,
    x = (1 - t)^3 * p0x +
      3 * (1 - t)^2 * t * p1x +
      3 * (1 - t) * t^2 * p2x +
      t^3 * p3x,
    y = (1 - t)^3 * p0y +
      3 * (1 - t)^2 * t * p1y +
      3 * (1 - t) * t^2 * p2y +
      t^3 * p3y,
    direction = edge_row$direction,
    abs_rho = edge_row$abs_rho,
    edge_alpha = edge_row$edge_alpha
  )
}

edge_paths <- bind_rows(
  lapply(seq_len(nrow(edge_coordinates)), function(i) {
    make_bezier(edge_coordinates[i, ])
  })
)

make_circle <- function(radius, n = 720) {
  angle <- seq(0, 2 * pi, length.out = n)
  tibble(
    x = radius * cos(angle),
    y = radius * sin(angle)
  )
}

outer_circle <- make_circle(1)
inner_circle <- make_circle(gene_radius)

category_arcs <- metabolite_nodes %>%
  group_by(category) %>%
  summarise(
    min_theta = min(theta),
    max_theta = max(theta),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  do({
    category_name <- .$category
    theta_values <- seq(.$min_theta - 0.045, .$max_theta + 0.045, length.out = 140)
    tibble(
      category = category_name,
      x = 1.015 * cos(theta_values),
      y = 1.015 * sin(theta_values)
    )
  }) %>%
  ungroup()

network_plot <- ggplot() +
  geom_path(
    data = outer_circle,
    aes(x = x, y = y),
    colour = "#D8D8D8",
    linewidth = 0.35
  ) +
  geom_path(
    data = inner_circle,
    aes(x = x, y = y),
    colour = "#E2E2E2",
    linewidth = 0.35
  ) +
  geom_path(
    data = category_arcs,
    aes(x = x, y = y, group = category, colour = category),
    linewidth = 4.2,
    alpha = 0.22,
    lineend = "round",
    show.legend = FALSE
  ) +
  geom_path(
    data = edge_paths,
    aes(
      x = x,
      y = y,
      group = edge_id,
      colour = direction,
      linewidth = abs_rho,
      alpha = edge_alpha
    ),
    lineend = "round"
  ) +
  geom_point(
    data = gene_nodes,
    aes(x = x, y = y, size = node_size),
    shape = 21,
    fill = "#4D4D4D",
    colour = "white",
    stroke = 0.9
  ) +
  geom_point(
    data = metabolite_nodes,
    aes(x = x, y = y, fill = category, size = node_size),
    shape = 21,
    colour = "white",
    stroke = 0.7
  ) +
  geom_label(
    data = gene_nodes,
    aes(x = label_x, y = label_y, label = gene, hjust = label_hjust),
    size = 3.7,
    fontface = "bold",
    colour = "#222222",
    fill = alpha("white", 0.90),
    label.size = 0,
    label.padding = unit(0.08, "lines")
  ) +
  geom_text(
    data = metabolite_nodes,
    aes(
      x = label_x,
      y = label_y,
      label = metabolite,
      angle = label_angle,
      hjust = label_hjust
    ),
    size = 3.1,
    colour = "#222222"
  ) +
  scale_fill_manual(
    values = category_colors,
    name = "Metabolite class"
  ) +
  scale_colour_manual(
    values = c(category_colors, edge_colors),
    breaks = c("Positive", "Negative"),
    name = "Partial correlation"
  ) +
  scale_linewidth_continuous(
    range = c(0.45, 2.25),
    breaks = pretty_breaks(n = 3),
    name = expression("|partial "*rho*"|")
  ) +
  scale_alpha_identity() +
  scale_size_identity() +
  coord_fixed(
    xlim = c(-1.66, 1.66),
    ylim = c(-1.45, 1.45),
    clip = "off"
  ) +
  labs(
    title = "Circular gene–metabolite partial correlation network",
    subtitle = paste0(
      "26 contamination-free mice | partial Spearman correlations controlling four treatment groups | ",
      "raw P < 0.05"
    ),
    caption = paste0(
      nrow(edges), " edges: ",
      sum(edges$direction == "Positive"), " positive and ",
      sum(edges$direction == "Negative"), " negative. ",
      "PPARA is omitted because it has no raw-P-significant partial correlation; ",
      "no edge passes global BH FDR < 0.05."
    ),
    x = NULL,
    y = NULL
  ) +
  guides(
    fill = guide_legend(order = 1, override.aes = list(size = 5)),
    colour = guide_legend(
      order = 2,
      override.aes = list(linewidth = 1.7, alpha = 1)
    ),
    linewidth = guide_legend(order = 3)
  ) +
  theme_void(base_family = "Arial") +
  theme(
    plot.title = element_text(
      size = 17,
      face = "bold",
      colour = "#1A1A1A",
      hjust = 0.5,
      margin = margin(b = 5)
    ),
    plot.subtitle = element_text(
      size = 10.5,
      colour = "#555555",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    plot.caption = element_text(
      size = 8.8,
      colour = "#555555",
      hjust = 0,
      margin = margin(t = 12)
    ),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.box.just = "center",
    legend.title = element_text(size = 10.5, face = "bold"),
    legend.text = element_text(size = 9.5),
    plot.margin = margin(18, 25, 18, 25)
  )

png_file <- file.path(
  output_dir,
  "seven_genes_liver_metabolite_partial_Spearman_circular_network_rawP005_26clean.png"
)
pdf_file <- file.path(
  output_dir,
  "seven_genes_liver_metabolite_partial_Spearman_circular_network_rawP005_26clean.pdf"
)

ggsave(
  png_file,
  network_plot,
  width = 13.2,
  height = 12.2,
  units = "in",
  dpi = 320,
  bg = "white",
  limitsize = FALSE
)
ggsave(
  pdf_file,
  network_plot,
  width = 13.2,
  height = 12.2,
  units = "in",
  device = cairo_pdf,
  bg = "white",
  limitsize = FALSE
)

message("Saved circular network PNG: ", png_file)
message("Saved circular network PDF: ", pdf_file)
