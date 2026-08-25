#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(RColorBrewer)
})

output_dir <- file.path(
  "results",
  "HFD10_vs_HFD_DEG_FDR0.05_absLog2FC0.5_enrichment_PCA4groups"
)
deg_file <- file.path(
  output_dir,
  "HFD10_vs_HFD_DEGs_FDR0.05_absLog2FC0.5.csv"
)
kegg_file <- file.path(output_dir, "KEGG_enrichment_all_gene_sets.csv")
output_stem <- file.path(
  output_dir,
  "HFD10_upregulated_66_DEGs_metabolic_top10_spaced_sankey_bubble"
)
font_cache_dir <- file.path(".codex_work", "fontconfig-cache")
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = normalizePath(font_cache_dir))

deg <- read.csv(deg_file, check.names = FALSE, stringsAsFactors = FALSE)
kegg <- read.csv(kegg_file, check.names = FALSE, stringsAsFactors = FALSE)

up_deg <- deg[
  !is.na(deg$logFC) &
    deg$logFC > 0 &
    deg$adj.P.Val < 0.05 &
    abs(deg$logFC) >= 0.5,
  ,
  drop = FALSE
]
if (nrow(up_deg) != 66L) {
  stop(sprintf("Expected 66 upregulated genes, but found %d.", nrow(up_deg)))
}

metabolic_pathway_ids <- c(
  "ko00830", "ko00591", "ko00071", "ko00983", "ko03320",
  "ko00140", "ko00590", "ko00980", "ko01040", "ko00982",
  "ko00480", "ko01212", "ko00062", "ko04976", "ko00380"
)
excluded_pathway_names <- c(
  "Retinol metabolism",
  "Drug metabolism - other enzymes"
)

pathways <- kegg[
  kegg$gene_set == "Up_in_HFD10" &
    !is.na(kegg$p.adjust) &
    kegg$p.adjust < 0.05 &
    kegg$ID %in% metabolic_pathway_ids &
    !kegg$Description %in% excluded_pathway_names,
  ,
  drop = FALSE
]
pathways <- head(
  pathways[order(pathways$p.adjust, pathways$pvalue, -pathways$Count), ],
  10L
)
if (nrow(pathways) != 10L) {
  stop(sprintf("Expected 10 pathways after filtering, but found %d.", nrow(pathways)))
}
if (any(pathways$Description %in% excluded_pathway_names)) {
  stop("An explicitly excluded pathway remains in the plot data.")
}

parse_ratio <- function(x) {
  pieces <- strsplit(as.character(x), "/", fixed = TRUE)
  vapply(pieces, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
}

pathways$GeneRatio_numeric <- parse_ratio(pathways$GeneRatio)
pathways$minus_log10_fdr <- -log10(
  pmax(pathways$p.adjust, .Machine$double.xmin)
)
pathways$pathway_rank <- seq_len(nrow(pathways))
pathways$pathway_y <- seq(0.92, 0.08, length.out = nrow(pathways))

edge_list <- lapply(seq_len(nrow(pathways)), function(i) {
  data.frame(
    pathway_id = pathways$ID[i],
    pathway = pathways$Description[i],
    pathway_rank = pathways$pathway_rank[i],
    pathway_y = pathways$pathway_y[i],
    gene_id = trimws(unlist(strsplit(
      pathways$geneID[i],
      "/",
      fixed = TRUE
    ))),
    stringsAsFactors = FALSE
  )
})
edges <- unique(do.call(rbind, edge_list))
edges <- merge(
  edges,
  up_deg[, c("gene_id", "symbol", "logFC", "adj.P.Val"), drop = FALSE],
  by = "gene_id",
  all.x = TRUE,
  sort = FALSE
)
if (any(is.na(edges$logFC))) {
  stop("At least one pathway-linked gene was not found among the 66 upregulated genes.")
}

edges$gene_label <- ifelse(
  is.na(edges$symbol) | trimws(edges$symbol) == "",
  sub("^gene-", "", edges$gene_id),
  edges$symbol
)
symbol_gene_counts <- aggregate(
  gene_id ~ gene_label,
  data = unique(edges[, c("gene_label", "gene_id")]),
  FUN = function(x) length(unique(x))
)
duplicated_symbols <- symbol_gene_counts$gene_label[
  symbol_gene_counts$gene_id > 1L
]
if (length(duplicated_symbols) > 0L) {
  duplicate_rows <- edges$gene_label %in% duplicated_symbols
  edges$gene_label[duplicate_rows] <- paste0(
    edges$gene_label[duplicate_rows],
    " (",
    sub("^gene-ENSMUSG", "", edges$gene_id[duplicate_rows]),
    ")"
  )
}

gene_order <- aggregate(
  pathway_rank ~ gene_label,
  data = edges,
  FUN = mean
)
gene_degree <- aggregate(
  pathway_rank ~ gene_label,
  data = edges,
  FUN = length
)
colnames(gene_degree)[2] <- "pathway_degree"
gene_order <- merge(gene_order, gene_degree, by = "gene_label")
gene_order <- gene_order[
  order(
    gene_order$pathway_rank,
    -gene_order$pathway_degree,
    gene_order$gene_label
  ),
  ,
  drop = FALSE
]
gene_order$gene_y <- seq(0.97, 0.03, length.out = nrow(gene_order))

edges$gene_y <- gene_order$gene_y[
  match(edges$gene_label, gene_order$gene_label)
]

pathway_colors <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(nrow(pathways)),
  pathways$Description
)
gene_colors <- setNames(
  colorRampPalette(brewer.pal(9, "Set1"))(nrow(gene_order)),
  gene_order$gene_label
)
node_colors <- c(gene_colors, pathway_colors)

gene_spacing <- if (nrow(gene_order) > 1L) {
  abs(diff(gene_order$gene_y[1:2]))
} else {
  0.05
}
gene_bar_height <- min(0.018, gene_spacing * 0.58)
pathway_spacing <- abs(diff(pathways$pathway_y[1:2]))
pathway_bar_height <- pathway_spacing * 0.62

gene_nodes <- transform(
  gene_order,
  xmin = 0.035,
  xmax = 0.060,
  ymin = gene_y - gene_bar_height / 2,
  ymax = gene_y + gene_bar_height / 2
)
pathway_nodes <- transform(
  pathways,
  xmin = 0.940,
  xmax = 0.975,
  ymin = pathway_y - pathway_bar_height / 2,
  ymax = pathway_y + pathway_bar_height / 2
)

sankey_plot <- ggplot() +
  geom_curve(
    data = edges,
    aes(
      x = 0.060,
      y = gene_y,
      xend = 0.940,
      yend = pathway_y
    ),
    curvature = 0.32,
    angle = 90,
    ncp = 12,
    linewidth = 0.48,
    color = "#B5B5B5",
    alpha = 0.62,
    lineend = "round"
  ) +
  geom_rect(
    data = gene_nodes,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = gene_label
    ),
    color = NA
  ) +
  geom_rect(
    data = pathway_nodes,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax,
      fill = Description
    ),
    color = NA
  ) +
  geom_text(
    data = gene_nodes,
    aes(x = 0.027, y = gene_y, label = gene_label),
    hjust = 1,
    size = 2.75,
    color = "#202020"
  ) +
  geom_text(
    data = pathway_nodes,
    aes(x = 0.928, y = pathway_y, label = Description),
    hjust = 1,
    size = 2.75,
    color = "#202020"
  ) +
  scale_fill_manual(values = node_colors, guide = "none") +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  labs(x = "Gene–pathway relationship", y = NULL) +
  theme_void(base_size = 10) +
  theme(
    axis.title.x = element_text(
      face = "bold",
      size = 11,
      color = "#202020",
      margin = margin(t = 8)
    ),
    plot.margin = margin(t = 5, r = 0, b = 5, l = 68)
  )

bubble_plot <- ggplot(
  pathways,
  aes(
    x = GeneRatio_numeric,
    y = pathway_y,
    size = Count,
    color = minus_log10_fdr
  )
) +
  geom_point(alpha = 0.95) +
  scale_size_continuous(
    range = c(3.2, 8.2),
    breaks = pretty_breaks(n = 4),
    name = "Gene count"
  ) +
  scale_color_gradient(
    low = "#FFD166",
    high = "#B63603",
    name = "-log10(FDR)"
  ) +
  scale_x_continuous(
    labels = label_number(accuracy = 0.01),
    expand = expansion(mult = c(0.10, 0.12))
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0)),
    breaks = NULL
  ) +
  labs(x = "Gene ratio", y = NULL) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "#303030", linewidth = 0.6),
    axis.title.x = element_text(face = "bold", size = 11),
    axis.text.x = element_text(color = "#202020"),
    axis.ticks.y = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 0)
  ) +
  guides(
    color = guide_colorbar(order = 1, barheight = unit(28, "mm")),
    size = guide_legend(order = 2)
  )

combined_plot <- sankey_plot + bubble_plot +
  plot_layout(widths = c(2.35, 1.0)) +
  plot_annotation(
    title = "Top 10 metabolism-related KEGG pathways",
    subtitle = "66 genes upregulated in HFD-10-HSA; Retinol metabolism and Drug metabolism - other enzymes excluded",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, color = "#202020"),
      plot.subtitle = element_text(size = 10.5, color = "#555555"),
      plot.margin = margin(9, 9, 7, 9)
    )
  )

write.csv(
  pathways[
    ,
    c(
      "ID", "Description", "GeneRatio", "BgRatio", "RichFactor",
      "FoldEnrichment", "zScore", "pvalue", "p.adjust", "qvalue",
      "geneID", "Count", "gene_set"
    ),
    drop = FALSE
  ],
  paste0(output_stem, "_pathways.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  edges[
    ,
    c(
      "gene_id", "symbol", "logFC", "adj.P.Val",
      "pathway_id", "pathway", "pathway_rank"
    ),
    drop = FALSE
  ],
  paste0(output_stem, "_gene_pathway_edges.csv"),
  row.names = FALSE,
  quote = TRUE
)

ggsave(
  paste0(output_stem, ".png"),
  combined_plot,
  width = 14.2,
  height = 10.8,
  dpi = 320,
  bg = "white"
)
ggsave(
  paste0(output_stem, ".pdf"),
  combined_plot,
  width = 14.2,
  height = 10.8,
  device = cairo_pdf
)

writeLines(
  c(
    "Input: 66 genes upregulated in HFD-10-HSA vs HFD",
    "DEG threshold: FDR < 0.05 and |log2FC| >= 0.5; log2FC > 0",
    "Enrichment threshold: KEGG enrichment FDR < 0.05",
    "Pathway scope: metabolism-related pathways",
    "Excluded before ranking: Retinol metabolism; Drug metabolism - other enzymes",
    "Ranking: ascending enrichment FDR, then raw P value, then descending Count",
    sprintf("Pathways shown: %d", nrow(pathways)),
    sprintf("Unique linked genes: %d", length(unique(edges$gene_id))),
    sprintf("Gene-pathway links: %d", nrow(edges)),
    "Node bars: separated and category-colored",
    "Edges: uniform grey",
    "Bubble x-axis: GeneRatio",
    "Bubble size: Count",
    "Bubble color: -log10(FDR)"
  ),
  paste0(output_stem, "_summary.txt")
)

message(sprintf(
  "Saved top-10 plot with %d linked genes and %d grey links.",
  length(unique(edges$gene_id)),
  nrow(edges)
))
