#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

output_dir <- file.path(
  "results",
  "HFD10_vs_HFD_DEG_FDR0.05_absLog2FC0.5_enrichment_PCA4groups"
)
input_file <- file.path(
  output_dir,
  "HFD10_upregulated_66_DEGs_metabolic_top10_spaced_sankey_bubble_pathways.csv"
)
output_stem <- file.path(
  output_dir,
  "HFD10_upregulated_66_DEGs_metabolic_top10_KEGG_bubble"
)
font_cache_dir <- file.path(".codex_work", "fontconfig-cache")
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = normalizePath(font_cache_dir))

pathways <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE)
if (nrow(pathways) != 10L) {
  stop(sprintf("Expected 10 pathways, but found %d.", nrow(pathways)))
}
if (any(pathways$Description %in% c(
  "Retinol metabolism",
  "Drug metabolism - other enzymes"
))) {
  stop("An explicitly excluded pathway is present.")
}

parse_ratio <- function(x) {
  pieces <- strsplit(as.character(x), "/", fixed = TRUE)
  vapply(pieces, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
}

pathways <- pathways[
  order(pathways$p.adjust, pathways$pvalue, -pathways$Count),
  ,
  drop = FALSE
]
pathways$GeneRatio_numeric <- parse_ratio(pathways$GeneRatio)
pathways$minus_log10_fdr <- -log10(
  pmax(pathways$p.adjust, .Machine$double.xmin)
)
pathways$Description_factor <- factor(
  pathways$Description,
  levels = rev(pathways$Description)
)

bubble_plot <- ggplot(
  pathways,
  aes(
    x = GeneRatio_numeric,
    y = Description_factor,
    size = Count,
    color = minus_log10_fdr
  )
) +
  geom_point(alpha = 0.95) +
  scale_size_continuous(
    range = c(4.5, 10.5),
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
    expand = expansion(mult = c(0.08, 0.12))
  ) +
  labs(
    title = "KEGG enrichment of genes upregulated in HFD-10-HSA",
    subtitle = "Top 10 metabolism-related pathways",
    x = "Gene ratio",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 15, color = "#202020"),
    plot.subtitle = element_text(size = 11, color = "#555555"),
    axis.title.x = element_text(face = "bold"),
    axis.text.x = element_text(color = "#202020"),
    axis.text.y = element_text(color = "#202020", size = 10),
    legend.title = element_text(face = "bold"),
    plot.margin = margin(10, 15, 10, 10)
  ) +
  guides(
    color = guide_colorbar(order = 1, barheight = unit(32, "mm")),
    size = guide_legend(order = 2)
  )

ggsave(
  paste0(output_stem, ".png"),
  bubble_plot,
  width = 9.5,
  height = 7.2,
  dpi = 320,
  bg = "white"
)
ggsave(
  paste0(output_stem, ".pdf"),
  bubble_plot,
  width = 9.5,
  height = 7.2,
  device = cairo_pdf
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
  paste0(output_stem, "_data.csv"),
  row.names = FALSE,
  quote = TRUE
)

message("Saved the top-10 metabolism-related KEGG bubble plot.")
