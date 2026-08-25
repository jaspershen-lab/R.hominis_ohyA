#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

input_file <- "results_liver_enrichment_hfd_hsa_vs_hfd/Liver_class_enrichment_p_lt_0.05.csv"
output_dir <- "results_liver_volcano_class_pdf_updated"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

class_label_map <- c(
  "\u8102\u80aa\u9178\u53ca\u5176\u884d\u751f\u7269" = "Fatty acids and derivatives",
  "\u7518\u6cb9\u78f7\u8102\u7c7b" = "Glycerophospholipids",
  "\u7cd6\u7c7b\u53ca\u7cd6\u82f7\u7c7b" = "Saccharides and glycosides",
  "\u7c7b\u82b1\u751f\u9178\u7c7b" = "Eicosanoids",
  "\u9ec4\u916e\u7c7b" = "Flavonoids",
  "\u6c28\u57fa\u9178" = "Amino acids",
  "\u7c7b\u56fa\u9187" = "Steroids",
  "\u8089\u78b1\u7c7b" = "Carnitines",
  "\u5f02\u620a\u70ef\u9187\u8102" = "Prenol lipids",
  "\u915a\u9178" = "Phenolic acids",
  "\u5176\u4ed6" = "Other metabolites",
  "\u6838\u82f7\u7c7b" = "Nucleosides",
  "\u4e8c\u80bd\u7c7b" = "Dipeptides",
  "\u6c28\u57fa\u9178\u884d\u751f\u7269" = "Amino acid derivatives"
)

plot_df <- read.csv(input_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
  mutate(
    class_label = ifelse(category %in% names(class_label_map), unname(class_label_map[category]), category),
    neg_log10_p = -log10(pmax(p_value, 1e-300))
  ) %>%
  arrange(desc(significant_count), p_value, desc(fold_enrichment)) %>%
  mutate(
    class_label = factor(class_label, levels = rev(class_label))
  )

plot_obj <- ggplot(plot_df, aes(x = significant_count, y = class_label)) +
  geom_segment(
    aes(x = 0, xend = significant_count, yend = class_label),
    linewidth = 0.8,
    color = "#d8dde3"
  ) +
  geom_point(
    aes(size = neg_log10_p, fill = neg_log10_p),
    shape = 21,
    color = "white",
    stroke = 0.8,
    alpha = 0.95
  ) +
  scale_fill_gradient(
    low = "#9ecae1",
    high = "#c0392b",
    name = expression(-log[10]("P"))
  ) +
  scale_size_continuous(
    range = c(4, 14),
    name = expression(-log[10]("P"))
  ) +
  scale_x_continuous(
    breaks = pretty(plot_df$significant_count),
    expand = expansion(mult = c(0.02, 0.08))
  ) +
  labs(
    x = "Differential metabolite count",
    y = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 19, color = "#13212f"),
    plot.subtitle = element_text(size = 11, color = "#4b5d6b"),
    axis.title.x = element_text(face = "bold", color = "#13212f"),
    axis.text.y = element_text(color = "#24323f"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "Liver_metabolite_class_enrichment_count_pvalue.pdf"),
  plot = plot_obj,
  width = 10.5,
  height = 7.2
)

ggsave(
  filename = file.path(output_dir, "Liver_metabolite_class_enrichment_count_pvalue.png"),
  plot = plot_obj,
  width = 10.5,
  height = 7.2,
  dpi = 320
)

writeLines(
  c(
    "Liver class enrichment plot updated.",
    "X-axis: differential metabolite count.",
    "Point size and fill color: -log10(P).",
    "Input classes are based on all liver differential metabolites with nominal P < 0.05."
  ),
  con = file.path(output_dir, "Liver_metabolite_class_enrichment_count_pvalue_README.txt")
)

message("Saved count/p-value class enrichment plot to: ", normalizePath(output_dir))
