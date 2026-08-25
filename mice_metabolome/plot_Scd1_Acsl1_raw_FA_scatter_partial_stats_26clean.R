#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
metabolome_dir <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
rna_dir <- normalizePath(
  file.path(metabolome_dir, "..", "mice_liver_RNA-Seq"),
  mustWork = TRUE
)
output_dir <- file.path(
  metabolome_dir,
  "results_Scd1_Acsl1_raw_FA_scatter_partial_stats_26clean"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

metabolome_file <- file.path(metabolome_dir, "Sample_data.xlsx")
expression_file <- file.path(rna_dir, "All_gene_fpkm.xlsx")
metadata_file <- file.path(rna_dir, "Metadata.xlsx")

target_genes <- c("Scd1", "Acsl1")
target_metabolites <- c(
  "Stearic acid",
  "Palmitic acid",
  "Oleic acid",
  "Linoleic acid"
)
metabolite_labels <- c(
  "Stearic acid" = "Stearic acid\nSaturated FA",
  "Palmitic acid" = "Palmitic acid\nSaturated FA",
  "Oleic acid" = "Oleic acid\nMonounsaturated FA",
  "Linoleic acid" = "Linoleic acid\nPolyunsaturated FA"
)

# WF033 and WF046 are retained, as requested previously.
excluded_samples <- c(
  "WF005", "WF007", "WF009", "WF012", "WF018", "WF020",
  "WF032", "WF034", "WF035", "WF036", "WF041", "WF042",
  "WF044", "WF047"
)

group_levels <- c("ND-Con", "ND-10-HSA", "HFD-Con", "HFD-10-HSA")
group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)

metadata <- read_excel(metadata_file, sheet = 1) %>%
  mutate(
    group = recode(
      Treatment,
      "ND" = "ND-Con",
      "ND+10-HSA" = "ND-10-HSA",
      "HFD" = "HFD-Con",
      "HFD+10-HSA" = "HFD-10-HSA"
    ),
    group = factor(group, levels = group_levels)
  ) %>%
  filter(!sample %in% excluded_samples) %>%
  arrange(group, sample)

stopifnot(nrow(metadata) == 26L)
stopifnot(all(c("WF033", "WF046") %in% metadata$sample))

mouse_number <- as.integer(sub("^WF0*", "", metadata$sample))
metabolome_prefix <- recode(
  as.character(metadata$group),
  "ND-Con" = "L_ND_Con",
  "ND-10-HSA" = "L_ND_HSA",
  "HFD-Con" = "L_HFD_Con",
  "HFD-10-HSA" = "L_HFD_HSA"
)
sample_map <- tibble(
  rna_sample = metadata$sample,
  metabolome_sample = paste0(metabolome_prefix, mouse_number),
  group = metadata$group
)

expression_raw <- read_excel(expression_file, sheet = "All_gene_fpkm")
metabolome_raw <- read_excel(metabolome_file, sheet = "Sample_data")

gene_matches <- match(
  tolower(target_genes),
  tolower(as.character(expression_raw$Symbol))
)
if (anyNA(gene_matches)) {
  stop("Missing genes: ", paste(target_genes[is.na(gene_matches)], collapse = ", "))
}

gene_expression <- as.matrix(
  expression_raw[gene_matches, sample_map$rna_sample, drop = FALSE]
)
storage.mode(gene_expression) <- "double"
rownames(gene_expression) <- target_genes

level1_metabolites <- metabolome_raw %>%
  filter(level == "level1") %>%
  mutate(compound_name_unique = make.unique(compound_name))

metabolite_matches <- match(
  target_metabolites,
  level1_metabolites$compound_name_unique
)
if (anyNA(metabolite_matches)) {
  stop(
    "Missing metabolites: ",
    paste(target_metabolites[is.na(metabolite_matches)], collapse = ", ")
  )
}

metabolite_values <- as.matrix(
  level1_metabolites[
    metabolite_matches,
    sample_map$metabolome_sample,
    drop = FALSE
  ]
)
storage.mode(metabolite_values) <- "double"
rownames(metabolite_values) <- target_metabolites

# Partial Spearman correlation controlling the four treatment groups:
# rank both variables, remove group effects, then correlate the two residuals.
partial_spearman_group <- function(x, y, group_factor) {
  residual_x <- residuals(lm(rank(x, ties.method = "average") ~ group_factor))
  residual_y <- residuals(lm(rank(y, ties.method = "average") ~ group_factor))
  rho <- cor(residual_x, residual_y)
  controlled_parameters <- nlevels(group_factor) - 1L
  degrees_of_freedom <- length(x) - controlled_parameters - 2L
  t_statistic <- rho * sqrt(degrees_of_freedom / (1 - rho^2))
  tibble(
    partial_spearman_rho = rho,
    raw_p = 2 * pt(-abs(t_statistic), df = degrees_of_freedom)
  )
}

point_rows <- list()
stat_rows <- list()
counter <- 1L

for (gene_name in target_genes) {
  for (metabolite_name in target_metabolites) {
    point_rows[[counter]] <- tibble(
      rna_sample = sample_map$rna_sample,
      metabolome_sample = sample_map$metabolome_sample,
      group = sample_map$group,
      gene = gene_name,
      metabolite = metabolite_name,
      metabolite_label = unname(metabolite_labels[metabolite_name]),
      raw_FPKM = gene_expression[gene_name, ],
      raw_metabolite_abundance = metabolite_values[metabolite_name, ],
      metabolite_abundance_billions = metabolite_values[metabolite_name, ] / 1e9
    )

    stat_rows[[counter]] <- partial_spearman_group(
      metabolite_values[metabolite_name, ],
      gene_expression[gene_name, ],
      sample_map$group
    ) %>%
      mutate(
        gene = gene_name,
        metabolite = metabolite_name,
        metabolite_label = unname(metabolite_labels[metabolite_name]),
        n = nrow(sample_map),
        .before = 1
      )

    counter <- counter + 1L
  }
}

scatter_data <- bind_rows(point_rows) %>%
  mutate(
    gene = factor(gene, levels = target_genes),
    metabolite_label = factor(
      metabolite_label,
      levels = unname(metabolite_labels[target_metabolites])
    )
  )

statistics <- bind_rows(stat_rows) %>%
  mutate(
    BH_FDR_eight_panels = p.adjust(raw_p, method = "BH"),
    gene = factor(gene, levels = target_genes),
    metabolite_label = factor(
      metabolite_label,
      levels = unname(metabolite_labels[target_metabolites])
    ),
    stat_label = paste0(
      "partial \u03c1 = ", sprintf("%.2f", partial_spearman_rho),
      "\nP = ", format.pval(raw_p, digits = 2, eps = 0.001)
    )
  )

write.csv(
  scatter_data,
  file.path(output_dir, "SCD1_ACSL1_raw_FA_scatter_source_data_26clean.csv"),
  row.names = FALSE
)
write.csv(
  statistics,
  file.path(output_dir, "SCD1_ACSL1_partial_Spearman_statistics_26clean.csv"),
  row.names = FALSE
)

p <- ggplot(
  scatter_data,
  aes(
    x = metabolite_abundance_billions,
    y = raw_FPKM
  )
) +
  geom_point(
    aes(fill = group),
    shape = 21,
    color = "white",
    size = 3.2,
    stroke = 0.6,
    alpha = 0.95
  ) +
  geom_text(
    data = statistics,
    aes(x = Inf, y = Inf, label = stat_label),
    inherit.aes = FALSE,
    hjust = 1.10,
    vjust = 1.20,
    size = 3.35,
    lineheight = 1.05,
    color = "#25292D"
  ) +
  facet_grid(
    rows = vars(gene),
    cols = vars(metabolite_label),
    scales = "free"
  ) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.07, 0.15))) +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.16))) +
  labs(
    title = "Scd1 and Acsl1 expression versus representative hepatic fatty acids",
    subtitle = paste0(
      "Original values from 26 contamination-filtered mice; ",
      "partial Spearman statistics control for the four treatment groups"
    ),
    x = expression("Raw metabolite abundance (" %*% 10^9 * ")"),
    y = "Raw gene expression (FPKM)",
    fill = "Group",
    caption = paste0(
      "Points show original measurements; metabolite abundance is displayed ",
      "in billions only to simplify the axis. P values are unadjusted."
    )
  ) +
  theme_bw(base_size = 11, base_family = "Arial") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#ECEEEF", linewidth = 0.4),
    panel.border = element_rect(color = "#30343A", linewidth = 0.65),
    strip.background = element_rect(fill = "#F3F4F5", color = "#30343A"),
    strip.text.x = element_text(size = 10.5, face = "bold", lineheight = 1.0),
    strip.text.y = element_text(size = 12, face = "bold", angle = 0),
    plot.title = element_text(size = 17, face = "bold"),
    plot.subtitle = element_text(size = 10.5, color = "#626970"),
    plot.caption = element_text(size = 8.5, color = "#626970", hjust = 0),
    axis.title = element_text(size = 11, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.box = "horizontal",
    plot.margin = margin(12, 16, 10, 12)
  ) +
  guides(
    fill = guide_legend(
      title.position = "left",
      title.hjust = 0.5,
      override.aes = list(size = 4)
    )
  )

png_file <- file.path(
  output_dir,
  "SCD1_ACSL1_raw_FA_scatter_partial_stats_26clean.png"
)
pdf_file <- file.path(
  output_dir,
  "SCD1_ACSL1_raw_FA_scatter_partial_stats_26clean.pdf"
)
tiff_file <- file.path(
  output_dir,
  "SCD1_ACSL1_raw_FA_scatter_partial_stats_26clean_600dpi.tiff"
)

ggsave(
  png_file,
  p,
  width = 13.5,
  height = 7.8,
  units = "in",
  dpi = 400,
  bg = "white"
)
ggsave(
  pdf_file,
  p,
  width = 13.5,
  height = 7.8,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)
ggsave(
  tiff_file,
  p,
  width = 13.5,
  height = 7.8,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

writeLines(
  c(
    "Raw-value scatter plots for Scd1 and Acsl1",
    "N = 26 contamination-filtered, RNA/metabolome-matched mice",
    "WF033 and WF046 retained; 14 previously flagged mice excluded",
    "Axes show raw FPKM and raw metabolite abundance (rescaled by 1e9 for display)",
    "Annotations show partial Spearman correlations controlling treatment group",
    "Raw P values are displayed"
  ),
  file.path(output_dir, "analysis_method_summary.txt")
)

message("Saved: ", png_file)
message("Saved: ", pdf_file)
message("Saved: ", tiff_file)
