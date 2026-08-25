#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# Correlation heatmaps for seven lipid-metabolism genes versus the 41 selected
# liver differential metabolites, using all 26 contamination-free,
# RNA/metabolome-matched mice.

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
metabolome_directory <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
rna_directory <- normalizePath(
  file.path(metabolome_directory, "..", "mice_liver_RNA-Seq"),
  mustWork = TRUE
)

metabolome_file <- file.path(metabolome_directory, "Sample_data.xlsx")
expression_file <- file.path(rna_directory, "All_gene_fpkm.xlsx")
metadata_file <- file.path(rna_directory, "Metadata.xlsx")
metabolite_selection_file <- file.path(
  metabolome_directory,
  "results_liver_sig_lipid_heatmaps",
  "liver_selected_significant_lipid_metabolites.csv"
)
output_directory <- file.path(
  metabolome_directory,
  "results_seven_genes_liver_metabolite_correlation_26clean"
)
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

target_genes <- c(
  "Scd1", "Cyp4a14", "Cyp3a11", "Hmgcs2",
  "Acox1", "Acsl1", "Ppara"
)
excluded_samples <- c(
  "WF005", "WF007", "WF009", "WF012", "WF018", "WF020",
  "WF032", "WF034", "WF035", "WF036", "WF041", "WF042",
  "WF044", "WF047"
)

category_levels <- c(
  "Fatty acids / derivatives",
  "Acylcarnitines",
  "Phosphatidylcholines"
)
category_colors <- c(
  "Fatty acids / derivatives" = "#F28E2B",
  "Acylcarnitines" = "#4E79A7",
  "Phosphatidylcholines" = "#59A14F"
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
    group = factor(
      group,
      levels = c(
        "ND-Con", "ND-10-HSA", "HFD-Con", "HFD-10-HSA"
      )
    )
  ) %>%
  filter(!sample %in% excluded_samples) %>%
  arrange(group, sample)

if (nrow(metadata) != 26L) {
  stop(
    "Expected 26 contamination-free mice, but found ",
    nrow(metadata),
    "."
  )
}
if (!all(c("WF033", "WF046") %in% metadata$sample)) {
  stop("WF033 and WF046 must be retained.")
}

mouse_number <- as.integer(sub("^WF0*", "", metadata$sample))
metabolome_prefix <- recode(
  as.character(metadata$group),
  "ND-Con" = "L_ND_Con",
  "ND-10-HSA" = "L_ND_HSA",
  "HFD-Con" = "L_HFD_Con",
  "HFD-10-HSA" = "L_HFD_HSA"
)
sample_map <- data.frame(
  rna_sample = metadata$sample,
  metabolome_sample = paste0(metabolome_prefix, mouse_number),
  group = metadata$group,
  stringsAsFactors = FALSE
)

message("Reading transcriptome data...")
expression_raw <- read_excel(
  expression_file,
  sheet = "All_gene_fpkm"
)
message("Reading metabolome data...")
metabolome_raw <- read_excel(
  metabolome_file,
  sheet = "Sample_data"
)

missing_rna_samples <- setdiff(
  sample_map$rna_sample,
  colnames(expression_raw)
)
missing_metabolome_samples <- setdiff(
  sample_map$metabolome_sample,
  colnames(metabolome_raw)
)
if (length(missing_rna_samples) > 0L ||
    length(missing_metabolome_samples) > 0L) {
  stop(
    "Sample matching failed. Missing RNA samples: ",
    paste(missing_rna_samples, collapse = ", "),
    "; missing metabolome samples: ",
    paste(missing_metabolome_samples, collapse = ", ")
  )
}

gene_matches <- match(
  tolower(target_genes),
  tolower(as.character(expression_raw$Symbol))
)
if (anyNA(gene_matches)) {
  stop(
    "Genes missing from the RNA matrix: ",
    paste(target_genes[is.na(gene_matches)], collapse = ", ")
  )
}

gene_expression <- as.matrix(
  expression_raw[
    gene_matches,
    sample_map$rna_sample,
    drop = FALSE
  ]
)
storage.mode(gene_expression) <- "double"
rownames(gene_expression) <- target_genes
gene_expression_log <- log2(gene_expression + 1)

metabolite_selection <- read.csv(
  metabolite_selection_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  select(compound_name, category) %>%
  mutate(
    category = factor(category, levels = category_levels)
  )

if (nrow(metabolite_selection) != 41L ||
    anyNA(metabolite_selection$category)) {
  stop("The selected metabolite panel must contain the expected 41 metabolites.")
}

level1_metabolites <- metabolome_raw %>%
  filter(level == "level1") %>%
  mutate(compound_name_unique = make.unique(compound_name))

metabolite_matches <- match(
  metabolite_selection$compound_name,
  level1_metabolites$compound_name_unique
)
if (anyNA(metabolite_matches)) {
  stop(
    "Selected metabolites missing from metabolome data: ",
    paste(
      metabolite_selection$compound_name[is.na(metabolite_matches)],
      collapse = ", "
    )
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
rownames(metabolite_values) <- metabolite_selection$compound_name
metabolite_values_log <- log2(metabolite_values + 1)

if (any(!is.finite(gene_expression_log)) ||
    any(!is.finite(metabolite_values_log))) {
  stop("Non-finite values were detected after log2(x + 1) transformation.")
}

partial_spearman_group <- function(x, y, group_factor) {
  rank_x <- rank(x, ties.method = "average")
  rank_y <- rank(y, ties.method = "average")
  residual_x <- residuals(lm(rank_x ~ group_factor))
  residual_y <- residuals(lm(rank_y ~ group_factor))
  rho <- cor(residual_x, residual_y)

  controlled_parameters <- nlevels(group_factor) - 1L
  degrees_of_freedom <- length(x) - controlled_parameters - 2L
  if (!is.finite(rho)) {
    return(c(rho = NA_real_, p = NA_real_))
  }
  if (abs(rho) >= 1) {
    return(c(rho = rho, p = 0))
  }
  t_statistic <- rho * sqrt(
    degrees_of_freedom / (1 - rho^2)
  )
  c(
    rho = rho,
    p = 2 * pt(-abs(t_statistic), df = degrees_of_freedom)
  )
}

correlation_rows <- vector(
  "list",
  length(target_genes) * nrow(metabolite_values_log)
)
row_counter <- 1L

for (metabolite_index in seq_len(nrow(metabolite_values_log))) {
  metabolite_name <- rownames(metabolite_values_log)[metabolite_index]
  metabolite_vector <- metabolite_values_log[metabolite_index, ]

  for (gene_name in target_genes) {
    gene_vector <- gene_expression_log[gene_name, ]
    pooled_test <- suppressWarnings(
      cor.test(
        gene_vector,
        metabolite_vector,
        method = "spearman",
        exact = FALSE
      )
    )
    adjusted_test <- partial_spearman_group(
      gene_vector,
      metabolite_vector,
      sample_map$group
    )

    correlation_rows[[row_counter]] <- data.frame(
      gene = gene_name,
      metabolite = metabolite_name,
      category = as.character(
        metabolite_selection$category[metabolite_index]
      ),
      n = nrow(sample_map),
      spearman_rho = unname(pooled_test$estimate),
      raw_p = pooled_test$p.value,
      partial_spearman_rho_group_adjusted = adjusted_test[["rho"]],
      partial_spearman_raw_p_group_adjusted = adjusted_test[["p"]],
      stringsAsFactors = FALSE
    )
    row_counter <- row_counter + 1L
  }
}

correlation_table <- bind_rows(correlation_rows) %>%
  mutate(
    spearman_FDR_BH_global_287_pairs = p.adjust(
      raw_p,
      method = "BH"
    ),
    partial_spearman_FDR_BH_global_287_pairs = p.adjust(
      partial_spearman_raw_p_group_adjusted,
      method = "BH"
    )
  )

write.csv(
  correlation_table,
  file.path(
    output_directory,
    "seven_genes_liver41_metabolite_correlations_26clean.csv"
  ),
  row.names = FALSE
)
write.csv(
  sample_map,
  file.path(
    output_directory,
    "matched_26_clean_mice.csv"
  ),
  row.names = FALSE
)

make_matrix <- function(value_column) {
  output_matrix <- matrix(
    NA_real_,
    nrow = nrow(metabolite_selection),
    ncol = length(target_genes),
    dimnames = list(
      metabolite_selection$compound_name,
      target_genes
    )
  )
  for (row_index in seq_len(nrow(correlation_table))) {
    output_matrix[
      correlation_table$metabolite[row_index],
      correlation_table$gene[row_index]
    ] <- correlation_table[[value_column]][row_index]
  }
  output_matrix
}

rho_matrix <- make_matrix("spearman_rho")
raw_p_matrix <- make_matrix("raw_p")
fdr_matrix <- make_matrix(
  "spearman_FDR_BH_global_287_pairs"
)
partial_rho_matrix <- make_matrix(
  "partial_spearman_rho_group_adjusted"
)
partial_p_matrix <- make_matrix(
  "partial_spearman_raw_p_group_adjusted"
)
partial_fdr_matrix <- make_matrix(
  "partial_spearman_FDR_BH_global_287_pairs"
)

write.csv(
  rho_matrix,
  file.path(output_directory, "Spearman_rho_matrix_26clean.csv")
)
write.csv(
  raw_p_matrix,
  file.path(output_directory, "Spearman_raw_p_matrix_26clean.csv")
)
write.csv(
  fdr_matrix,
  file.path(output_directory, "Spearman_global_BH_FDR_matrix_26clean.csv")
)
write.csv(
  partial_rho_matrix,
  file.path(
    output_directory,
    "partial_Spearman_group_adjusted_rho_matrix_26clean.csv"
  )
)

significance_symbol <- function(p_value) {
  if (is.na(p_value)) {
    return("")
  }
  if (p_value < 0.001) {
    return("***")
  }
  if (p_value < 0.01) {
    return("**")
  }
  if (p_value < 0.05) {
    return("*")
  }
  ""
}

make_category_annotation <- function() {
  rowAnnotation(
    Category = metabolite_selection$category,
    col = list(Category = category_colors),
    show_annotation_name = FALSE,
    width = unit(4, "mm")
  )
}

correlation_colors <- colorRamp2(
  c(-1, 0, 1),
  c("#2166AC", "#F7F7F7", "#B2182B")
)

make_heatmap <- function(
    value_matrix,
    p_matrix,
    adjusted_p_matrix,
    title,
    legend_title) {
  Heatmap(
    value_matrix,
    name = legend_title,
    col = correlation_colors,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = metabolite_selection$category,
    row_gap = unit(2.5, "mm"),
    column_title = title,
    column_title_gp = gpar(fontsize = 15, fontface = "bold"),
    row_names_side = "right",
    row_names_gp = gpar(fontsize = 9.4),
    column_names_gp = gpar(fontsize = 11, fontface = "bold"),
    column_names_rot = 35,
    width = unit(88, "mm"),
    height = unit(250, "mm"),
    rect_gp = gpar(col = "white", lwd = 0.6),
    heatmap_legend_param = list(
      title = legend_title,
      at = c(-1, -0.5, 0, 0.5, 1),
      legend_height = unit(45, "mm")
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!is.na(adjusted_p_matrix[i, j]) &&
          adjusted_p_matrix[i, j] < 0.05) {
        grid.rect(
          x = x,
          y = y,
          width = width,
          height = height,
          gp = gpar(fill = NA, col = "black", lwd = 1.7)
        )
      }
      label <- paste0(
        sprintf("%.2f", value_matrix[i, j]),
        significance_symbol(p_matrix[i, j])
      )
      label_color <- ifelse(
        abs(value_matrix[i, j]) >= 0.58,
        "white",
        "#222222"
      )
      grid.text(
        label,
        x = x,
        y = y,
        gp = gpar(
          fontsize = 7.7,
          fontface = ifelse(
            p_matrix[i, j] < 0.05,
            "bold",
            "plain"
          ),
          col = label_color
        )
      )
    }
  )
}

pooled_heatmap <- make_category_annotation() +
  make_heatmap(
    rho_matrix,
    raw_p_matrix,
    fdr_matrix,
    paste0(
      "Seven genes vs liver differential metabolites\n",
      "Spearman correlation across 26 contamination-free mice"
    ),
    "Spearman rho"
  )

partial_heatmap <- make_category_annotation() +
  make_heatmap(
    partial_rho_matrix,
    partial_p_matrix,
    partial_fdr_matrix,
    paste0(
      "Seven genes vs liver differential metabolites\n",
      "Partial Spearman correlation controlling four treatment groups"
    ),
    "Partial rho"
  )

draw_heatmap <- function(heatmap_object, png_file, pdf_file) {
  png(
    png_file,
    width = 3000,
    height = 4000,
    res = 300,
    bg = "white"
  )
  draw(
    heatmap_object,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    padding = unit(c(7, 7, 10, 7), "mm")
  )
  grid.text(
    "* raw P < 0.05; ** raw P < 0.01; *** raw P < 0.001; black border: global BH FDR < 0.05",
    x = unit(0.02, "npc"),
    y = unit(0.008, "npc"),
    just = c("left", "bottom"),
    gp = gpar(fontsize = 9, col = "#444444")
  )
  dev.off()

  pdf(
    pdf_file,
    width = 10,
    height = 13.33,
    useDingbats = FALSE
  )
  draw(
    heatmap_object,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    padding = unit(c(7, 7, 10, 7), "mm")
  )
  grid.text(
    "* raw P < 0.05; ** raw P < 0.01; *** raw P < 0.001; black border: global BH FDR < 0.05",
    x = unit(0.02, "npc"),
    y = unit(0.008, "npc"),
    just = c("left", "bottom"),
    gp = gpar(fontsize = 9, col = "#444444")
  )
  dev.off()
}

draw_heatmap(
  pooled_heatmap,
  file.path(
    output_directory,
    "seven_genes_liver41_metabolite_Spearman_heatmap_26clean.png"
  ),
  file.path(
    output_directory,
    "seven_genes_liver41_metabolite_Spearman_heatmap_26clean.pdf"
  )
)

draw_heatmap(
  partial_heatmap,
  file.path(
    output_directory,
    "seven_genes_liver41_metabolite_partial_Spearman_heatmap_26clean.png"
  ),
  file.path(
    output_directory,
    "seven_genes_liver41_metabolite_partial_Spearman_heatmap_26clean.pdf"
  )
)

summary_lines <- c(
  "Seven genes × 41 selected liver differential metabolites.",
  "Samples: 26 contamination-free, RNA/metabolome-matched mice.",
  paste0(
    "Group counts: ",
    paste(
      names(table(sample_map$group)),
      as.integer(table(sample_map$group)),
      sep = "=",
      collapse = "; "
    )
  ),
  paste0(
    "Pooled Spearman raw P < 0.05: ",
    sum(correlation_table$raw_p < 0.05, na.rm = TRUE),
    " / ",
    nrow(correlation_table)
  ),
  paste0(
    "Pooled Spearman global BH FDR < 0.05: ",
    sum(
      correlation_table$spearman_FDR_BH_global_287_pairs < 0.05,
      na.rm = TRUE
    ),
    " / ",
    nrow(correlation_table)
  ),
  paste0(
    "Group-adjusted partial Spearman raw P < 0.05: ",
    sum(
      correlation_table$partial_spearman_raw_p_group_adjusted < 0.05,
      na.rm = TRUE
    ),
    " / ",
    nrow(correlation_table)
  ),
  paste0(
    "Group-adjusted partial Spearman global BH FDR < 0.05: ",
    sum(
      correlation_table$partial_spearman_FDR_BH_global_287_pairs < 0.05,
      na.rm = TRUE
    ),
    " / ",
    nrow(correlation_table)
  )
)
writeLines(
  summary_lines,
  file.path(output_directory, "analysis_summary.txt")
)
message(paste(summary_lines, collapse = "\n"))
