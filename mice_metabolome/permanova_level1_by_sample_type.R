#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(vegan)
})

input_file <- "Sample_data.xlsx"
sheet_name <- "Sample_data"
output_dir <- "results_level1_permanova"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
variance_filter_quantile <- 0.10

sample_type_labels <- c(
  L = "Liver",
  P = "Plasma",
  S = "Feces"
)

sample_type_order <- c("L", "P", "S")
term_order <- c("diet", "drug", "diet:drug")
term_colors <- c(
  diet = "#2C7FB8",
  drug = "#41AE76",
  "diet:drug" = "#DD3497"
)

parse_sample_name <- function(sample_name) {
  if (grepl("^QC", sample_name)) {
    return(data.frame(
      sample = sample_name,
      sample_type = "QC",
      diet = NA_character_,
      drug = NA_character_,
      mouse_id = NA_character_,
      replicate = NA_character_,
      group = "QC",
      stringsAsFactors = FALSE
    ))
  }

  matched <- regexec(
    "^(L|P|S)_([^_]+)_([A-Za-z]+)([0-9]+)(?:_([0-9]+))?$",
    sample_name
  )
  parts <- regmatches(sample_name, matched)[[1]]

  if (length(parts) == 0) {
    stop(sprintf("Unable to parse sample name: %s", sample_name))
  }

  data.frame(
    sample = sample_name,
    sample_type = parts[2],
    diet = parts[3],
    drug = parts[4],
    mouse_id = parts[5],
    replicate = if (length(parts) >= 6) parts[6] else NA_character_,
    group = paste(parts[3], parts[4], sep = "_"),
    stringsAsFactors = FALSE
  )
}

filter_low_variation_metabolites <- function(feature_table, sample_columns, quantile_cutoff = 0.10) {
  intensity_matrix <- as.matrix(feature_table[, sample_columns, drop = FALSE])
  storage.mode(intensity_matrix) <- "numeric"
  log_matrix <- log2(intensity_matrix + 1)
  global_sd <- apply(log_matrix, 1, sd, na.rm = TRUE)
  cutoff_value <- unname(stats::quantile(global_sd, probs = quantile_cutoff, na.rm = TRUE))
  keep_idx <- global_sd > cutoff_value

  list(
    filtered_table = feature_table[keep_idx, , drop = FALSE],
    removed_table = feature_table[!keep_idx, , drop = FALSE],
    stats = data.frame(
      compound_name = feature_table$compound_name,
      global_sd = global_sd,
      kept = keep_idx
    ),
    cutoff_value = cutoff_value
  )
}

prepare_sample_matrix <- function(feature_table, sample_info, sample_type_code, aggregate_feces = FALSE) {
  current_info <- sample_info %>%
    filter(sample_type == sample_type_code)

  current_matrix <- as.matrix(feature_table[, current_info$sample, drop = FALSE])
  rownames(current_matrix) <- make.unique(feature_table$compound_name)
  storage.mode(current_matrix) <- "numeric"

  if (sample_type_code == "S" && aggregate_feces) {
    feces_keys <- paste(current_info$diet, current_info$drug, current_info$mouse_id, sep = "_")
    unique_keys <- unique(feces_keys)

    aggregated_matrix <- sapply(unique_keys, function(key) {
      rowMeans(current_matrix[, feces_keys == key, drop = FALSE])
    })
    colnames(aggregated_matrix) <- unique_keys

    current_info <- current_info %>%
      mutate(sample = paste(diet, drug, mouse_id, sep = "_")) %>%
      group_by(sample, sample_type, diet, drug, mouse_id, group) %>%
      summarise(replicate_count = dplyr::n(), .groups = "drop")

    current_matrix <- aggregated_matrix
  } else {
    current_info <- current_info %>%
      mutate(replicate_count = 1L)
  }

  log_matrix <- log2(current_matrix + 1)
  sample_by_feature <- t(log_matrix)
  feature_sd <- apply(sample_by_feature, 2, sd)
  keep_features <- feature_sd > 0 & !is.na(feature_sd)
  sample_by_feature <- sample_by_feature[, keep_features, drop = FALSE]
  sample_by_feature <- scale(sample_by_feature, center = TRUE, scale = TRUE)

  list(
    metadata = current_info,
    matrix = sample_by_feature,
    feature_count = ncol(sample_by_feature)
  )
}

run_permanova <- function(sample_matrix, metadata, sample_type_code, permutations = 9999) {
  dist_matrix <- dist(sample_matrix, method = "euclidean")
  sample_type_name <- unname(sample_type_labels[sample_type_code])
  metadata <- metadata %>%
    mutate(
      diet = factor(diet, levels = c("ND", "HFD")),
      drug = factor(drug, levels = c("Con", "HSA")),
      group = factor(group, levels = c("ND_Con", "ND_HSA", "HFD_Con", "HFD_HSA"))
    )

  set.seed(20260701)
  fit_margin <- adonis2(
    dist_matrix ~ diet * drug,
    data = metadata,
    permutations = permutations,
    by = "terms"
  )

  set.seed(20260701)
  fit_overall <- adonis2(
    dist_matrix ~ diet * drug,
    data = metadata,
    permutations = permutations
  )

  fit_df <- as.data.frame(fit_margin)
  fit_df$term <- rownames(fit_df)
  rownames(fit_df) <- NULL

  fit_df <- fit_df %>%
    filter(term %in% term_order) %>%
    transmute(
      sample_type_code = sample_type_code,
      sample_type = sample_type_name,
      term = factor(term, levels = term_order),
      df = Df,
      sumsq = SumOfSqs,
      r2 = R2,
      f_value = F,
      p_value = `Pr(>F)`
    )

  dispersion <- betadisper(dist_matrix, metadata$group)
  set.seed(20260701)
  dispersion_test <- permutest(dispersion, permutations = permutations)

    list(
    effects = fit_df,
    overall = as.data.frame(fit_overall),
    dispersion = data.frame(
      sample_type = sample_type_name,
      grouping = "diet_drug_group",
      f_value = unname(dispersion_test$tab[1, "F"]),
      p_value = unname(dispersion_test$tab[1, "Pr(>F)"])
    )
  )
}

make_effect_plot <- function(effect_df) {
  effect_df <- effect_df %>%
    mutate(
      term_label = recode(as.character(term),
        diet = "Diet",
        drug = "Drug",
        "diet:drug" = "Diet x Drug"
      ),
      p_label = ifelse(
        is.na(p_value),
        "NA",
        ifelse(p_value < 0.001, "P < 0.001", paste0("P = ", formatC(p_value, digits = 3, format = "f")))
      )
    )

  ggplot(effect_df, aes(x = sample_type, y = r2, fill = term)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.68) +
    geom_text(
      aes(label = p_label),
      position = position_dodge(width = 0.75),
      vjust = -0.35,
      size = 3.2
    ) +
    scale_fill_manual(
      values = term_colors,
      labels = c(diet = "Diet", drug = "Drug", "diet:drug" = "Diet x Drug"),
      drop = FALSE
    ) +
    scale_y_continuous(
      limits = c(0, max(effect_df$r2, na.rm = TRUE) * 1.2),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      title = "PERMANOVA effect size on level1 metabolome",
      subtitle = "R2 shows the proportion of multivariate variance explained by each term",
      x = NULL,
      y = expression(R^2),
      fill = "Effect"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10),
      axis.title = element_text(face = "bold"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.title = element_text(face = "bold")
    )
}

raw_data <- read_excel(input_file, sheet = sheet_name)

sample_columns <- grep("^(L|P|S)_|^QC", names(raw_data), value = TRUE)
sample_metadata <- bind_rows(lapply(sample_columns, parse_sample_name)) %>%
  filter(sample_type != "QC")

level1_data <- raw_data %>%
  filter(level == "level1")

biological_sample_columns <- grep("^(L|P|S)_", names(level1_data), value = TRUE)
variance_filter <- filter_low_variation_metabolites(
  feature_table = level1_data,
  sample_columns = biological_sample_columns,
  quantile_cutoff = variance_filter_quantile
)
level1_data <- variance_filter$filtered_table

results <- lapply(sample_type_order, function(type_code) {
  sample_type_name <- unname(sample_type_labels[type_code])
  prepared <- prepare_sample_matrix(
    feature_table = level1_data,
    sample_info = sample_metadata,
    sample_type_code = type_code,
    aggregate_feces = identical(type_code, "S")
  )

  analysis <- run_permanova(
    sample_matrix = prepared$matrix,
    metadata = prepared$metadata,
    sample_type_code = type_code,
    permutations = 9999
  )

  analysis$effects$feature_count <- prepared$feature_count
  analysis$effects$sample_count <- nrow(prepared$metadata)
  analysis$effects$feces_aggregated <- identical(type_code, "S")

  overall_df <- analysis$overall
  overall_df$term <- rownames(overall_df)
  rownames(overall_df) <- NULL
  overall_df <- overall_df %>%
    mutate(
      sample_type = sample_type_name,
      feature_count = prepared$feature_count,
      sample_count = nrow(prepared$metadata),
      feces_aggregated = identical(type_code, "S")
    )

  list(
    effects = analysis$effects,
    overall = overall_df,
    dispersion = analysis$dispersion
  )
})

effect_table <- bind_rows(lapply(results, `[[`, "effects"))
effect_table$term <- factor(effect_table$term, levels = term_order)

overall_table <- bind_rows(lapply(results, `[[`, "overall"))
dispersion_table <- bind_rows(lapply(results, `[[`, "dispersion"))

effect_plot <- make_effect_plot(effect_table)

write.csv(
  effect_table,
  file = file.path(output_dir, "PERMANOVA_effect_sizes_level1.csv"),
  row.names = FALSE
)
write.csv(
  variance_filter$stats,
  file = file.path(output_dir, "level1_global_sd_filter_stats.csv"),
  row.names = FALSE
)
write.csv(
  variance_filter$removed_table,
  file = file.path(output_dir, "level1_low_variation_metabolites_removed.csv"),
  row.names = FALSE
)
write.csv(
  overall_table,
  file = file.path(output_dir, "PERMANOVA_overall_models_level1.csv"),
  row.names = FALSE
)
write.csv(
  dispersion_table,
  file = file.path(output_dir, "PERMANOVA_dispersion_checks_level1.csv"),
  row.names = FALSE
)

ggsave(
  filename = file.path(output_dir, "PERMANOVA_effect_sizes_level1.png"),
  plot = effect_plot,
  width = 10,
  height = 6,
  dpi = 320
)
ggsave(
  filename = file.path(output_dir, "PERMANOVA_effect_sizes_level1.pdf"),
  plot = effect_plot,
  width = 10,
  height = 6
)

summary_lines <- c(
  sprintf("Input file: %s", input_file),
  sprintf("Sheet: %s", sheet_name),
  sprintf("Original level1 metabolites: %d", nrow(variance_filter$stats)),
  sprintf("Removed low-variation metabolites: %d", nrow(variance_filter$removed_table)),
  sprintf("Retained metabolites: %d", nrow(level1_data)),
  sprintf("Low-variation filter: remove bottom %.0f%% by global SD after log2(x + 1).", variance_filter_quantile * 100),
  sprintf("Global SD cutoff: %.4f", variance_filter$cutoff_value),
  "Method: PERMANOVA (adonis2, Euclidean distance on log2-transformed and z-scored intensities).",
  "Model: metabolome ~ diet * drug.",
  "Effect size reported as term-wise R2 for diet, drug, and diet:drug.",
  "QC samples excluded before analysis.",
  "Feces were averaged to one profile per mouse before inference to avoid pseudoreplication.",
  "Permutation count: 9999."
)
writeLines(summary_lines, con = file.path(output_dir, "analysis_summary.txt"))

message("PERMANOVA analysis completed. Results saved to: ", normalizePath(output_dir))
