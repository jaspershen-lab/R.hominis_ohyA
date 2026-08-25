#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(vegan)
})

input_file <- "Sample_data.xlsx"
sheet_name <- "Sample_data"
output_dir <- "results_level1_pca_custom_rep3"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
variance_filter_quantile <- 0.10

sample_type_labels <- c(
  L = "Liver",
  P = "Plasma",
  S = "Feces"
)

sample_type_order <- c("L", "P", "S")
group_order <- c("ND_Con", "ND_HSA", "HFD_Con", "HFD_HSA")
group_labels <- c(
  ND_Con = "ND-Con",
  ND_HSA = "ND-10-HSA",
  HFD_Con = "HFD-Con",
  HFD_HSA = "HFD-10-HSA"
)
group_colors <- c(
  ND_Con = "#65bab7",
  ND_HSA = "#a6cfce",
  HFD_Con = "#f1616a",
  HFD_HSA = "#f4a1b0"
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

format_p_label <- function(p_value) {
  if (is.na(p_value)) {
    return("P = NA")
  }
  if (p_value < 0.001) {
    return("P < 0.001")
  }
  paste0("P = ", formatC(p_value, digits = 3, format = "f"))
}

significance_stars <- function(p_value) {
  if (is.na(p_value)) {
    return("ns")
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
  "ns"
}

build_plot_theme <- function() {
  theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      axis.title = element_text(face = "bold"),
      panel.grid = element_blank(),
      legend.title = element_text(face = "bold"),
      legend.position = "right"
    )
}

prepare_sample_matrix <- function(feature_table, sample_info, sample_type_code) {
  current_info <- sample_info %>%
    filter(sample_type == sample_type_code)

  if (sample_type_code == "S") {
    current_info <- current_info %>%
      filter(replicate == "3")
  }

  current_matrix <- as.matrix(feature_table[, current_info$sample, drop = FALSE])
  rownames(current_matrix) <- make.unique(feature_table$compound_name)
  storage.mode(current_matrix) <- "numeric"

  log_matrix <- log2(current_matrix + 1)
  sample_by_feature <- t(log_matrix)
  feature_sd <- apply(sample_by_feature, 2, sd)
  keep_features <- feature_sd > 0 & !is.na(feature_sd)
  sample_by_feature <- sample_by_feature[, keep_features, drop = FALSE]

  list(
    metadata = current_info,
    matrix = sample_by_feature,
    feature_count = ncol(sample_by_feature)
  )
}

run_group_permanova <- function(sample_matrix, metadata) {
  dist_matrix <- dist(scale(sample_matrix, center = TRUE, scale = TRUE), method = "euclidean")
  metadata <- metadata %>%
    mutate(group = factor(group, levels = group_order))

  set.seed(20260706)
  fit <- adonis2(
    dist_matrix ~ group,
    data = metadata,
    permutations = 9999
  )

  data.frame(
    df = fit$Df[1],
    sumsq = fit$SumOfSqs[1],
    r2 = fit$R2[1],
    f_value = fit$F[1],
    p_value = fit$`Pr(>F)`[1]
  )
}

make_pca_plot <- function(plot_data, pca_model, sample_type_code, permanova_stats, feature_count) {
  var_explained <- summary(pca_model)$importance[2, 1:2] * 100
  significance_label <- sprintf(
    "PERMANOVA (group): %s %s\nR2 = %.3f",
    format_p_label(permanova_stats$p_value),
    significance_stars(permanova_stats$p_value),
    permanova_stats$r2
  )
  subtitle_suffix <- if (sample_type_code == "S") {
    " | feces: 3rd collection only"
  } else {
    ""
  }

  ggplot(plot_data, aes(PC1, PC2, color = group)) +
    stat_ellipse(
      aes(group = group),
      linewidth = 0.6,
      alpha = 0.7,
      show.legend = FALSE
    ) +
    geom_point(size = 3.2, alpha = 0.92) +
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = significance_label,
      hjust = 1.03,
      vjust = 1.08,
      size = 3.5,
      label.size = 0.25,
      fill = "white"
    ) +
    scale_color_manual(
      values = group_colors,
      breaks = group_order,
      labels = group_labels,
      drop = FALSE
    ) +
    labs(
      title = sprintf("%s PCA", sample_type_labels[[sample_type_code]]),
      subtitle = sprintf(
        "level1 metabolites: %d | samples: %d%s",
        feature_count,
        nrow(plot_data),
        subtitle_suffix
      ),
      x = sprintf("PC1 (%.1f%%)", var_explained[1]),
      y = sprintf("PC2 (%.1f%%)", var_explained[2]),
      color = "Group"
    ) +
    build_plot_theme()
}

run_pca_for_type <- function(feature_table, sample_info, sample_type_code) {
  prepared <- prepare_sample_matrix(
    feature_table = feature_table,
    sample_info = sample_info,
    sample_type_code = sample_type_code
  )

  pca_model <- prcomp(prepared$matrix, center = TRUE, scale. = TRUE)
  score_df <- as.data.frame(pca_model$x[, 1:2, drop = FALSE])
  score_df$sample <- rownames(score_df)
  score_df <- left_join(score_df, prepared$metadata, by = "sample") %>%
    mutate(group = factor(group, levels = group_order))

  permanova_stats <- run_group_permanova(prepared$matrix, prepared$metadata)
  plot_obj <- make_pca_plot(
    plot_data = score_df,
    pca_model = pca_model,
    sample_type_code = sample_type_code,
    permanova_stats = permanova_stats,
    feature_count = prepared$feature_count
  )

  variance_df <- data.frame(
    sample_type = sample_type_labels[[sample_type_code]],
    component = paste0("PC", seq_along(pca_model$sdev)),
    variance_explained = (pca_model$sdev^2) / sum(pca_model$sdev^2)
  )

  list(
    plot = plot_obj,
    scores = score_df,
    variance = variance_df,
    permanova = cbind(
      sample_type_code = sample_type_code,
      sample_type = sample_type_labels[[sample_type_code]],
      permanova_stats
    ),
    features_used = colnames(prepared$matrix)
  )
}

raw_data <- read_excel(input_file, sheet = sheet_name)

sample_columns <- grep("^(L|P|S)_|^QC", names(raw_data), value = TRUE)
sample_metadata <- bind_rows(lapply(sample_columns, parse_sample_name)) %>%
  filter(sample_type != "QC") %>%
  mutate(
    sample_type = factor(sample_type, levels = sample_type_order),
    diet = factor(diet, levels = c("ND", "HFD")),
    drug = factor(drug, levels = c("Con", "HSA")),
    group = factor(group, levels = group_order)
  )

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
  run_pca_for_type(
    feature_table = level1_data,
    sample_info = sample_metadata,
    sample_type_code = type_code
  )
})
names(results) <- sample_type_order

combined_plot <- (results$L$plot | results$P$plot) / results$S$plot +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

combined_plot <- combined_plot +
  plot_annotation(
    title = "PCA of level1 metabolites by sample type",
    subtitle = "Custom group colors; feces uses the 3rd collection only; significance from PERMANOVA on group",
    theme = theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 10, hjust = 0.5)
    )
  )

for (type_code in sample_type_order) {
  plot_file_base <- file.path(output_dir, paste0("PCA_", sample_type_labels[[type_code]], "_level1_custom_rep3"))
  ggsave(
    filename = paste0(plot_file_base, ".png"),
    plot = results[[type_code]]$plot,
    width = 7,
    height = 5,
    dpi = 320
  )
  ggsave(
    filename = paste0(plot_file_base, ".pdf"),
    plot = results[[type_code]]$plot,
    width = 7,
    height = 5
  )

  write.csv(
    results[[type_code]]$scores,
    file = file.path(output_dir, paste0("PCA_scores_", sample_type_labels[[type_code]], "_level1_custom_rep3.csv")),
    row.names = FALSE
  )
  write.csv(
    results[[type_code]]$variance,
    file = file.path(output_dir, paste0("PCA_variance_", sample_type_labels[[type_code]], "_level1_custom_rep3.csv")),
    row.names = FALSE
  )
  writeLines(
    results[[type_code]]$features_used,
    con = file.path(output_dir, paste0("PCA_features_", sample_type_labels[[type_code]], "_level1_custom_rep3.txt"))
  )
}

ggsave(
  filename = file.path(output_dir, "PCA_level1_all_sample_types_custom_rep3.png"),
  plot = combined_plot,
  width = 12,
  height = 10,
  dpi = 320
)
ggsave(
  filename = file.path(output_dir, "PCA_level1_all_sample_types_custom_rep3.pdf"),
  plot = combined_plot,
  width = 12,
  height = 10
)

permanova_df <- bind_rows(lapply(results, `[[`, "permanova"))
write.csv(
  permanova_df,
  file = file.path(output_dir, "PCA_PERMANOVA_group_significance_custom_rep3.csv"),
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

summary_lines <- c(
  "PCA input: level1 metabolites only.",
  sprintf("Low-variation filter: removed bottom %.0f%% of metabolites by global SD after log2(x+1).", variance_filter_quantile * 100),
  sprintf("Remaining metabolites after filter: %d", nrow(level1_data)),
  sprintf("Feces PCA uses only the 3rd fecal collection (replicate == 3), n = %d", nrow(results$S$scores)),
  "Point colors: ND-Con #65bab7; ND-10-HSA #a6cfce; HFD-Con #f1616a; HFD-10-HSA #f4a1b0.",
  "Significance shown on plots: PERMANOVA on overall group effect using Euclidean distance on scaled log2 intensities."
)
writeLines(summary_lines, con = file.path(output_dir, "analysis_summary.txt"))

message("Custom PCA results saved to: ", normalizePath(output_dir))
