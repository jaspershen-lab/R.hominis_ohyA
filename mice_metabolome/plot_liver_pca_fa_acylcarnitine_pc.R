#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
})

input_file <- "Sample_data.xlsx"
sheet_name <- "Sample_data"
output_dir <- "results_liver_pca_fa_acylcarnitine_pc"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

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
variance_filter_quantile <- 0.10

parse_sample_name <- function(sample_name) {
  matched <- regexec("^(L)_(ND|HFD)_(Con|HSA)([0-9]+)$", sample_name)
  parts <- regmatches(sample_name, matched)[[1]]

  if (length(parts) == 0) {
    return(NULL)
  }

  data.frame(
    sample = sample_name,
    sample_type = parts[2],
    diet = parts[3],
    drug = parts[4],
    mouse_id = as.integer(parts[5]),
    group = paste(parts[3], parts[4], sep = "_"),
    stringsAsFactors = FALSE
  )
}

assign_category <- function(class_cn, compound_name, chinese_name) {
  search_text <- paste(compound_name, chinese_name)

  if (grepl("carnitine|\u8089\u78b1", search_text, ignore.case = TRUE) || identical(class_cn, "\u8089\u78b1\u7c7b")) {
    return("Acylcarnitines")
  }

  if (identical(class_cn, "\u7518\u6cb9\u78f7\u8102\u7c7b") &&
      grepl("(^|[^A-Za-z])(PC|LPC|GPC)|phosphocholine|\u80c6\u78b1", search_text, ignore.case = TRUE)) {
    return("Phosphatidylcholines")
  }

  if (identical(class_cn, "\u8102\u80aa\u9178\u53ca\u5176\u884d\u751f\u7269")) {
    return("Fatty acids / derivatives")
  }

  NA_character_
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

representative_name_bonus <- c(
  "Palmitic acid" = 100,
  "PC(P-16:0/0:0)" = 100,
  "Stearic acid" = 100,
  "cis-11-Eicosenoic acid" = 100,
  "3-Hydroxymyristic acid" = 100,
  "Pimelylcarnitine (C7:0,COOH)" = 100,
  "alpha-Linolenic acid" = 100,
  "cis-8,11,14-Eicosatrienoic acid" = 100,
  "LPC(19:1)" = 100,
  "Linoleic acid" = 100,
  "Erucic acid" = 100,
  "Oleic acid" = 100
)

score_representative_name <- function(compound_name, hmdb, kegg) {
  lower_name <- tolower(compound_name)
  score <- 0

  if (!is.na(hmdb) && hmdb != "") {
    score <- score + 3
  }
  if (!is.na(kegg) && kegg != "") {
    score <- score + 6
  }
  if (grepl("acid|carnitine|^lpc\\(|^pc\\(", lower_name)) {
    score <- score + 2
  }
  if (grepl("ethyl|butyl|acetate|isobutyrate|ester|myristyl|methyl", lower_name)) {
    score <- score - 4
  }
  if (grepl("odya", lower_name)) {
    score <- score - 3
  }
  if (grepl("^\\(r\\)|^cis-|^trans-|^alpha-|^gamma-|^[0-9]+z", lower_name)) {
    score <- score - 1
  }
  if (compound_name %in% names(representative_name_bonus)) {
    score <- score + representative_name_bonus[[compound_name]]
  }

  score - nchar(compound_name) / 100
}

collapse_identical_signals <- function(mat, annotation_df) {
  annotation_df <- annotation_df %>%
    mutate(
      profile_key = apply(mat, 1, function(x) paste(format(x, scientific = FALSE, trim = TRUE), collapse = "|")),
      representative_score = mapply(score_representative_name, compound_name, HMDB, KEGG)
    )

  collapsed_df <- annotation_df %>%
    group_by(profile_key) %>%
    group_modify(~ {
      .x %>%
        arrange(desc(representative_score), nchar(compound_name), compound_name) %>%
        slice(1) %>%
        transmute(
          compound_name,
          Chinese.Name,
          `Class.Chinese`,
          category,
          HMDB,
          KEGG,
          duplicate_group_size = nrow(.x),
          duplicate_aliases = paste(.x$compound_name, collapse = "; ")
        )
    }) %>%
    ungroup()

  keep_idx <- match(collapsed_df$compound_name, rownames(mat))
  collapsed_mat <- mat[keep_idx, , drop = FALSE]
  rownames(collapsed_mat) <- collapsed_df$compound_name

  list(
    mat = collapsed_mat,
    annotation = collapsed_df
  )
}

raw_data <- read_excel(input_file, sheet = sheet_name)
liver_samples <- grep("^L_", names(raw_data), value = TRUE)

sample_metadata <- bind_rows(lapply(liver_samples, parse_sample_name)) %>%
  mutate(group = factor(group, levels = group_order)) %>%
  arrange(group, mouse_id)

level1_df <- raw_data %>%
  filter(level == "level1") %>%
  mutate(
    category = mapply(assign_category, `Class.Chinese`, compound_name, `Chinese.Name`),
    compound_name_unique = make.unique(compound_name)
  ) %>%
  filter(!is.na(category))

variance_filter <- filter_low_variation_metabolites(
  feature_table = level1_df,
  sample_columns = sample_metadata$sample,
  quantile_cutoff = variance_filter_quantile
)
filtered_df <- variance_filter$filtered_table

feature_df <- filtered_df %>%
  select(
    compound_name_unique,
    compound_name,
    `Chinese.Name`,
    `Class.Chinese`,
    HMDB,
    KEGG = `KEGG COMPOUND ID`,
    category,
    all_of(sample_metadata$sample)
  )

feature_mat <- as.matrix(feature_df[, sample_metadata$sample, drop = FALSE])
rownames(feature_mat) <- feature_df$compound_name_unique
storage.mode(feature_mat) <- "numeric"

annotation_df <- feature_df %>%
  transmute(
    compound_name = compound_name_unique,
    `Chinese.Name`,
    `Class.Chinese`,
    HMDB,
    KEGG,
    category
  )

collapsed_obj <- collapse_identical_signals(feature_mat, annotation_df)
feature_mat <- collapsed_obj$mat
feature_annotation <- collapsed_obj$annotation

log_mat <- log2(feature_mat + 1)
sample_by_feature <- t(log_mat)
feature_sd <- apply(sample_by_feature, 2, sd, na.rm = TRUE)
keep_features <- feature_sd > 0 & !is.na(feature_sd)
sample_by_feature <- sample_by_feature[, keep_features, drop = FALSE]
feature_annotation <- feature_annotation[match(colnames(sample_by_feature), feature_annotation$compound_name), , drop = FALSE]

pca_model <- prcomp(sample_by_feature, center = TRUE, scale. = TRUE)
var_explained <- summary(pca_model)$importance[2, 1:2] * 100

scores_df <- as.data.frame(pca_model$x[, 1:2]) %>%
  mutate(sample = rownames(pca_model$x)) %>%
  left_join(sample_metadata, by = "sample") %>%
  mutate(group_label = group_labels[as.character(group)])

centroid_df <- scores_df %>%
  group_by(group, group_label) %>%
  summarise(
    PC1 = mean(PC1, na.rm = TRUE),
    PC2 = mean(PC2, na.rm = TRUE),
    .groups = "drop"
  )

segment_df <- scores_df %>%
  left_join(
    centroid_df %>%
      rename(centroid_PC1 = PC1, centroid_PC2 = PC2),
    by = c("group", "group_label")
  )

plot_obj <- ggplot(scores_df, aes(PC1, PC2, color = group)) +
  geom_segment(
    data = segment_df,
    aes(x = centroid_PC1, y = centroid_PC2, xend = PC1, yend = PC2, color = group),
    linewidth = 0.45,
    alpha = 0.65,
    show.legend = FALSE
  ) +
  geom_point(size = 3.3, alpha = 0.92) +
  geom_label(
    data = centroid_df,
    aes(PC1, PC2, label = group_label, fill = group),
    color = "white",
    fontface = "bold",
    size = 3.3,
    label.size = 0.2,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = group_colors,
    breaks = group_order,
    labels = group_labels,
    drop = FALSE
  ) +
  scale_fill_manual(
    values = group_colors,
    breaks = group_order,
    labels = group_labels,
    drop = FALSE
  ) +
  labs(
    x = sprintf("PC1 (%.1f%%)", var_explained[1]),
    y = sprintf("PC2 (%.1f%%)", var_explained[2]),
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    axis.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    legend.position = "right"
  )

ggsave(
  filename = file.path(output_dir, "Liver_PCA_fatty_acids_acylcarnitines_phosphatidylcholines.png"),
  plot = plot_obj,
  width = 7.2,
  height = 5.8,
  dpi = 320
)
ggsave(
  filename = file.path(output_dir, "Liver_PCA_fatty_acids_acylcarnitines_phosphatidylcholines.pdf"),
  plot = plot_obj,
  width = 7.2,
  height = 5.8
)

write.csv(
  scores_df,
  file = file.path(output_dir, "Liver_PCA_scores_fatty_acids_acylcarnitines_phosphatidylcholines.csv"),
  row.names = FALSE
)
write.csv(
  feature_annotation,
  file = file.path(output_dir, "Liver_PCA_features_fatty_acids_acylcarnitines_phosphatidylcholines.csv"),
  row.names = FALSE
)
write.csv(
  variance_filter$stats,
  file = file.path(output_dir, "Liver_PCA_global_sd_filter_stats.csv"),
  row.names = FALSE
)
write.csv(
  variance_filter$removed_table,
  file = file.path(output_dir, "Liver_PCA_low_variation_metabolites_removed.csv"),
  row.names = FALSE
)

summary_lines <- c(
  "PCA input: liver level1 metabolites from fatty acids / derivatives, acylcarnitines, and phosphatidylcholines only.",
  sprintf("Liver samples used: %d", nrow(sample_metadata)),
  sprintf("Low-variation filter: removed bottom %.0f%% by global SD after log2(x+1).", variance_filter_quantile * 100),
  sprintf("Remaining lipid-related features after SD filter and zero-variance removal: %d", ncol(sample_by_feature)),
  sprintf("Collapsed identical signal groups: %d", sum(feature_annotation$duplicate_group_size > 1)),
  sprintf("Redundant annotation names removed: %d", sum(feature_annotation$duplicate_group_size - 1)),
  "Scaling: prcomp(center = TRUE, scale. = TRUE)."
)
writeLines(summary_lines, con = file.path(output_dir, "analysis_summary.txt"))

message("Saved liver lipid-class PCA results to: ", normalizePath(output_dir))
