#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

input_excel <- "Sample_data.xlsx"
sheet_name <- "Sample_data"
sig_file <- "results_liver_enrichment_hfd_hsa_vs_hfd/Liver_p_lt_0.05_metabolites_HFD_vs_HFD_HSA.csv"
output_dir <- "results_liver_sig_lipid_heatmaps"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

main_heatmap_colors <- c("#0f86a9", "white", "#FC8452")
cell_size_mm <- 3.2

group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)

category_colors <- c(
  "Fatty acids / derivatives" = "#F28E2B",
  "Acylcarnitines" = "#4C78A8",
  "Phosphatidylcholines" = "#59A14F"
)

direction_colors <- c(
  "Higher in HFD-Con" = "#d73027",
  "Lower in HFD-Con" = "#4575b4",
  "Higher in HFD-10-HSA" = "#d73027",
  "Lower in HFD-10-HSA" = "#4575b4",
  "NS (HFD vs ND)" = "#D9D9D9",
  "NS (10-HSA vs HFD)" = "#D9D9D9"
)

parse_sample_name <- function(sample_name) {
  matched <- regexec("^(L)_(ND|HFD)_(Con|HSA)([0-9]+)$", sample_name)
  parts <- regmatches(sample_name, matched)[[1]]
  if (length(parts) == 0) {
    return(NULL)
  }

  drug_label <- ifelse(parts[4] == "HSA", "10-HSA", "Con")
  data.frame(
    sample = sample_name,
    sample_type = parts[2],
    diet = parts[3],
    drug = parts[4],
    mouse_id = as.integer(parts[5]),
    group = paste(parts[3], drug_label, sep = "-"),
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

scale_rows <- function(mat) {
  t(scale(t(mat)))
}

significance_stars <- function(p_value) {
  if (is.na(p_value)) {
    ""
  } else if (p_value < 0.001) {
    "***"
  } else if (p_value < 0.01) {
    "**"
  } else if (p_value < 0.05) {
    "*"
  } else {
    ""
  }
}

make_direction_label <- function(log2fc, p_value, up_label, down_label, ns_label) {
  if (is.na(log2fc) || is.na(p_value) || p_value >= 0.05) {
    return(ns_label)
  }

  if (log2fc >= 0) {
    up_label
  } else {
    down_label
  }
}

compute_liver_contrast_stats <- function(log_mat, sample_meta) {
  nd_samples <- sample_meta$sample[sample_meta$group == "ND-Con"]
  hfd_samples <- sample_meta$sample[sample_meta$group == "HFD-Con"]
  hsa_samples <- sample_meta$sample[sample_meta$group == "HFD-10-HSA"]

  lapply(seq_len(nrow(log_mat)), function(i) {
    nd <- log_mat[i, nd_samples]
    hfd <- log_mat[i, hfd_samples]
    hsa <- log_mat[i, hsa_samples]

    hfd_vs_nd_test <- t.test(hfd, nd)
    hsa_vs_hfd_test <- t.test(hsa, hfd)

    data.frame(
      compound_name = rownames(log_mat)[i],
      mean_ND_Con = mean(nd),
      mean_HFD_Con = mean(hfd),
      mean_HFD_HSA = mean(hsa),
      log2FC_HFD_vs_ND = mean(hfd) - mean(nd),
      p_HFD_vs_ND = hfd_vs_nd_test$p.value,
      log2FC_HSA_vs_HFD_calc = mean(hsa) - mean(hfd),
      p_HSA_vs_HFD = hsa_vs_hfd_test$p.value,
      stringsAsFactors = FALSE
    )
  }) %>%
    bind_rows() %>%
    mutate(
      fdr_HFD_vs_ND = p.adjust(p_HFD_vs_ND, method = "BH"),
      fdr_HSA_vs_HFD = p.adjust(p_HSA_vs_HFD, method = "BH")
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
      rep_row <- .x %>%
        arrange(desc(representative_score), nchar(compound_name), compound_name) %>%
        slice(1)

      rep_row %>%
        transmute(
          compound_name,
          Chinese.Name,
          `Class.Chinese`,
          category,
          p_value,
          log2FC_HSA_vs_HFD,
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

saturated_fatty_acid_names <- c(
  "Palmitic acid",
  "Stearic acid",
  "3-Hydroxymyristic acid",
  "5-Oxooctanoic acid"
)

make_heatmap <- function(mat, contrast_mat, star_mat, row_annot_df, col_annot_df, file_stub, show_row_names = TRUE) {
  top_annot <- HeatmapAnnotation(
    Group = col_annot_df$group,
    col = list(Group = group_colors),
    show_annotation_name = FALSE,
    simple_anno_size = unit(0.38, "cm")
  )

  left_annot <- rowAnnotation(
    Category = anno_simple(
      row_annot_df$category,
      col = category_colors,
      pch = ifelse(row_annot_df$saturated_fatty_acid, 17, NA),
      pt_gp = gpar(col = "black", fill = "black"),
      pt_size = unit(2, "mm")
    ),
    show_annotation_name = FALSE,
    annotation_width = unit(0.42, "cm")
  )

  main_ht <- Heatmap(
    mat,
    name = "Z-score",
    col = colorRamp2(c(-2.2, 0, 2.2), main_heatmap_colors),
    top_annotation = top_annot,
    left_annotation = left_annot,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    cluster_row_slices = FALSE,
    cluster_column_slices = FALSE,
    row_split = factor(row_annot_df$category, levels = names(category_colors)),
    column_split = factor(col_annot_df$group, levels = names(group_colors)),
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    row_gap = unit(3.5, "mm"),
    column_gap = unit(4, "mm"),
    show_row_names = show_row_names,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 8),
    show_column_names = TRUE,
    column_labels = col_annot_df$mouse_id,
    column_names_gp = gpar(fontsize = 7),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    row_title_gp = gpar(fontsize = 10, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 0.8),
    width = unit(ncol(mat) * cell_size_mm, "mm"),
    height = unit(nrow(mat) * cell_size_mm, "mm"),
    heatmap_legend_param = list(
      at = c(-2, -1, 0, 1, 2),
      title_position = "topcenter",
      legend_width = unit(4.8, "cm")
    )
  )

  max_abs <- as.numeric(quantile(abs(contrast_mat), probs = 0.95, na.rm = TRUE))
  if (!is.finite(max_abs) || max_abs == 0) {
    max_abs <- 1
  }
  contrast_plot_mat <- pmax(pmin(contrast_mat, max_abs), -max_abs)

  contrast_ht <- Heatmap(
    contrast_plot_mat,
    name = "log2FC",
    col = colorRamp2(c(-max_abs, 0, max_abs), main_heatmap_colors),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = factor(row_annot_df$category, levels = names(category_colors)),
    show_row_dend = FALSE,
    row_gap = unit(3.5, "mm"),
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 0.8),
    width = unit(ncol(contrast_mat) * cell_size_mm, "mm"),
    height = unit(nrow(contrast_mat) * cell_size_mm, "mm"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.text(
        star_mat[i, j],
        x = x,
        y = y,
        gp = gpar(fontsize = 7, fontface = "bold", col = "black")
      )
    },
    heatmap_legend_param = list(
      at = pretty(c(-max_abs, max_abs), n = 5),
      title_position = "topcenter",
      legend_width = unit(4.8, "cm")
    )
  )

  ht <- main_ht + contrast_ht
  category_legend <- Legend(
    title = "Category",
    labels = names(category_colors),
    legend_gp = gpar(fill = unname(category_colors), col = NA)
  )
  saturated_fa_legend <- Legend(
    title = "Marker",
    labels = "Saturated fatty acid",
    type = "points",
    pch = 17,
    legend_gp = gpar(col = "black", fill = "black")
  )
  extra_legends <- list(category_legend, saturated_fa_legend)

  png(
    filename = file.path(output_dir, paste0(file_stub, ".png")),
    width = 3600,
    height = 2600,
    res = 300
  )
  draw(
    ht,
    merge_legend = TRUE,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    heatmap_legend_list = extra_legends
  )
  dev.off()

  pdf(
    file = file.path(output_dir, paste0(file_stub, ".pdf")),
    width = 16,
    height = 13
  )
  draw(
    ht,
    merge_legend = TRUE,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    heatmap_legend_list = extra_legends
  )
  dev.off()
}

make_contrast_heatmap <- function(contrast_mat, star_mat, row_annot_df, file_stub, show_row_names = TRUE) {
  left_annot <- rowAnnotation(
    Category = row_annot_df$category,
    col = list(Category = category_colors),
    show_annotation_name = FALSE,
    annotation_width = unit(0.42, "cm")
  )

  max_abs <- as.numeric(quantile(abs(contrast_mat), probs = 0.95, na.rm = TRUE))
  if (!is.finite(max_abs) || max_abs == 0) {
    max_abs <- 1
  }
  plot_mat <- pmax(pmin(contrast_mat, max_abs), -max_abs)

  ht <- Heatmap(
    plot_mat,
    name = "log2FC",
    col = colorRamp2(c(-max_abs, 0, max_abs), c("#2b6cb0", "#f7f7f7", "#c53030")),
    left_annotation = left_annot,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    cluster_row_slices = FALSE,
    row_split = factor(row_annot_df$category, levels = names(category_colors)),
    show_row_dend = FALSE,
    row_gap = unit(3.5, "mm"),
    show_row_names = show_row_names,
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 7),
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    row_title_gp = gpar(fontsize = 10, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 1),
    cell_fun = function(j, i, x, y, width, height, fill) {
      grid.text(
        star_mat[i, j],
        x = x,
        y = y,
        gp = gpar(fontsize = 10, fontface = "bold", col = "black")
      )
    },
    heatmap_legend_param = list(
      at = pretty(c(-max_abs, max_abs), n = 5),
      title_position = "topcenter",
      legend_width = unit(4.8, "cm")
    )
  )

  png(
    filename = file.path(output_dir, paste0(file_stub, ".png")),
    width = 2200,
    height = 2600,
    res = 300
  )
  draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  dev.off()

  pdf(
    file = file.path(output_dir, paste0(file_stub, ".pdf")),
    width = 10.5,
    height = 13
  )
  draw(ht, merge_legend = TRUE, heatmap_legend_side = "bottom", annotation_legend_side = "bottom")
  dev.off()
}

sig_df <- read.csv(sig_file, check.names = FALSE, stringsAsFactors = FALSE) %>%
  mutate(
    category = mapply(assign_category, `Class.Chinese`, compound_name, `Chinese.Name`),
    display_name = compound_name
  ) %>%
  filter(!is.na(category)) %>%
  arrange(factor(category, levels = names(category_colors)), desc(log2FC_HSA_vs_HFD), p_value)

raw_data <- read_excel(input_excel, sheet = sheet_name)
liver_samples <- grep("^L_", names(raw_data), value = TRUE)

sample_metadata <- bind_rows(lapply(liver_samples, parse_sample_name)) %>%
  mutate(group = factor(group, levels = names(group_colors))) %>%
  arrange(group, mouse_id)

selected_df <- raw_data %>%
  filter(level == "level1") %>%
  mutate(compound_name_unique = make.unique(compound_name))

feature_df <- selected_df %>%
  filter(compound_name_unique %in% sig_df$compound_name) %>%
  select(compound_name_unique, all_of(sample_metadata$sample))

mat <- as.matrix(feature_df[, sample_metadata$sample, drop = FALSE])
rownames(mat) <- feature_df$compound_name_unique
storage.mode(mat) <- "numeric"
annotation_df <- sig_df %>%
  select(
    compound_name,
    `Chinese.Name`,
    `Class.Chinese`,
    HMDB,
    KEGG,
    category,
    p_value,
    log2FC_HSA_vs_HFD
  ) %>%
  distinct()

annotation_df <- annotation_df[match(rownames(mat), annotation_df$compound_name), , drop = FALSE]

collapsed_obj <- collapse_identical_signals(mat, annotation_df)
mat <- collapsed_obj$mat
mat_log <- log2(mat + 1)
contrast_stats <- compute_liver_contrast_stats(mat_log, sample_metadata)

row_annotation <- collapsed_obj$annotation %>%
  left_join(contrast_stats, by = "compound_name") %>%
  mutate(
    saturated_fatty_acid = category == "Fatty acids / derivatives" & compound_name %in% saturated_fatty_acid_names,
    direction_hfd_vs_nd = mapply(
      make_direction_label,
      log2FC_HFD_vs_ND,
      p_HFD_vs_ND,
      MoreArgs = list(
        up_label = "Higher in HFD-Con",
        down_label = "Lower in HFD-Con",
        ns_label = "NS (HFD vs ND)"
      )
    ),
    direction_hsa_vs_hfd = mapply(
      make_direction_label,
      log2FC_HSA_vs_HFD_calc,
      p_HSA_vs_HFD,
      MoreArgs = list(
        up_label = "Higher in HFD-10-HSA",
        down_label = "Lower in HFD-10-HSA",
        ns_label = "NS (10-HSA vs HFD)"
      )
    )
  ) %>%
  arrange(factor(category, levels = names(category_colors)), desc(log2FC_HSA_vs_HFD), p_value)

mat_log <- mat_log[row_annotation$compound_name, , drop = FALSE]
mat_scaled <- scale_rows(mat_log)
mat_scaled <- mat_scaled[complete.cases(mat_scaled), , drop = FALSE]

row_annotation <- row_annotation %>%
  filter(compound_name %in% rownames(mat_scaled))

contrast_matrix <- as.matrix(
  row_annotation %>%
    select(log2FC_HFD_vs_ND, log2FC_HSA_vs_HFD)
)
rownames(contrast_matrix) <- row_annotation$compound_name
colnames(contrast_matrix) <- c("HFD-Con vs ND-Con", "HFD-10-HSA vs HFD-Con")

contrast_star_matrix <- cbind(
  `HFD-Con vs ND-Con` = vapply(row_annotation$p_HFD_vs_ND, significance_stars, character(1)),
  `HFD-10-HSA vs HFD-Con` = vapply(row_annotation$p_HSA_vs_HFD, significance_stars, character(1))
)
rownames(contrast_star_matrix) <- row_annotation$compound_name

write.csv(
  row_annotation,
  file = file.path(output_dir, "liver_selected_significant_lipid_metabolites.csv"),
  row.names = FALSE
)
write.csv(
  sample_metadata,
  file = file.path(output_dir, "liver_heatmap_sample_metadata.csv"),
  row.names = FALSE
)
contrast_export_df <- data.frame(
  compound_name = row_annotation$compound_name,
  log2FC_HFD_Con_vs_ND_Con = contrast_matrix[, 1],
  log2FC_HFD_10_HSA_vs_HFD_Con = contrast_matrix[, 2],
  stars_HFD_Con_vs_ND_Con = contrast_star_matrix[, 1],
  stars_HFD_10_HSA_vs_HFD_Con = contrast_star_matrix[, 2],
  saturated_fatty_acid = row_annotation$saturated_fatty_acid,
  duplicate_group_size = row_annotation$duplicate_group_size,
  duplicate_aliases = row_annotation$duplicate_aliases,
  check.names = FALSE
)

write.csv(
  contrast_export_df,
  file = file.path(output_dir, "liver_selected_lipid_metabolite_contrast_statistics.csv"),
  row.names = FALSE
)
write.csv(
  row_annotation %>%
    filter(duplicate_group_size > 1) %>%
    select(compound_name, `Chinese.Name`, category, duplicate_group_size, duplicate_aliases),
  file = file.path(output_dir, "liver_identical_signal_collapsed_mapping.csv"),
  row.names = FALSE
)

make_heatmap(
  mat = mat_scaled,
  contrast_mat = contrast_matrix,
  star_mat = contrast_star_matrix,
  row_annot_df = row_annotation,
  col_annot_df = sample_metadata,
  file_stub = "Liver_significant_FA_acylcarnitine_PC_heatmap_all_mice",
  show_row_names = TRUE
)

for (cat_name in names(category_colors)) {
  keep_rows <- row_annotation$category == cat_name
  cat_mat <- mat_scaled[keep_rows, , drop = FALSE]
  cat_contrast_mat <- contrast_matrix[keep_rows, , drop = FALSE]
  cat_star_mat <- contrast_star_matrix[keep_rows, , drop = FALSE]
  cat_annot <- row_annotation[keep_rows, , drop = FALSE]

  if (nrow(cat_mat) == 0) {
    next
  }

  make_heatmap(
    mat = cat_mat,
    contrast_mat = cat_contrast_mat,
    star_mat = cat_star_mat,
    row_annot_df = cat_annot,
    col_annot_df = sample_metadata,
    file_stub = paste0(gsub("[ /]", "_", cat_name), "_liver_heatmap_all_mice"),
    show_row_names = TRUE
  )
}

summary_lines <- c(
  "Comparison source for metabolite selection: liver significant metabolites (p < 0.05) from HFD-10-HSA vs HFD-Con.",
  sprintf("Selected liver metabolites for heatmap: %d", nrow(row_annotation)),
  sprintf("Collapsed identical liver signal groups: %d", sum(row_annotation$duplicate_group_size > 1)),
  sprintf("Redundant annotation names removed: %d", sum(row_annotation$duplicate_group_size - 1)),
  sprintf("Fatty acids / derivatives: %d", sum(row_annotation$category == "Fatty acids / derivatives")),
  sprintf("Acylcarnitines: %d", sum(row_annotation$category == "Acylcarnitines")),
  sprintf("Phosphatidylcholines: %d", sum(row_annotation$category == "Phosphatidylcholines")),
  sprintf("Saturated fatty acids marked by black triangles: %d", sum(row_annotation$saturated_fatty_acid)),
  sprintf("Liver samples displayed: %d", nrow(sample_metadata)),
  "Heatmap values are log2(intensity + 1) row-wise z-scores.",
  "Columns show every individual liver sample across the four groups without averaging.",
  "Samples are clustered within each group slice, and metabolites are clustered within each lipid-class slice.",
  "Dendrograms are hidden while retaining the within-slice clustering order.",
  "Metabolites with identical liver intensities across all samples were collapsed to a single representative name.",
  "Square cells are enforced for both the four-group heatmap and the embedded contrast heatmap.",
  "The category strip uses black triangles to mark saturated fatty acids.",
  "The right side of each heatmap shows embedded log2FC for HFD-Con vs ND-Con and HFD-10-HSA vs HFD-Con, with significance stars (* P < 0.05, ** P < 0.01, *** P < 0.001)."
)
writeLines(summary_lines, con = file.path(output_dir, "analysis_summary.txt"))

message("Saved liver lipid heatmaps to: ", normalizePath(output_dir))
