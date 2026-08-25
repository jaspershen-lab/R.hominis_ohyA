#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(KEGGREST)
})

input_file <- "Sample_data.xlsx"
sheet_name <- "Sample_data"
output_dir <- "results_liver_enrichment_hfd_hsa_vs_hfd"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

variance_filter_quantile <- 0.10
p_cutoff <- 0.05

parse_sample_name <- function(sample_name) {
  if (grepl("^QC", sample_name)) {
    return(data.frame(
      sample = sample_name,
      sample_type = "QC",
      diet = NA_character_,
      drug = NA_character_,
      mouse_id = NA_character_,
      replicate = NA_character_,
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
    stats = data.frame(
      compound_name = feature_table$compound_name,
      global_sd = global_sd,
      kept = keep_idx
    ),
    cutoff_value = cutoff_value
  )
}

run_liver_differential <- function(raw_data) {
  sample_metadata <- bind_rows(lapply(grep("^(L|P|S)_|^QC", names(raw_data), value = TRUE), parse_sample_name)) %>%
    filter(sample_type == "L", diet == "HFD") %>%
    mutate(drug = factor(drug, levels = c("Con", "HSA")))

  level1_data <- raw_data %>%
    filter(level == "level1")

  biological_sample_columns <- grep("^(L|P|S)_", names(level1_data), value = TRUE)
  variance_filter <- filter_low_variation_metabolites(
    feature_table = level1_data,
    sample_columns = biological_sample_columns,
    quantile_cutoff = variance_filter_quantile
  )
  level1_data <- variance_filter$filtered_table

  liver_matrix <- as.matrix(level1_data[, sample_metadata$sample])
  rownames(liver_matrix) <- make.unique(level1_data$compound_name)
  storage.mode(liver_matrix) <- "numeric"
  log_matrix <- log2(liver_matrix + 1)

  diff_df <- lapply(seq_len(nrow(log_matrix)), function(i) {
    hfd <- log_matrix[i, sample_metadata$drug == "Con"]
    hsa <- log_matrix[i, sample_metadata$drug == "HSA"]
    test_res <- t.test(hsa, hfd)
    data.frame(
      compound_name = rownames(log_matrix)[i],
      mean_HFD = mean(hfd),
      mean_HFD_HSA = mean(hsa),
      log2FC_HSA_vs_HFD = mean(hsa) - mean(hfd),
      p_value = test_res$p.value,
      stringsAsFactors = FALSE
    )
  }) %>%
    bind_rows() %>%
    mutate(fdr = p.adjust(p_value, method = "BH"))

  annotation_df <- level1_data %>%
    transmute(
      compound_name = make.unique(compound_name),
      Chinese.Name,
      Formula,
      Class,
      Class.Chinese,
      Super.Class,
      Superclass.Chinese,
      HMDB,
      KEGG = `KEGG COMPOUND ID`
    )

  merged_df <- left_join(diff_df, annotation_df, by = "compound_name") %>%
    mutate(
      direction = ifelse(log2FC_HSA_vs_HFD > 0, "Higher in HFD+HSA", "Lower in HFD+HSA")
    )

  list(
    all_metabolites = merged_df,
    significant_metabolites = merged_df %>% filter(p_value < p_cutoff),
    variance_filter = variance_filter
  )
}

run_hypergeometric_enrichment <- function(background_df, significant_df, category_col, min_bg = 5, min_sig = 2) {
  bg_values <- background_df[[category_col]]
  sig_values <- significant_df[[category_col]]

  valid_categories <- sort(unique(bg_values[!is.na(bg_values) & bg_values != ""]))
  total_bg <- nrow(background_df)
  total_sig <- nrow(significant_df)

  enrichment_df <- lapply(valid_categories, function(cat_name) {
    bg_count <- sum(bg_values == cat_name, na.rm = TRUE)
    sig_count <- sum(sig_values == cat_name, na.rm = TRUE)

    if (bg_count < min_bg || sig_count < min_sig) {
      return(NULL)
    }

    p_value <- phyper(sig_count - 1, bg_count, total_bg - bg_count, total_sig, lower.tail = FALSE)
    expected <- total_sig * bg_count / total_bg

    data.frame(
      category = cat_name,
      background_count = bg_count,
      significant_count = sig_count,
      expected_count = expected,
      fold_enrichment = sig_count / expected,
      p_value = p_value,
      stringsAsFactors = FALSE
    )
  }) %>%
    bind_rows()

  if (nrow(enrichment_df) == 0) {
    return(enrichment_df)
  }

  enrichment_df %>%
    mutate(
      fdr = p.adjust(p_value, method = "BH")
    ) %>%
    arrange(p_value)
}

fetch_kegg_pathway_map <- function(kegg_ids) {
  cleaned_ids <- unique(kegg_ids[!is.na(kegg_ids) & kegg_ids != ""])
  cleaned_ids <- sub("^cpd:", "", cleaned_ids)
  if (length(cleaned_ids) == 0) {
    return(data.frame(KEGG = character(), pathway_id = character(), pathway_name = character(), stringsAsFactors = FALSE))
  }

  pathway_names <- keggList("pathway")
  pathway_names <- setNames(as.character(pathway_names), sub("^path:", "", names(pathway_names)))

  mapping_list <- lapply(cleaned_ids, function(kegg_id) {
    link_res <- tryCatch(keggLink("pathway", paste0("cpd:", kegg_id)), error = function(e) NULL)
    if (is.null(link_res) || length(link_res) == 0) {
      return(NULL)
    }

    path_ids <- sub("^path:", "", unname(link_res))
    data.frame(
      KEGG = kegg_id,
      pathway_id = path_ids,
      pathway_name = unname(pathway_names[path_ids]),
      stringsAsFactors = FALSE
    )
  })

  bind_rows(mapping_list) %>%
    distinct()
}

run_kegg_enrichment <- function(background_df, significant_df, pathway_map_df, min_bg = 2, min_sig = 2) {
  bg_kegg <- unique(sub("^cpd:", "", background_df$KEGG[!is.na(background_df$KEGG) & background_df$KEGG != ""]))
  sig_kegg <- unique(sub("^cpd:", "", significant_df$KEGG[!is.na(significant_df$KEGG) & significant_df$KEGG != ""]))

  if (length(bg_kegg) == 0 || length(sig_kegg) == 0 || nrow(pathway_map_df) == 0) {
    return(data.frame())
  }

  bg_map <- pathway_map_df %>% filter(KEGG %in% bg_kegg)
  sig_map <- pathway_map_df %>% filter(KEGG %in% sig_kegg)

  total_bg <- length(bg_kegg)
  total_sig <- length(sig_kegg)
  pathway_ids <- sort(unique(bg_map$pathway_id))

  enrich_df <- lapply(pathway_ids, function(pid) {
    bg_members <- unique(bg_map$KEGG[bg_map$pathway_id == pid])
    sig_members <- unique(sig_map$KEGG[sig_map$pathway_id == pid])
    bg_count <- length(bg_members)
    sig_count <- length(sig_members)

    if (bg_count < min_bg || sig_count < min_sig) {
      return(NULL)
    }

    p_value <- phyper(sig_count - 1, bg_count, total_bg - bg_count, total_sig, lower.tail = FALSE)
    expected <- total_sig * bg_count / total_bg

    data.frame(
      pathway_id = pid,
      pathway_name = unique(bg_map$pathway_name[bg_map$pathway_id == pid])[1],
      background_count = bg_count,
      significant_count = sig_count,
      expected_count = expected,
      fold_enrichment = sig_count / expected,
      p_value = p_value,
      hit_kegg = paste(sort(sig_members), collapse = "; "),
      stringsAsFactors = FALSE
    )
  }) %>%
    bind_rows()

  if (nrow(enrich_df) == 0) {
    return(enrich_df)
  }

  enrich_df %>%
    mutate(fdr = p.adjust(p_value, method = "BH")) %>%
    arrange(p_value)
}

plot_enrichment_bar <- function(enrichment_df, title_text, x_lab) {
  top_df <- enrichment_df %>%
    slice_head(n = 15) %>%
    mutate(label = factor(label, levels = rev(label)))

  ggplot(top_df, aes(x = fold_enrichment, y = label)) +
    geom_col(fill = "#2C7FB8", width = 0.72) +
    geom_text(aes(label = sprintf("n=%d, FDR=%.3f", significant_count, fdr)), hjust = -0.05, size = 3.2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(
      title = title_text,
      x = x_lab,
      y = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      axis.title = element_text(face = "bold"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
}

raw_data <- read_excel(input_file, sheet = sheet_name)
analysis_res <- run_liver_differential(raw_data)

all_df <- analysis_res$all_metabolites
sig_df <- analysis_res$significant_metabolites

class_enrichment <- run_hypergeometric_enrichment(
  background_df = all_df,
  significant_df = sig_df,
  category_col = "Class.Chinese",
  min_bg = 5,
  min_sig = 2
)

superclass_enrichment <- run_hypergeometric_enrichment(
  background_df = all_df,
  significant_df = sig_df,
  category_col = "Superclass.Chinese",
  min_bg = 5,
  min_sig = 2
)

pathway_map_df <- fetch_kegg_pathway_map(all_df$KEGG)
kegg_enrichment <- run_kegg_enrichment(
  background_df = all_df,
  significant_df = sig_df,
  pathway_map_df = pathway_map_df,
  min_bg = 2,
  min_sig = 2
)

write.csv(
  sig_df,
  file = file.path(output_dir, "Liver_p_lt_0.05_metabolites_HFD_vs_HFD_HSA.csv"),
  row.names = FALSE
)
write.csv(
  class_enrichment,
  file = file.path(output_dir, "Liver_class_enrichment_p_lt_0.05.csv"),
  row.names = FALSE
)
write.csv(
  superclass_enrichment,
  file = file.path(output_dir, "Liver_superclass_enrichment_p_lt_0.05.csv"),
  row.names = FALSE
)
write.csv(
  kegg_enrichment,
  file = file.path(output_dir, "Liver_KEGG_enrichment_p_lt_0.05.csv"),
  row.names = FALSE
)

if (nrow(class_enrichment) > 0) {
  class_plot_df <- class_enrichment %>% mutate(label = category)
  class_plot <- plot_enrichment_bar(
    class_plot_df,
    "Liver class enrichment of p < 0.05 metabolites",
    "Fold enrichment"
  )
  ggsave(
    filename = file.path(output_dir, "Liver_class_enrichment_p_lt_0.05.png"),
    plot = class_plot,
    width = 9,
    height = 6,
    dpi = 320
  )
}

if (nrow(kegg_enrichment) > 0) {
  kegg_plot_df <- kegg_enrichment %>% mutate(label = pathway_name)
  kegg_plot <- plot_enrichment_bar(
    kegg_plot_df,
    "Liver KEGG enrichment of p < 0.05 metabolites",
    "Fold enrichment"
  )
  ggsave(
    filename = file.path(output_dir, "Liver_KEGG_enrichment_p_lt_0.05.png"),
    plot = kegg_plot,
    width = 10,
    height = 7,
    dpi = 320
  )
}

summary_lines <- c(
  sprintf("Input file: %s", input_file),
  sprintf("Sheet: %s", sheet_name),
  "Comparison: liver HFD_Con vs HFD_HSA.",
  sprintf("Low-variation filter: remove bottom %.0f%% by global SD after log2(x + 1).", variance_filter_quantile * 100),
  sprintf("Differential metabolite cutoff: p < %.2f", p_cutoff),
  sprintf("Significant metabolites used for enrichment: %d", nrow(sig_df)),
  sprintf("Significant metabolites with KEGG IDs: %d", sum(!is.na(sig_df$KEGG) & sig_df$KEGG != "")),
  sprintf("Background metabolites with KEGG IDs: %d", sum(!is.na(all_df$KEGG) & all_df$KEGG != "")),
  "Enrichment method: hypergeometric over-representation analysis.",
  "KEGG enrichment used online KEGG compound-pathway mapping via KEGGREST."
)
writeLines(summary_lines, con = file.path(output_dir, "analysis_summary.txt"))

message("Liver enrichment analysis completed. Results saved to: ", normalizePath(output_dir))
