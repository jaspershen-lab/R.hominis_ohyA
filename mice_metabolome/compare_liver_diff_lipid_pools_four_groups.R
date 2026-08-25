#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

sig_file <- "results_liver_sig_lipid_heatmaps/liver_selected_significant_lipid_metabolites.csv"
sample_meta_file <- "results_liver_sig_lipid_heatmaps/liver_heatmap_sample_metadata.csv"
output_dir <- "results_liver_diff_lipid_pools_four_group_comparison"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

group_order <- c("ND-Con", "ND-10-HSA", "HFD-Con", "HFD-10-HSA")
group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)
pool_order <- c(
  "Unsaturated fatty acids",
  "Saturated fatty acids",
  "Acylcarnitines",
  "Phosphatidylcholines"
)

format_p <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x < 0.001, formatC(x, format = "e", digits = 2), sprintf("%.3f", x)))
}

compare_pool <- function(df) {
  fit <- aov(log_total ~ group, data = df)
  anova_p <- summary(fit)[[1]][["Pr(>F)"]][1]
  kw_p <- kruskal.test(log_total ~ group, data = df)$p.value

  tukey_df <- as.data.frame(TukeyHSD(fit)$group)
  tukey_df$comparison <- rownames(tukey_df)
  hfd_row <- tukey_df %>%
    filter(comparison == "HFD-10-HSA-HFD-Con")

  if (nrow(hfd_row) == 0) {
    hfd_row <- tukey_df %>%
      filter(comparison == "HFD-Con-HFD-10-HSA") %>%
      mutate(diff = -diff)
  }

  means <- df %>%
    group_by(group) %>%
    summarise(mean_log_total = mean(log_total, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = group, values_from = mean_log_total)

  hfd_pair <- df %>%
    filter(group %in% c("HFD-Con", "HFD-10-HSA"))
  wilcox_p <- wilcox.test(log_total ~ group, data = hfd_pair, exact = FALSE)$p.value

  mean_nd <- means$`ND-Con`
  mean_hfd <- means$`HFD-Con`
  mean_hfd_hsa <- means$`HFD-10-HSA`
  distance_hfd <- abs(mean_hfd - mean_nd)
  distance_hfd_hsa <- abs(mean_hfd_hsa - mean_nd)

  data.frame(
    anova_p = anova_p,
    kw_p = kw_p,
    tukey_hfd_hsa_vs_hfd_diff = hfd_row$diff[1],
    tukey_hfd_hsa_vs_hfd_p = hfd_row$`p adj`[1],
    wilcox_hfd_hsa_vs_hfd_p = wilcox_p,
    mean_ND_Con = means$`ND-Con`,
    mean_ND_HSA = means$`ND-10-HSA`,
    mean_HFD_Con = means$`HFD-Con`,
    mean_HFD_HSA = means$`HFD-10-HSA`,
    delta_hfd_hsa_vs_hfd = mean_hfd_hsa - mean_hfd,
    distance_HFD_to_ND = distance_hfd,
    distance_HFD_HSA_to_ND = distance_hfd_hsa,
    improvement_class = ifelse(distance_hfd_hsa < distance_hfd, "Improved toward ND", "Shifted away from ND"),
    stringsAsFactors = FALSE
  )
}

sig_df <- read_csv(sig_file, show_col_types = FALSE)
sample_meta <- read_csv(sample_meta_file, show_col_types = FALSE) %>%
  mutate(group = factor(group, levels = group_order))

profile_to_numeric <- function(profile_key) {
  as.numeric(strsplit(profile_key, "|", fixed = TRUE)[[1]])
}

profile_matrix <- t(vapply(sig_df$profile_key, profile_to_numeric, numeric(nrow(sample_meta))))
colnames(profile_matrix) <- sample_meta$sample
rownames(profile_matrix) <- sig_df$compound_name

pool_membership <- sig_df %>%
  mutate(
    pool = case_when(
      category == "Acylcarnitines" ~ "Acylcarnitines",
      category == "Phosphatidylcholines" ~ "Phosphatidylcholines",
      category == "Fatty acids / derivatives" & saturated_fatty_acid ~ "Saturated fatty acids",
      category == "Fatty acids / derivatives" & !saturated_fatty_acid ~ "Unsaturated fatty acids",
      TRUE ~ NA_character_
    ),
    pool = factor(pool, levels = pool_order)
  ) %>%
  filter(!is.na(pool)) %>%
  arrange(pool, compound_name)

write_csv(pool_membership, file.path(output_dir, "liver_diff_lipid_pool_member_features.csv"))

pool_totals <- lapply(pool_order, function(pool_name) {
  members <- pool_membership$compound_name[pool_membership$pool == pool_name]
  totals <- colSums(profile_matrix[members, sample_meta$sample, drop = FALSE], na.rm = TRUE)

  data.frame(
    sample = names(totals),
    pool = pool_name,
    raw_total = as.numeric(totals),
    log_total = log2(as.numeric(totals) + 1),
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows() %>%
  left_join(sample_meta, by = "sample") %>%
  mutate(pool = factor(pool, levels = pool_order))

pool_stats <- pool_totals %>%
  group_by(pool) %>%
  group_modify(~ compare_pool(.x)) %>%
  ungroup() %>%
  mutate(
    fdr_anova = p.adjust(anova_p, method = "BH"),
    fdr_kw = p.adjust(kw_p, method = "BH"),
    fdr_tukey_hfd_hsa_vs_hfd = p.adjust(tukey_hfd_hsa_vs_hfd_p, method = "BH"),
    fdr_wilcox_hfd_hsa_vs_hfd = p.adjust(wilcox_hfd_hsa_vs_hfd_p, method = "BH")
  ) %>%
  arrange(fdr_tukey_hfd_hsa_vs_hfd, fdr_anova)

write_csv(pool_totals, file.path(output_dir, "liver_diff_lipid_pool_totals_mouse_level.csv"))
write_csv(pool_stats, file.path(output_dir, "liver_diff_lipid_pool_four_group_stats.csv"))

facet_df <- pool_stats %>%
  transmute(
    pool,
    facet_label = sprintf(
      "%s\n4-group ANOVA FDR=%s | HFD-HSA vs HFD Wilcoxon p=%s",
      pool,
      format_p(fdr_anova),
      format_p(wilcox_hfd_hsa_vs_hfd_p)
    )
  )

plot_df <- pool_totals %>%
  left_join(facet_df, by = "pool")

annotation_df <- plot_df %>%
  group_by(pool, facet_label) %>%
  summarise(
    y_max = max(log_total, na.rm = TRUE),
    y_min = min(log_total, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    pool_stats %>%
      select(pool, wilcox_hfd_hsa_vs_hfd_p),
    by = "pool"
  ) %>%
  mutate(
    y_range = pmax(y_max - y_min, 0.15),
    bracket_y = y_max + y_range * 0.12,
    label_y = y_max + y_range * 0.19,
    x_start = 3,
    x_end = 4,
    x_label = 3.5,
    label = paste0("Wilcoxon p = ", format_p(wilcox_hfd_hsa_vs_hfd_p))
  )

plot_obj <- ggplot(plot_df, aes(x = group, y = log_total, color = group, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.20, linewidth = 0.45) +
  geom_jitter(width = 0.16, size = 2.0, alpha = 0.85) +
  geom_segment(
    data = annotation_df,
    aes(x = x_start, xend = x_end, y = bracket_y, yend = bracket_y),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.45
  ) +
  geom_segment(
    data = annotation_df,
    aes(x = x_start, xend = x_start, y = bracket_y - y_range * 0.04, yend = bracket_y),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.45
  ) +
  geom_segment(
    data = annotation_df,
    aes(x = x_end, xend = x_end, y = bracket_y - y_range * 0.04, yend = bracket_y),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.45
  ) +
  geom_text(
    data = annotation_df,
    aes(x = x_label, y = label_y, label = label),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  facet_wrap(~ facet_label, scales = "free_y", ncol = 2) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  labs(
    title = "Four-group comparison of differential liver lipid pools",
    subtitle = "HFD-10-HSA vs HFD-Con is annotated with the raw Wilcoxon p value",
    x = NULL,
    y = "Total abundance (log2 sum intensity)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "#F5F5F5", color = "#D0D0D0"),
    strip.text = element_text(face = "bold", size = 10),
    axis.text.x = element_text(angle = 35, hjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(size = 10)
  )

ggsave(
  filename = file.path(output_dir, "liver_diff_lipid_pool_four_group_comparison.png"),
  plot = plot_obj,
  width = 10,
  height = 10,
  dpi = 320
)
ggsave(
  filename = file.path(output_dir, "liver_diff_lipid_pool_four_group_comparison.pdf"),
  plot = plot_obj,
  width = 10,
  height = 10
)

summary_lines <- c(
  "Input: previously selected significant liver lipid metabolites from liver_selected_significant_lipid_metabolites.csv.",
  "Pool definition follows the previous differential liver lipid heatmap annotations.",
  paste0("Unsaturated fatty-acid features included: ", sum(pool_membership$pool == "Unsaturated fatty acids")),
  paste0("Saturated fatty-acid features included: ", sum(pool_membership$pool == "Saturated fatty acids")),
  paste0("Acylcarnitine features included: ", sum(pool_membership$pool == "Acylcarnitines")),
  paste0("Phosphatidylcholine features included: ", sum(pool_membership$pool == "Phosphatidylcholines")),
  paste0("Pools with four-group ANOVA FDR < 0.05: ", sum(pool_stats$fdr_anova < 0.05, na.rm = TRUE)),
  paste0("Pools with HFD-10-HSA vs HFD Tukey FDR < 0.05: ", sum(pool_stats$fdr_tukey_hfd_hsa_vs_hfd < 0.05, na.rm = TRUE))
)
writeLines(summary_lines, con = file.path(output_dir, "analysis_summary.txt"))

message("Results saved to: ", normalizePath(output_dir))
