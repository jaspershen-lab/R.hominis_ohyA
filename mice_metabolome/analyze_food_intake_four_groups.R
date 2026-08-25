#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(nlme)
  library(emmeans)
  library(ggplot2)
})

input_file <- "\u4f53\u91cd\u6570\u636e\u7edf\u8ba1.xlsx"
output_dir <- "results_food_intake_four_group_analysis"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

group_order <- c("ND-Con", "ND-10-HSA", "HFD-Con", "HFD-10-HSA")
group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)
cage_group <- c(
  `1` = "ND-Con", `2` = "ND-Con",
  `3` = "ND-10-HSA", `4` = "ND-10-HSA",
  `5` = "HFD-Con", `6` = "HFD-Con",
  `7` = "HFD-10-HSA", `8` = "HFD-10-HSA"
)

raw <- read_excel(input_file, sheet = "\u996e\u98df", col_names = FALSE)
block_rows <- c(1, 12, 24, 36, 48)
measure_cols <- c(3, 8, 13, 18)
records <- list()
measurement <- 0L

for (block_index in seq_along(block_rows)) {
  title_row <- block_rows[[block_index]]
  data_rows <- (title_row + 2):(title_row + 9)
  for (col_start in measure_cols) {
    title <- raw[[col_start]][title_row]
    if (is.na(title) || title == "") next
    measurement <- measurement + 1L
    records[[length(records) + 1L]] <- tibble(
      measurement = measurement,
      measurement_label = as.character(title),
      cage = as.integer(raw[[2]][data_rows]),
      food_added_initial_g = as.numeric(raw[[col_start]][data_rows]),
      food_added_supplement_g = as.numeric(raw[[col_start + 1]][data_rows]),
      food_remaining_g = as.numeric(raw[[col_start + 2]][data_rows]),
      actual_intake_g = as.numeric(raw[[col_start + 3]][data_rows])
    )
  }
}

food <- bind_rows(records) %>%
  mutate(
    group = factor(unname(cage_group[as.character(cage)]), levels = group_order),
    diet = factor(ifelse(grepl("^HFD", group), "HFD", "ND"), levels = c("ND", "HFD")),
    drug = factor(ifelse(grepl("10-HSA$", group), "10-HSA", "Con"), levels = c("Con", "10-HSA")),
    calculated_difference_g = food_added_initial_g + food_added_supplement_g - food_remaining_g,
    calculation_ratio = actual_intake_g / calculated_difference_g,
    time_centered = measurement - mean(unique(measurement))
  ) %>%
  arrange(group, cage, measurement)

if (nrow(food) != 8 * 18 || anyNA(food$actual_intake_g)) {
  stop("Expected 144 complete cage-level measurements (8 cages x 18 records).")
}

cage_summary <- food %>%
  group_by(group, diet, drug, cage) %>%
  summarise(
    n_records = n(),
    mean_intake_g = mean(actual_intake_g),
    sd_intake_g = sd(actual_intake_g),
    median_intake_g = median(actual_intake_g),
    min_intake_g = min(actual_intake_g),
    max_intake_g = max(actual_intake_g),
    .groups = "drop"
  )

group_summary <- cage_summary %>%
  group_by(group) %>%
  summarise(
    n_cages = n(),
    mean_of_cage_means_g = mean(mean_intake_g),
    sd_between_cages_g = sd(mean_intake_g),
    min_cage_mean_g = min(mean_intake_g),
    max_cage_mean_g = max(mean_intake_g),
    .groups = "drop"
  )

time_summary <- food %>%
  group_by(group, measurement, measurement_label) %>%
  summarise(
    n_cages = n(),
    mean_intake_g = mean(actual_intake_g),
    sd_between_cages_g = sd(actual_intake_g),
    min_cage_g = min(actual_intake_g),
    max_cage_g = max(actual_intake_g),
    .groups = "drop"
  )

# Repeated-measures model: group differences adjusted for record/time, cage is
# the experimental unit, and AR(1) models serial correlation within each cage.
mixed_group <- lme(
  actual_intake_g ~ group + factor(measurement),
  random = ~1 | cage,
  correlation = corAR1(form = ~measurement | cage),
  data = food,
  method = "REML",
  na.action = na.omit,
  control = lmeControl(opt = "optim")
)
mixed_group_anova <- as.data.frame(anova(mixed_group)) %>%
  tibble::rownames_to_column("term") %>%
  rename(
    numerator_df = numDF,
    denominator_df = denDF,
    F_value = `F-value`,
    p_value = `p-value`
  )

group_emm <- as.data.frame(emmeans(mixed_group, ~ group)) %>%
  rename(
    estimated_marginal_mean_g = emmean,
    standard_error = SE,
    lower_95_CI = lower.CL,
    upper_95_CI = upper.CL
  )
pairwise_emm <- as.data.frame(pairs(emmeans(mixed_group, ~ group), adjust = "tukey")) %>%
  rename(
    mean_difference_g = estimate,
    standard_error = SE,
    t_ratio = t.ratio,
    tukey_adjusted_p = p.value
  )

mixed_factorial <- lme(
  actual_intake_g ~ diet * drug + factor(measurement),
  random = ~1 | cage,
  correlation = corAR1(form = ~measurement | cage),
  data = food,
  method = "REML",
  na.action = na.omit,
  control = lmeControl(opt = "optim")
)
factorial_anova <- as.data.frame(anova(mixed_factorial)) %>%
  tibble::rownames_to_column("term") %>%
  rename(
    numerator_df = numDF,
    denominator_df = denDF,
    F_value = `F-value`,
    p_value = `p-value`
  )

# Exact cage-level permutation ANOVA. This intentionally reduces each cage to
# one longitudinal mean so repeated records cannot inflate the sample size.
observed_fit <- lm(mean_intake_g ~ group, data = cage_summary)
observed_F <- anova(observed_fit)$`F value`[1]
values <- cage_summary$mean_intake_g
index_set <- seq_along(values)
F_null <- numeric()
for (idx_a in combn(index_set, 2, simplify = FALSE)) {
  rem_a <- setdiff(index_set, idx_a)
  for (idx_b in combn(rem_a, 2, simplify = FALSE)) {
    rem_b <- setdiff(rem_a, idx_b)
    for (idx_c in combn(rem_b, 2, simplify = FALSE)) {
      idx_d <- setdiff(rem_b, idx_c)
      perm_group <- rep(NA_character_, length(values))
      perm_group[idx_a] <- group_order[1]
      perm_group[idx_b] <- group_order[2]
      perm_group[idx_c] <- group_order[3]
      perm_group[idx_d] <- group_order[4]
      F_null <- c(F_null, anova(lm(values ~ factor(perm_group)))$`F value`[1])
    }
  }
}
permutation_p <- mean(F_null >= observed_F - sqrt(.Machine$double.eps))
permutation_result <- tibble(
  method = "Exact cage-level permutation ANOVA on 18-record cage means",
  n_cages = nrow(cage_summary),
  cages_per_group = 2,
  observed_F = observed_F,
  number_of_label_permutations = length(F_null),
  exact_p = permutation_p
)

# Two-way cage-level ANOVA is reported as a small-n sensitivity analysis.
cage_factorial <- as.data.frame(anova(lm(mean_intake_g ~ diet * drug, data = cage_summary))) %>%
  tibble::rownames_to_column("term") %>%
  rename(
    degrees_of_freedom = Df,
    sum_sq = `Sum Sq`,
    mean_sq = `Mean Sq`,
    F_value = `F value`,
    p_value = `Pr(>F)`
  )

write_csv(food, file.path(output_dir, "food_intake_processed_long.csv"))
write_csv(cage_summary, file.path(output_dir, "food_intake_cage_summary.csv"))
write_csv(group_summary, file.path(output_dir, "food_intake_group_summary.csv"))
write_csv(time_summary, file.path(output_dir, "food_intake_time_group_summary.csv"))
write_csv(mixed_group_anova, file.path(output_dir, "food_intake_mixed_model_anova.csv"))
write_csv(group_emm, file.path(output_dir, "food_intake_mixed_model_group_estimates.csv"))
write_csv(pairwise_emm, file.path(output_dir, "food_intake_mixed_model_pairwise_tukey.csv"))
write_csv(factorial_anova, file.path(output_dir, "food_intake_mixed_model_diet_drug_anova.csv"))
write_csv(permutation_result, file.path(output_dir, "food_intake_cage_level_permutation_test.csv"))
write_csv(cage_factorial, file.path(output_dir, "food_intake_cage_level_factorial_anova.csv"))

p_time <- ggplot(food, aes(x = measurement, y = actual_intake_g, color = group)) +
  geom_line(aes(group = cage), linewidth = 0.55, alpha = 0.32) +
  geom_point(aes(group = cage), size = 1.4, alpha = 0.42) +
  geom_line(
    data = time_summary,
    aes(y = mean_intake_g, group = group),
    linewidth = 1.15
  ) +
  geom_point(
    data = time_summary,
    aes(y = mean_intake_g),
    size = 2.2
  ) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_x_continuous(breaks = seq(1, 18, by = 2), minor_breaks = NULL) +
  labs(
    title = "Food intake across 18 recording occasions",
    subtitle = "Thin lines: individual cages; thick lines: mean of two cages",
    x = "Recording occasion",
    y = "Recorded food intake (g)",
    color = "Group"
  ) +
  theme_classic(base_size = 11, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "#4A4A4A"),
    legend.position = "top",
    legend.title = element_blank()
  )

p_cage <- ggplot(cage_summary, aes(x = group, y = mean_intake_g, fill = group)) +
  geom_boxplot(width = 0.52, outlier.shape = NA, linewidth = 0.6, alpha = 0.85) +
  geom_point(
    aes(color = group),
    position = position_jitter(width = 0.06, height = 0, seed = 20260720),
    size = 3.0
  ) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  labs(
    title = "Longitudinal mean intake per cage",
    subtitle = paste0(
      "Each point is one cage (18 records); exact permutation p = ",
      sprintf("%.3f", permutation_p)
    ),
    x = NULL,
    y = "Mean recorded food intake (g)"
  ) +
  theme_classic(base_size = 11, base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "#4A4A4A"),
    axis.text.x = element_text(angle = 25, hjust = 1),
    legend.position = "none"
  )

ggsave(file.path(output_dir, "food_intake_time_course.png"), p_time, width = 10.5, height = 5.6, dpi = 320, bg = "white")
ggsave(file.path(output_dir, "food_intake_time_course.pdf"), p_time, width = 10.5, height = 5.6, device = cairo_pdf)
ggsave(file.path(output_dir, "food_intake_cage_means.png"), p_cage, width = 7.0, height = 5.5, dpi = 320, bg = "white")
ggsave(file.path(output_dir, "food_intake_cage_means.pdf"), p_cage, width = 7.0, height = 5.5, device = cairo_pdf)

summary_lines <- c(
  "Food-intake four-group analysis.",
  "Experimental unit: cage; 2 cages per group; 18 repeated records per cage.",
  "The existing actual-intake values in the workbook were used without further per-mouse or per-day conversion.",
  "Primary conservative inference: exact cage-level permutation ANOVA on each cage's 18-record mean.",
  "Supportive longitudinal inference: linear mixed-effects model with fixed group and recording occasion, random cage intercept, and AR(1) within-cage correlation.",
  "Pairwise mixed-model comparisons use Tukey multiplicity adjustment.",
  "Because there are only two independent cages per group, inferential power is limited and longitudinal mixed-model p values should be interpreted as exploratory.",
  "Diet energy density was unavailable; gram intake cannot be interpreted as caloric intake."
)
writeLines(summary_lines, file.path(output_dir, "analysis_summary.txt"))

message("Saved results to: ", output_dir)
