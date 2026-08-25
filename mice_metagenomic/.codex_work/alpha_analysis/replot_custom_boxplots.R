suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggpubr)
})

root <- normalizePath(file.path(getwd(), "../.."), mustWork = TRUE)
out_dir <- Sys.getenv(
  "OUT_DIR",
  unset = file.path(root, "outputs", "alpha_diversity")
)

alpha <- read.csv(
  file.path(out_dir, "alpha_diversity_by_sample.csv"),
  check.names = FALSE
)
pairwise <- read.csv(
  file.path(out_dir, "pairwise_treatment_by_week.csv"),
  check.names = FALSE
)

group_labels <- c(
  "ND" = "ND-Con",
  "ND+10-HSA" = "ND-10-HSA",
  "HFD" = "HFD-Con",
  "HFD+10-HSA" = "HFD-10-HSA"
)

group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)

metric_levels <- c("Observed", "Chao1", "Shannon", "Simpson")
metric_labels <- c(
  Observed = "Observed species",
  Chao1 = "Chao1 richness",
  Shannon = "Shannon index",
  Simpson = "Simpson index (1-D)"
)

alpha_long <- alpha %>%
  mutate(
    Week = factor(Week, levels = c("W1", "W4", "W8")),
    Treatment = factor(
      unname(group_labels[Treatment]),
      levels = unname(group_labels)
    )
  ) %>%
  select(sample, Subject, Week, Treatment, all_of(metric_levels)) %>%
  pivot_longer(
    cols = all_of(metric_levels),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(Metric = factor(Metric, levels = metric_levels))

metric_ranges <- alpha_long %>%
  group_by(Metric) %>%
  summarise(
    Metric_Min = min(Value),
    Metric_Max = max(Value),
    Metric_Range = max(Value) - min(Value),
    .groups = "drop"
  )

week_max <- alpha_long %>%
  group_by(Metric, Week) %>%
  summarise(Week_Max = max(Value), .groups = "drop")

annotations <- pairwise %>%
  filter(Contrast == "HFD - (HFD+10-HSA)") %>%
  mutate(
    Metric = factor(Metric, levels = metric_levels),
    Week = factor(Week, levels = c("W1", "W4", "W8"))
  ) %>%
  left_join(metric_ranges, by = "Metric") %>%
  left_join(week_max, by = c("Metric", "Week")) %>%
  mutate(
    Week_Number = as.numeric(Week),
    group1 = "HFD-Con",
    group2 = "HFD-10-HSA",
    xmin = Week_Number + 0.10,
    xmax = Week_Number + 0.30,
    y.position = Week_Max + 0.075 * Metric_Range,
    label = ifelse(
      P_adjust_BH < 0.001,
      "p(BH) < 0.001",
      paste0("p(BH) = ", formatC(P_adjust_BH, format = "f", digits = 3))
    )
  )

p <- ggplot(
  alpha_long,
  aes(x = Week, y = Value, fill = Treatment, color = Treatment)
) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    width = 0.64,
    outlier.shape = NA,
    alpha = 0.60,
    linewidth = 0.55
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.10,
      dodge.width = 0.8,
      seed = 20260716
    ),
    shape = 21,
    size = 1.65,
    stroke = 0.35,
    alpha = 0.78
  ) +
  stat_pvalue_manual(
    annotations,
    label = "label",
    xmin = "xmin",
    xmax = "xmax",
    y.position = "y.position",
    tip.length = 0.008,
    bracket.size = 0.42,
    size = 3.2,
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(metric_labels)
  ) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  labs(
    title = "Alpha diversity across treatment groups and time points",
    subtitle = paste0(
      "HFD-Con vs HFD-10-HSA: GEE estimated-marginal-mean contrasts, ",
      "Benjamini–Hochberg-adjusted p values"
    ),
    x = "Time point",
    y = NULL,
    fill = "Treatment",
    color = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "#4B5563", size = 9.8),
    strip.background = element_rect(fill = "#F3F4F6", color = "#D1D5DB"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(10, 14, 8, 10)
  )

png_path <- file.path(
  out_dir,
  "alpha_diversity_boxplots_custom_palette_HFD_pvalues.png"
)
pdf_path <- file.path(
  out_dir,
  "alpha_diversity_boxplots_custom_palette_HFD_pvalues.pdf"
)

ggsave(
  png_path,
  p,
  width = 12,
  height = 8.3,
  dpi = 300,
  bg = "white"
)
ggsave(
  pdf_path,
  p,
  width = 12,
  height = 8.3,
  device = cairo_pdf
)

write.csv(
  annotations %>%
    transmute(
      Metric,
      Week,
      Comparison = "HFD-Con vs HFD-10-HSA",
      Estimate_HFD_minus_HFD10HSA = Estimate,
      P_adjust_BH
    ),
  file.path(out_dir, "HFD_vs_HFD10HSA_pvalues.csv"),
  row.names = FALSE
)

vis_dir <- file.path(out_dir, "previews")
dir.create(vis_dir, recursive = TRUE, showWarnings = FALSE)
image_uri <- base64enc::dataURI(file = png_path, mime = "image/png")
writeLines(
  c(
    '<div id="alpha-boxplot-custom">',
    paste0(
      '  <img alt="Four-facet alpha-diversity boxplot showing ND-Con, ND-10-HSA, HFD-Con, and HFD-10-HSA at W1, W4, and W8, with BH-adjusted p values for HFD-Con versus HFD-10-HSA." src="',
      image_uri,
      '">'
    ),
    '</div>',
    '<style>',
    '#alpha-boxplot-custom { width: 100%; }',
    '#alpha-boxplot-custom img { display: block; width: 100%; height: auto; }',
    '</style>'
  ),
  file.path(
    vis_dir,
    Sys.getenv("VIS_FILE", unset = "alpha-boxplots-hfd-pvalues.html")
  )
)

cat(png_path, "\n")
