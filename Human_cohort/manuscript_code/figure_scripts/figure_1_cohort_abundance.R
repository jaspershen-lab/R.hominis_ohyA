# ==============================================================================
# Figure 1 - FINAL plotting script
# Roseburia hominis across five cohorts
#
# Input files:
#   Fig 1c_UpSet.xlsx
#   Fig 1dSuzhou.xlsx
#   Fig 1dMeta.xlsx
#   Fig 1dFBIP.xlsx
#   Fig 1dMED.xlsx
#   Fig 1dPPT.xlsx
#
# Outputs:
#   Fig 1c_UpSet.pdf
#   Suzhou_Roseburia_hominis_boxplot.pdf
#   META_Roseburia_hominis_boxplot.pdf
#   Roseburia_hominis_timepoints_plot.pdf
#   MED_Roseburia_hominis_pre_post_boxplot.pdf
#   PPT_Roseburia_hominis_pre_post_boxplot.pdf
# ==============================================================================


rm(list = ls())
gc()


# ==============================================================================
# 0. Project paths
# ==============================================================================

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
SCRIPT_DIR <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
HUMAN_COHORT_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), mustWork = TRUE)
LEGACY_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "\u56fe1R")
PORTABLE_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "data", "figure_1")
DEFAULT_DATA_DIR <- if (dir.exists(LEGACY_DATA_DIR)) LEGACY_DATA_DIR else PORTABLE_DATA_DIR
ROOT <- Sys.getenv("HUMAN_COHORT_FIGURE1_DATA_DIR", unset = DEFAULT_DATA_DIR)
ROOT <- normalizePath(ROOT, mustWork = TRUE)
OUTDIR <- file.path(HUMAN_COHORT_ROOT, "results", "figure_1")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
setwd(ROOT)


# ==============================================================================
# 1. Packages
# ==============================================================================

required_packages <- c(
  "UpSetR",
  "tidyverse",
  "readxl",
  "ggpubr",
  "rstatix"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(UpSetR)
  library(tidyverse)
  library(readxl)
  library(ggpubr)
  library(rstatix)
})


# ==============================================================================
# 2. Input-file QC
# ==============================================================================

required_files <- c(
  "Fig 1c_UpSet.xlsx",
  "Fig 1dSuzhou.xlsx",
  "Fig 1dMeta.xlsx",
  "Fig 1dFBIP.xlsx",
  "Fig 1dMED.xlsx",
  "Fig 1dPPT.xlsx"
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {

  cat("\nERROR: The following input files are missing:\n")

  print(missing_files)

  cat("\nExcel files currently present in this directory:\n")

  print(
    list.files(
      pattern = "\\.xlsx$"
    )
  )

  stop("INPUT_FILE_CHECK=FAIL")
}

cat("\n============================================\n")
cat("FIGURE 1 INPUT FILE CHECK = PASS\n")
cat("============================================\n")


# ==============================================================================
# 3. Common settings
# ==============================================================================

target_species <- "Roseburia_hominis"


# ------------------------------------------------------------------------------
# Function: identify Roseburia_hominis column
# ------------------------------------------------------------------------------

find_target_species <- function(dat, dataset_name) {

  matched_col <- grep(
    target_species,
    colnames(dat),
    value = TRUE
  )

  if (length(matched_col) == 0) {
    stop(
      paste0(
        dataset_name,
        ": Roseburia_hominis column was not found."
      )
    )
  }

  if (length(matched_col) > 1) {
    stop(
      paste0(
        dataset_name,
        ": multiple Roseburia_hominis-like columns were found: ",
        paste(matched_col, collapse = ", ")
      )
    )
  }

  matched_col
}


# ------------------------------------------------------------------------------
# Function: format P value
# ------------------------------------------------------------------------------

format_p <- function(p) {

  if (is.na(p)) {
    return("p = NA")
  }

  if (p < 0.001) {
    return("p < 0.001")
  }

  sprintf("p = %.3f", p)
}


# ==============================================================================
# FIGURE 1C
# UpSet plot
# ==============================================================================

cat("\n============================================\n")
cat("Running Figure 1C: UpSet plot\n")
cat("============================================\n")


# ------------------------------------------------------------------------------
# Read data
# ------------------------------------------------------------------------------

upset_data <- read_excel(
  "Fig 1c_UpSet.xlsx"
)


# ------------------------------------------------------------------------------
# Convert to long format
# ------------------------------------------------------------------------------

long_data <- upset_data %>%

  pivot_longer(
    cols = everything(),
    names_to = "Group",
    values_to = "Species"
  ) %>%

  filter(
    !is.na(Species),
    Species != ""
  ) %>%

  distinct(
    Group,
    Species
  )


# ------------------------------------------------------------------------------
# Convert to presence / absence matrix
# ------------------------------------------------------------------------------

upset_matrix <- long_data %>%

  mutate(
    Exists = 1
  ) %>%

  pivot_wider(
    names_from = Group,
    values_from = Exists,
    values_fill = 0
  ) %>%

  as.data.frame()


rownames(upset_matrix) <- upset_matrix$Species

upset_matrix <- upset_matrix[
  ,
  !colnames(upset_matrix) %in% "Species",
  drop = FALSE
]


# ------------------------------------------------------------------------------
# Colors
# ------------------------------------------------------------------------------

nature_purple_colors <- c(
  "META" = "#3094cc",
  "Suzhou" = "#c63733",
  "FBIP" = "#794191",
  "MED" = "#684b3b",
  "PPT" = "#df7b26"
)


# ------------------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------------------

pdf(
  file.path(OUTDIR, "Fig 1c_UpSet.pdf"),
  width = 10,
  height = 6,
  bg = "white"
)

upset(
  upset_matrix,
  sets = colnames(upset_matrix),
  order.by = "freq",
  keep.order = TRUE,

  sets.bar.color = unname(
    nature_purple_colors[
      colnames(upset_matrix)
    ]
  ),

  main.bar.color = "#8B8BD4",
  matrix.color = "black",

  line.size = 1.5,
  point.size = 3,

  text.scale = c(
    1.2,
    1,
    1,
    1,
    1.2,
    1
  ),

  mb.ratio = c(
    0.7,
    0.3
  ),

  shade.color = "#E0E0F8",
  shade.alpha = 0.2,

  number.angles = 0,
  show.numbers = "yes"
)

dev.off()


# ------------------------------------------------------------------------------
# QC
# ------------------------------------------------------------------------------

cat("\nFigure 1C data check:\n")
cat("Total species:", nrow(upset_matrix), "\n")
cat(
  "Groups:",
  paste(
    colnames(upset_matrix),
    collapse = ", "
  ),
  "\n"
)

for (group in colnames(upset_matrix)) {

  cat(
    group,
    ":",
    sum(upset_matrix[, group]),
    "\n"
  )
}

cat("Figure 1C = PASS\n")


# ==============================================================================
# FIGURE 1D
# Suzhou
# ==============================================================================

cat("\n============================================\n")
cat("Running Figure 1D: Suzhou\n")
cat("============================================\n")


data_suzhou <- read_excel(
  "Fig 1dSuzhou.xlsx"
)

matched_suzhou <- find_target_species(
  data_suzhou,
  "Suzhou"
)


data_suzhou <- data_suzhou %>%

  mutate(
    Sample = as.character(Sample),

    Group = str_trim(
      as.character(Group)
    ),

    Group = factor(
      Group,
      levels = c(
        "NGT",
        "Pre",
        "T2D"
      )
    )
  ) %>%

  select(
    Sample,
    Group,
    all_of(matched_suzhou)
  ) %>%

  mutate(
    across(
      -c(Sample, Group),
      ~ as.numeric(
        as.character(.x)
      )
    )
  ) %>%

  rename(
    abundance = all_of(
      matched_suzhou
    )
  ) %>%

  filter(
    !is.na(Group),
    !is.na(abundance)
  )


# ------------------------------------------------------------------------------
# Formal comparison:
# NGT versus prediabetes
# T2D is descriptive only
# ------------------------------------------------------------------------------

suzhou_test_data <- data_suzhou %>%

  filter(
    Group %in% c(
      "NGT",
      "Pre"
    )
  ) %>%

  droplevels()


if (
  n_distinct(
    suzhou_test_data$Group
  ) == 2
) {

  suzhou_test <- wilcox.test(
    abundance ~ Group,
    data = suzhou_test_data,
    exact = FALSE
  )

  suzhou_p <- suzhou_test$p.value

} else {

  suzhou_p <- NA_real_
}


suzhou_p_label <- format_p(
  suzhou_p
)


suzhou_y_max <- max(
  data_suzhou$abundance,
  na.rm = TRUE
)

suzhou_y_range <- diff(
  range(
    data_suzhou$abundance,
    na.rm = TRUE
  )
)

if (
  !is.finite(suzhou_y_range) ||
  suzhou_y_range == 0
) {
  suzhou_y_range <- 1
}

suzhou_y_pos <-
  suzhou_y_max +
  0.08 * suzhou_y_range


group_colors_suzhou <- c(
  "NGT" = "#9ad8c8",
  "Pre" = "#8E7CC3",
  "T2D" = "#4A235A"
)


nature_theme_crosssectional <- theme_pubr(
  border = TRUE
) +

  theme(
    panel.background = element_rect(
      fill = "white"
    ),

    axis.line = element_line(
      color = "black",
      linewidth = 0.5
    ),

    panel.grid = element_blank(),

    axis.title = element_text(
      size = 12,
      color = "black",
      face = "bold"
    ),

    axis.text = element_text(
      size = 10,
      color = "black"
    ),

    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5
    ),

    legend.position = "none",

    plot.margin = margin(
      5,
      5,
      5,
      5,
      "mm"
    )
  )


p_suzhou <- ggplot(
  data_suzhou,
  aes(
    x = Group,
    y = abundance,
    fill = Group
  )
) +

  geom_boxplot(
    width = 0.4,
    linewidth = 0.5,
    alpha = 0.8,
    outlier.shape = NA,
    color = "black"
  ) +

  geom_jitter(
    shape = 21,
    position = position_jitter(
      width = 0.10
    ),
    size = 2,
    alpha = 0.7,
    color = "black",
    stroke = 0.3
  ) +

  annotate(
    "text",
    x = 1.5,
    y = suzhou_y_pos,
    label = suzhou_p_label,
    size = 3.5,
    fontface = "bold"
  ) +

  scale_fill_manual(
    values = group_colors_suzhou
  ) +

  labs(
    x = "Group",
    y = "Raw Abundance",
    title = "Suzhou - Roseburia_hominis"
  ) +

  nature_theme_crosssectional +

  coord_cartesian(
    ylim = c(
      NA,
      suzhou_y_pos +
        0.05 * suzhou_y_range
    )
  )


ggsave(
  filename =
    file.path(OUTDIR, "Suzhou_Roseburia_hominis_boxplot.pdf"),

  plot = p_suzhou,

  width = 10,
  height = 7.5,

  units = "cm",

  device = "pdf",
  bg = "white",

  limitsize = FALSE
)


cat(
  "Suzhou NGT vs Pre Wilcoxon p =",
  format(
    suzhou_p,
    scientific = TRUE
  ),
  "\n"
)

cat("Suzhou plot = PASS\n")


# ==============================================================================
# FIGURE 1D
# MetaCardis
# ==============================================================================

cat("\n============================================\n")
cat("Running Figure 1D: MetaCardis\n")
cat("============================================\n")


data_meta <- read_excel(
  "Fig 1dMeta.xlsx"
)

matched_meta <- find_target_species(
  data_meta,
  "MetaCardis"
)


data_meta <- data_meta %>%

  mutate(
    Sample = as.character(Sample),

    Group = str_trim(
      as.character(Group)
    ),

    Group = str_to_upper(
      Group
    ),

    Group = factor(
      Group,
      levels = c(
        "HC",
        "UMMC"
      )
    )
  ) %>%

  select(
    Sample,
    Group,
    all_of(matched_meta)
  ) %>%

  mutate(
    across(
      -c(Sample, Group),
      ~ as.numeric(
        as.character(.x)
      )
    )
  ) %>%

  rename(
    abundance = all_of(
      matched_meta
    )
  ) %>%

  filter(
    !is.na(Group),
    !is.na(abundance)
  )


meta_test <- wilcox.test(
  abundance ~ Group,
  data = data_meta,
  exact = FALSE
)

meta_p <- meta_test$p.value

meta_p_label <- format_p(
  meta_p
)


meta_y_max <- max(
  data_meta$abundance,
  na.rm = TRUE
)

meta_y_range <- diff(
  range(
    data_meta$abundance,
    na.rm = TRUE
  )
)

if (
  !is.finite(meta_y_range) ||
  meta_y_range == 0
) {
  meta_y_range <- 1
}

meta_y_pos <-
  meta_y_max +
  0.08 * meta_y_range


group_colors_meta <- c(
  "HC" = "#9ad8c8",
  "UMMC" = "#8E7CC3"
)


p_meta <- ggplot(
  data_meta,
  aes(
    x = Group,
    y = abundance,
    fill = Group
  )
) +

  geom_boxplot(
    width = 0.4,
    linewidth = 0.5,
    alpha = 0.8,
    outlier.shape = NA,
    color = "black"
  ) +

  geom_jitter(
    shape = 21,
    position = position_jitter(
      width = 0.10
    ),
    size = 2,
    alpha = 0.7,
    color = "black",
    stroke = 0.3
  ) +

  annotate(
    "text",
    x = 1.5,
    y = meta_y_pos,
    label = meta_p_label,
    size = 3.5,
    fontface = "bold"
  ) +

  scale_fill_manual(
    values = group_colors_meta
  ) +

  labs(
    x = "Group",
    y = "Raw Abundance",
    title = "META - Roseburia_hominis"
  ) +

  nature_theme_crosssectional +

  coord_cartesian(
    ylim = c(
      NA,
      meta_y_pos +
        0.05 * meta_y_range
    )
  )


ggsave(
  filename =
    file.path(OUTDIR, "META_Roseburia_hominis_boxplot.pdf"),

  plot = p_meta,

  width = 8,
  height = 7.5,

  units = "cm",

  device = "pdf",
  bg = "white",

  limitsize = FALSE
)


cat(
  "MetaCardis HC vs UMMC Wilcoxon p =",
  format(
    meta_p,
    scientific = TRUE
  ),
  "\n"
)

cat("MetaCardis plot = PASS\n")


# ==============================================================================
# FIGURE 1D
# FBIP longitudinal cohort
# ==============================================================================

cat("\n============================================\n")
cat("Running Figure 1D: FBIP\n")
cat("============================================\n")


data_fbip <- read_excel(
  "Fig 1dFBIP.xlsx"
)


matched_fbip <- find_target_species(
  data_fbip,
  "FBIP"
)


data_fbip_long <- data_fbip %>%

  mutate(
    Sample = as.character(Sample),

    Group = str_trim(
      as.character(Group)
    ),

    across(
      -c(Sample, Group),
      ~ as.numeric(
        as.character(.x)
      )
    ),

    Group = factor(
      Group,
      levels = c(
        "W0",
        "W2",
        "W4",
        "W8",
        "W12",
        "W16"
      )
    )
  ) %>%

  select(
    Sample,
    Group,
    all_of(matched_fbip)
  ) %>%

  rename(
    abundance = all_of(
      matched_fbip
    )
  ) %>%

  filter(
    !is.na(Group),
    !is.na(abundance)
  )


if (
  nrow(
    data_fbip_long
  ) == 0
) {
  stop(
    "FBIP: no valid Roseburia_hominis observations."
  )
}


# ------------------------------------------------------------------------------
# Complete repeated observations for connecting lines
# ------------------------------------------------------------------------------

fbip_line_data <- data_fbip_long %>%

  group_by(
    Sample
  ) %>%

  filter(
    n() >= 2
  ) %>%

  ungroup()


# ------------------------------------------------------------------------------
# W0 vs W16 paired Wilcoxon test
# ------------------------------------------------------------------------------

fbip_pair <- data_fbip_long %>%

  filter(
    Group %in% c(
      "W0",
      "W16"
    )
  ) %>%

  select(
    Sample,
    Group,
    abundance
  ) %>%

  distinct() %>%

  pivot_wider(
    names_from = Group,
    values_from = abundance
  ) %>%

  drop_na(
    W0,
    W16
  )


if (
  nrow(fbip_pair) > 0
) {

  fbip_test <- wilcox.test(
    fbip_pair$W0,
    fbip_pair$W16,
    paired = TRUE,
    exact = FALSE
  )

  fbip_p <- fbip_test$p.value

} else {

  fbip_p <- NA_real_
}


cat(
  "FBIP W0 vs W16 paired Wilcoxon p =",
  format(
    fbip_p,
    scientific = TRUE
  ),
  "\n"
)


time_colors <- c(
  "W0" = "#8E7CC3",
  "W2" = "#C8B6D2",
  "W4" = "#E0E0F8",
  "W8" = "#9ad8c8",
  "W12" = "#32a4b4",
  "W16" = "#5f78b6"
)


nature_theme_longitudinal <- theme_pubr(
  border = TRUE
) +

  theme(
    panel.background = element_rect(
      fill = "white"
    ),

    axis.line = element_line(
      color = "black",
      linewidth = 0.5
    ),

    panel.grid = element_blank(),

    axis.title = element_text(
      size = 14,
      color = "black",
      face = "bold"
    ),

    axis.text = element_text(
      size = 12,
      color = "black"
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),

    plot.title = element_text(
      size = 16,
      color = "black",
      face = "bold",
      hjust = 0.5
    ),

    legend.position = "none",

    panel.spacing = unit(
      1.5,
      "lines"
    )
  )


p_fbip <- ggplot(
  data_fbip_long,
  aes(
    x = Group,
    y = abundance,
    fill = Group
  )
) +

  geom_line(
    data = fbip_line_data,
    aes(
      group = Sample
    ),
    color = "gray40",
    linewidth = 0.3,
    alpha = 0.5
  ) +

  geom_boxplot(
    width = 0.6,
    linewidth = 0.5,
    alpha = 0.7,
    outlier.shape = NA,
    color = "black"
  ) +

  geom_jitter(
    shape = 21,
    position = position_jitter(
      width = 0.15
    ),
    size = 2,
    alpha = 0.8,
    color = "black",
    stroke = 0.5
  ) +

  scale_fill_manual(
    values = time_colors
  ) +

  labs(
    title = "Roseburia_hominis",
    x = "Time Point",
    y = "Raw Abundance"
  ) +

  nature_theme_longitudinal +

  # Keep the original visible range,
  # but do not remove data before boxplot calculation
  coord_cartesian(
    ylim = c(
      0,
      1.5
    )
  )


ggsave(
  filename =
    file.path(OUTDIR, "Roseburia_hominis_timepoints_plot.pdf"),

  plot = p_fbip,

  width = 14,
  height = 7.5,

  units = "cm",

  device = "pdf",
  bg = "white",

  limitsize = FALSE
)


cat("FBIP plot = PASS\n")


# ==============================================================================
# FIGURE 1D
# MED and PPT
#
# IMPORTANT:
# These are TWO independent Excel files:
#
#   Fig 1dMED.xlsx
#   Fig 1dPPT.xlsx
#
# NOT:
#
#   Fig 1dMED/PPT.xlsx
# ==============================================================================


cat("\n============================================\n")
cat("Running Figure 1D: MED and PPT\n")
cat("============================================\n")


# ------------------------------------------------------------------------------
# Common function for paired Pre/Post cohorts
# ------------------------------------------------------------------------------

plot_pre_post_cohort <- function(
    input_file,
    cohort_name,
    output_file
) {

  cat(
    "\n--------------------------------------------\n"
  )

  cat(
    "Cohort:",
    cohort_name,
    "\n"
  )

  cat(
    "Input:",
    input_file,
    "\n"
  )


  # ---------------------------------------------------------------------------
  # Read Excel file
  # ---------------------------------------------------------------------------

  dat <- read_excel(
    input_file
  )


  # ---------------------------------------------------------------------------
  # Required-column check
  # ---------------------------------------------------------------------------

  if (
    !all(
      c(
        "Sample",
        "Group"
      ) %in% colnames(dat)
    )
  ) {

    stop(
      paste0(
        cohort_name,
        ": Sample and/or Group column is missing."
      )
    )
  }


  # ---------------------------------------------------------------------------
  # Find Roseburia_hominis
  # ---------------------------------------------------------------------------

  matched_col <- find_target_species(
    dat,
    cohort_name
  )

  cat(
    "Roseburia_hominis column:",
    matched_col,
    "\n"
  )


  # ---------------------------------------------------------------------------
  # Data processing
  # ---------------------------------------------------------------------------

  dat <- dat %>%

    mutate(
      Sample = as.character(
        Sample
      ),

      Group = str_trim(
        as.character(Group)
      ),

      across(
        -c(
          Sample,
          Group
        ),
        ~ as.numeric(
          as.character(.x)
        )
      )
    ) %>%

    select(
      Sample,
      Group,
      all_of(
        matched_col
      )
    ) %>%

    rename(
      abundance =
        all_of(
          matched_col
        )
    )


  # ---------------------------------------------------------------------------
  # Standardize Pre/Post labels
  # ---------------------------------------------------------------------------

  dat <- dat %>%

    mutate(
      Group = case_when(

        str_to_lower(Group) %in%
          c(
            "pre",
            "baseline",
            "before"
          ) ~ "Pre",

        str_to_lower(Group) %in%
          c(
            "post",
            "endpoint",
            "end",
            "after"
          ) ~ "Post",

        TRUE ~ Group
      ),

      Group = factor(
        Group,
        levels = c(
          "Pre",
          "Post"
        )
      )
    ) %>%

    filter(
      !is.na(Group),
      !is.na(abundance)
    )


  # ---------------------------------------------------------------------------
  # QC
  # ---------------------------------------------------------------------------

  cat(
    "Rows after filtering:",
    nrow(dat),
    "\n"
  )

  cat(
    "Group counts:\n"
  )

  print(
    table(
      dat$Group
    )
  )


  if (
    !all(
      c(
        "Pre",
        "Post"
      ) %in%
      as.character(
        unique(
          dat$Group
        )
      )
    )
  ) {

    stop(
      paste0(
        cohort_name,
        ": both Pre and Post groups were not found."
      )
    )
  }


  # ---------------------------------------------------------------------------
  # Build complete paired dataset
  # ---------------------------------------------------------------------------

  paired_dat <- dat %>%

    select(
      Sample,
      Group,
      abundance
    ) %>%

    distinct() %>%

    pivot_wider(
      names_from = Group,
      values_from = abundance
    ) %>%

    drop_na(
      Pre,
      Post
    )


  cat(
    "Complete paired participants:",
    nrow(paired_dat),
    "\n"
  )


  if (
    nrow(paired_dat) == 0
  ) {

    stop(
      paste0(
        cohort_name,
        ": no complete Pre/Post pairs were found."
      )
    )
  }


  # ---------------------------------------------------------------------------
  # Paired Wilcoxon signed-rank test
  # ---------------------------------------------------------------------------

  test_res <- wilcox.test(
    paired_dat$Pre,
    paired_dat$Post,
    paired = TRUE,
    exact = FALSE
  )

  paired_p <- test_res$p.value


  cat(
    cohort_name,
    "Pre vs Post paired Wilcoxon p =",
    format(
      paired_p,
      scientific = TRUE
    ),
    "\n"
  )


  # ---------------------------------------------------------------------------
  # Only complete paired observations are connected by lines
  # ---------------------------------------------------------------------------

  paired_ids <- paired_dat$Sample


  line_dat <- dat %>%

    filter(
      Sample %in% paired_ids
    )


  # ---------------------------------------------------------------------------
  # Colors
  # ---------------------------------------------------------------------------

  pre_post_colors <- c(
    "Pre" = "#8E7CC3",
    "Post" = "#9ad8c8"
  )


  # ---------------------------------------------------------------------------
  # Theme
  # ---------------------------------------------------------------------------

  nature_theme_prepost <- theme_pubr(
    border = TRUE
  ) +

    theme(
      panel.background = element_rect(
        fill = "white"
      ),

      axis.line = element_line(
        color = "black",
        linewidth = 0.5
      ),

      panel.grid = element_blank(),

      axis.title = element_text(
        size = 12,
        color = "black"
      ),

      axis.text = element_text(
        size = 10,
        color = "black"
      ),

      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5
      ),

      plot.title = element_text(
        size = 14,
        face = "plain",
        hjust = 0.5,
        color = "black"
      ),

      legend.position = "none",

      plot.margin = margin(
        5,
        5,
        5,
        5,
        "mm"
      )
    )


  # ---------------------------------------------------------------------------
  # Plot
  # ---------------------------------------------------------------------------

  p <- ggplot(
    dat,
    aes(
      x = Group,
      y = abundance,
      fill = Group
    )
  ) +

    geom_line(
      data = line_dat,
      aes(
        group = Sample
      ),
      color = "gray50",
      linewidth = 0.4,
      alpha = 0.6
    ) +

    geom_boxplot(
      width = 0.6,
      linewidth = 0.5,
      alpha = 0.8,
      outlier.shape = NA,
      color = "black"
    ) +

    geom_jitter(
      shape = 21,
      position = position_jitter(
        width = 0.15
      ),
      size = 2,
      alpha = 0.7,
      color = "black",
      stroke = 0.3
    ) +

    scale_fill_manual(
      values = pre_post_colors
    ) +

    labs(
      title = "Roseburia_hominis",
      x = "Time Point",
      y = "Raw Abundance"
    ) +

    nature_theme_prepost


  # ---------------------------------------------------------------------------
  # Display
  # ---------------------------------------------------------------------------

  print(p)


  # ---------------------------------------------------------------------------
  # Save
  # ---------------------------------------------------------------------------

  ggsave(
    filename = output_file,

    plot = p,

    width = 8,
    height = 7.5,

    units = "cm",

    device = "pdf",
    bg = "white",

    limitsize = FALSE
  )


  cat(
    "Output:",
    output_file,
    "\n"
  )

  cat(
    cohort_name,
    "plot = PASS\n"
  )


  invisible(
    list(
      plot = p,
      data = dat,
      paired_data = paired_dat,
      p_value = paired_p
    )
  )
}


# ==============================================================================
# MED
# ==============================================================================

MED_result <- plot_pre_post_cohort(

  input_file =
    "Fig 1dMED.xlsx",

  cohort_name =
    "MED",

  output_file =
    file.path(OUTDIR, "MED_Roseburia_hominis_pre_post_boxplot.pdf")
)


# ==============================================================================
# PPT
# ==============================================================================

PPT_result <- plot_pre_post_cohort(

  input_file =
    "Fig 1dPPT.xlsx",

  cohort_name =
    "PPT",

  output_file =
    file.path(OUTDIR, "PPT_Roseburia_hominis_pre_post_boxplot.pdf")
)


# ==============================================================================
# FINAL QC
# ==============================================================================

expected_outputs <- file.path(OUTDIR, c(
  "Fig 1c_UpSet.pdf",
  "Suzhou_Roseburia_hominis_boxplot.pdf",
  "META_Roseburia_hominis_boxplot.pdf",
  "Roseburia_hominis_timepoints_plot.pdf",
  "MED_Roseburia_hominis_pre_post_boxplot.pdf",
  "PPT_Roseburia_hominis_pre_post_boxplot.pdf"
))


output_status <- file.exists(
  expected_outputs
)


cat("\n\n")
cat("============================================================\n")
cat("FIGURE 1 FINAL OUTPUT CHECK\n")
cat("============================================================\n")

for (
  i in seq_along(
    expected_outputs
  )
) {

  cat(
    sprintf(
      "%-50s %s\n",
      expected_outputs[i],
      ifelse(
        output_status[i],
        "PASS",
        "FAIL"
      )
    )
  )
}


if (
  all(
    output_status
  )
) {

  cat(
    "\nFIGURE1_CODE_STATUS=PASS\n"
  )

} else {

  cat(
    "\nFIGURE1_CODE_STATUS=FAIL\n"
  )
}


cat("============================================================\n")
