###############################################################################
# Figure 3 FINAL
# Roseburia hominis SNP-metabolite association analyses
#
# Panels
# -------
# 3a  Gene-POS-metabolite association network
# 3b  SNP-association counts: microbial-origin vs non-microbial-origin metabolites
# 3c  Candidate-gene ranking by number of metabolite associations
# 3d  Representative SNP-metabolite violin plots using TRUE Z-scores
#
# Figure 3e is intentionally NOT included in this script.
#
# Usage
# -----
# Run this script directly. The input directory can be overridden with
# HUMAN_COHORT_FIGURE3_DATA_DIR.
#
# All formal outputs are written to:
#   results/Figure3_FINAL/
###############################################################################


###############################################################################
# 0. Clean environment
###############################################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)


###############################################################################
# 1. Paths
###############################################################################

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
SCRIPT_DIR <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
HUMAN_COHORT_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), mustWork = TRUE)
LEGACY_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "\u56fe3R")
PORTABLE_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "data", "figure_3")
DEFAULT_DATA_DIR <- if (dir.exists(LEGACY_DATA_DIR)) LEGACY_DATA_DIR else PORTABLE_DATA_DIR

ROOT <- normalizePath(
  Sys.getenv("HUMAN_COHORT_FIGURE3_DATA_DIR", unset = DEFAULT_DATA_DIR),
  winslash = "/",
  mustWork = TRUE
)

OUTDIR <- file.path(
  HUMAN_COHORT_ROOT,
  "results",
  "figure_3"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n============================================================\n")
cat("FIGURE 3 FINAL\n")
cat("============================================================\n")
cat("ROOT   =", ROOT, "\n")
cat("OUTDIR =", OUTDIR, "\n")


###############################################################################
# 2. Packages
###############################################################################

required_packages <- c(
  "tidyverse",
  "ggplot2",
  "readxl",
  "scales",
  "ggpubr",
  "RColorBrewer",
  "effectsize",
  "coin",
  "gridExtra",
  "grid",
  "stringr",
  "patchwork"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(readxl)
  library(scales)
  library(ggpubr)
  library(RColorBrewer)
  library(effectsize)
  library(coin)
  library(gridExtra)
  library(grid)
  library(stringr)
  library(patchwork)
})


###############################################################################
# 3. Input files
###############################################################################

FIG3A_FILE <- "Fig3a_metabolite and SNP.xlsx"

FIG3D_GROUP_FILE <- "1.xlsx"
FIG3D_VCF_FILE <- "final_filtered_vcf.vcf"
FIG3D_METABOLITE_FILE <- "metabolites.csv"


###############################################################################
# 4. Input gate
###############################################################################

required_files <- c(
  FIG3A_FILE,
  FIG3D_GROUP_FILE,
  FIG3D_VCF_FILE,
  FIG3D_METABOLITE_FILE
)

missing_files <- required_files[
  !file.exists(
    file.path(
      ROOT,
      required_files
    )
  )
]

if (
  length(
    missing_files
  ) > 0
) {

  cat("\nMissing required files:\n")
  print(missing_files)

  stop(
    "FIGURE3_INPUT_GATE=FAIL"
  )
}

cat("\nFIGURE3_INPUT_GATE=PASS\n")


###############################################################################
###############################################################################
# FIGURE 3a
# Gene-POS-metabolite association network
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 3a\n")
cat("============================================================\n")


###############################################################################
# 3a-1. Data import and cleaning
###############################################################################

snp_met <- read_xlsx(
  file.path(
    ROOT,
    FIG3A_FILE
  )
) %>%

  filter(
    Bonferroni < 0.05
  ) %>%

  select(
    POS,
    SNP,
    Metabolite,
    classification
  ) %>%

  mutate(
    POS_num =
      as.numeric(
        POS
      ),

    POS_label =
      as.character(
        POS
      ),

    Gene =
      SNP,

    Metabolite =
      as.character(
        Metabolite
      ),

    Met_Class =
      case_when(
        classification ==
          "Microbial source" ~
          "Microbial Source",

        classification ==
          "Non-microbial origin" ~
          "Non-microbial Origin",

        classification ==
          "Host and Microbes" ~
          "Host and Microbes",

        TRUE ~
          classification
      )
  ) %>%

  select(
    -classification
  )


cat(
  "Bonferroni-significant SNP-metabolite rows =",
  nrow(
    snp_met
  ),
  "\n"
)

cat(
  "Unique genes =",
  n_distinct(
    snp_met$Gene
  ),
  "\n"
)

cat(
  "Unique metabolites =",
  n_distinct(
    snp_met$Metabolite
  ),
  "\n"
)


###############################################################################
# 3a-2. Metabolite nodes
###############################################################################

met_nodes <- snp_met %>%

  distinct(
    Metabolite,
    .keep_all = TRUE
  ) %>%

  arrange(
    factor(
      Met_Class,
      levels = c(
        "Microbial Source",
        "Host and Microbes",
        "Non-microbial Origin"
      )
    )
  ) %>%

  mutate(
    node_type =
      "Metabolite",

    y_pos =
      seq(
        2,
        n() * 2.5,
        by = 2.5
      )
  ) %>%

  select(
    Metabolite,
    Met_Class,
    node_type,
    y_pos
  )


###############################################################################
# 3a-3. Gene-POS nodes
###############################################################################

gene_pos_nodes <- snp_met %>%

  distinct(
    Gene,
    POS_label,
    POS_num,
    .keep_all = FALSE
  ) %>%

  arrange(
    POS_num
  ) %>%

  mutate(
    node_type =
      "Gene-POS",

    y_pos =
      seq(
        2,
        max(
          met_nodes$y_pos
        ),
        length.out = n()
      ),

    gene_color_id =
      as.factor(
        Gene
      )
  ) %>%

  select(
    Gene,
    POS_label,
    POS_num,
    node_type,
    y_pos,
    gene_color_id
  )


###############################################################################
# 3a-4. Edges
###############################################################################

edge_links <- snp_met %>%

  distinct(
    Gene,
    POS_label,
    Metabolite,
    .keep_all = TRUE
  ) %>%

  left_join(
    met_nodes %>%
      select(
        Metabolite,
        met_y = y_pos
      ),
    by = "Metabolite"
  ) %>%

  left_join(
    gene_pos_nodes %>%
      select(
        Gene,
        POS_label,
        pos_y = y_pos,
        gene_color_id
      ),
    by = c(
      "Gene",
      "POS_label"
    )
  ) %>%

  filter(
    !is.na(
      met_y
    ),
    !is.na(
      pos_y
    )
  )


###############################################################################
# 3a-5. Colors
###############################################################################

unique_genes <- unique(
  gene_pos_nodes$Gene
)

gene_palette_pool <- c(
  "#A65628",
  "#377EB8",
  "#35978F",
  "#984EA3",
  "#FF7F00",
  "#FFFF33",
  "#F781BF",
  "#999999",
  "#66C2A5",
  "#FC8D62",
  "#8DA0CB",
  "#E78AC3",
  "#A6D854",
  "#FFD92F",
  "#E5C494",
  "#B3B3B3",
  "#8C510A",
  "#BF812D",
  "#01665E",
  "#C7EAE5",
  "#DFC27D",
  "#BF9000",
  "#80CDC1",
  "#4DAF4A",
  "#E41A1C"
)

if (
  length(
    unique_genes
  ) >
  length(
    gene_palette_pool
  )
) {

  gene_palette_pool <-
    grDevices::colorRampPalette(
      gene_palette_pool
    )(
      length(
        unique_genes
      )
    )
}

gene_colors <- setNames(
  gene_palette_pool[
    seq_along(
      unique_genes
    )
  ],
  unique_genes
)

met_colors <- c(
  "Microbial Source" =
    "#D73027",

  "Host and Microbes" =
    "#FC8D59",

  "Non-microbial Origin" =
    "#4575B4"
)


###############################################################################
# 3a-6. Network plot
###############################################################################

p_3a <- ggplot() +

  geom_rect(
    data =
      gene_pos_nodes,

    aes(
      xmin = 2.05,
      xmax = 3.4,
      ymin = y_pos - 2,
      ymax = y_pos + 2,
      fill = gene_color_id
    ),

    alpha = 0.2,
    color = NA,
    inherit.aes = FALSE
  ) +

  geom_segment(
    data =
      edge_links,

    aes(
      x = 1,
      xend = 2,
      y = met_y,
      yend = pos_y,
      color = gene_color_id
    ),

    linewidth = 0.4,
    alpha = 0.7
  ) +

  geom_point(
    data =
      met_nodes,

    aes(
      x = 1,
      y = y_pos,
      fill = Met_Class
    ),

    size = 3.5,
    shape = 21,
    stroke = 0.5,
    alpha = 0.9
  ) +

  geom_point(
    data =
      gene_pos_nodes,

    aes(
      x = 2,
      y = y_pos,
      fill = gene_color_id
    ),

    size = 3.5,
    shape = 21,
    stroke = 0.5,
    alpha = 0.9
  ) +

  geom_text(
    data =
      met_nodes,

    aes(
      x = 0.9,
      y = y_pos,
      label = Metabolite
    ),

    hjust = 1,
    vjust = 0.5,
    size = 2.0,
    family = "Helvetica",
    color = "black"
  ) +

  geom_text(
    data =
      gene_pos_nodes,

    aes(
      x = 2.7,
      y = y_pos + 0.5,
      label = POS_label
    ),

    hjust = 0.5,
    vjust = 0,
    size = 2.2,
    family = "Helvetica",
    color = "black",
    fontface = "bold"
  ) +

  geom_text(
    data =
      gene_pos_nodes,

    aes(
      x = 2.7,
      y = y_pos - 0.5,
      label = Gene
    ),

    hjust = 0.5,
    vjust = 1,
    size = 1.8,
    family = "Helvetica",
    color = "black"
  ) +

  scale_x_continuous(
    limits = c(
      0.3,
      3.6
    )
  ) +

  scale_y_continuous(
    limits = c(
      0,
      max(
        met_nodes$y_pos
      ) + 3
    ),
    expand = c(
      0,
      0
    )
  ) +

  scale_color_manual(
    values =
      gene_colors,
    guide =
      "none"
  ) +

  scale_fill_manual(
    name =
      "",

    values =
      c(
        met_colors,
        gene_colors
      ),

    breaks =
      c(
        names(
          met_colors
        ),
        unique(
          gene_pos_nodes$gene_color_id
        )
      ),

    labels =
      c(
        "Microbial Source",
        "Host and Microbes",
        "Non-microbial Origin",
        unique_genes
      )
  ) +

  coord_cartesian(
    ylim = c(
      0,
      max(
        met_nodes$y_pos
      ) + 3
    ),
    clip = "off"
  ) +

  theme_void() +

  theme(
    legend.position =
      "bottom",

    legend.box =
      "horizontal",

    legend.text =
      element_text(
        size = 8,
        family = "Helvetica"
      ),

    legend.title =
      element_text(
        size = 10,
        family = "Helvetica",
        face = "bold"
      ),

    plot.margin =
      margin(
        2,
        4,
        2,
        2,
        "cm"
      ),

    plot.background =
      element_rect(
        fill = "white",
        color = NA
      ),

    plot.title =
      element_blank()
  ) +

  guides(
    fill =
      guide_legend(
        nrow = 3,
        byrow = TRUE,
        override.aes =
          list(
            size = 3
          )
      )
  ) +

  labs(
    x = NULL,
    y = NULL
  )


ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure3a_Gene_POS_Metabolite_Network.pdf"
    ),

  plot =
    p_3a,

  width = 20,
  height = 22,
  units = "cm",

  device =
    cairo_pdf,

  bg =
    "white"
)


write_csv(
  snp_met,
  file.path(
    OUTDIR,
    "Figure3a_Bonferroni_significant_SNP_metabolite_pairs.csv"
  )
)

cat(
  "Figure3a = PASS\n"
)


###############################################################################
###############################################################################
# FIGURE 3b
# Microbial-origin vs non-microbial-origin metabolites
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 3b\n")
cat("============================================================\n")


###############################################################################
# 3b-1. Frozen data
###############################################################################

microbial_df <- tibble(
  metab_name = c(
    "3,5-dichloro-2,6-dihydroxybenzoic acid",
    "cinnamoylglycine",
    "3-phenylpropionate (hydrocinnamate)",
    "arabonate/xylonate",
    "1H-indole-7-acetic acid",
    "N2,N5-diacetylornithine"
  ),

  snp_pairs = c(
    3,
    11,
    8,
    1,
    1,
    1
  ),

  category =
    "Microbial Origin"
)


non_microbial_df <- tibble(
  metab_name = c(
    "palmitoyl ethanolamide",
    "3-bromo-5-chloro-2,6-dihydroxybenzoic acid*",
    "perfluorohexanesulfonate (PFHxS)",
    "trigonelline (N'-methylnicotinate)",
    "trans-3,4-methyleneheptanoate",
    "2-acetamidophenol sulfate",
    "glycoursodeoxycholic acid sulfate (1)",
    "benzoylcarnitine*",
    "catechol sulfate",
    "4-hydroxycoumarin",
    "metabolonic lactone sulfate",
    "5alpha-androstan-3alpha,17beta-diol monosulfate (1)",
    "1-(1-enyl-stearoyl)-GPE (P-18:0)*",
    "4-hydroxyglutamate",
    "dimethyl sulfone",
    "1-methyladenosine",
    "sphinganine-1-phosphate",
    "1-oleoyl-2-docosahexaenoyl-GPC (18:1/22:6)*",
    "3-methyl-2-oxobutyrate",
    "glucuronide of piperine metabolite C17H21NO3 (5)*",
    "N-stearoyl-sphinganine (d18:0/18:0)*",
    "proline",
    "1-(1-enyl-palmitoyl)-2-oleoyl-GPC (P-16:0/18:1)*"
  ),

  snp_pairs = c(
    1,
    2,
    3,
    1,
    1,
    1,
    1,
    1,
    1,
    4,
    3,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    3,
    1,
    1,
    1
  ),

  category =
    "Non-microbial Origin"
)


raw_data_3b <- bind_rows(
  microbial_df,
  non_microbial_df
) %>%

  mutate(
    category =
      factor(
        category,
        levels = c(
          "Microbial Origin",
          "Non-microbial Origin"
        )
      )
  )


###############################################################################
# 3b-2. Statistics
###############################################################################

mw_test <- coin::wilcox_test(
  snp_pairs ~ category,
  data =
    raw_data_3b,
  distribution =
    "exact"
)

p_val_3b <- coin::pvalue(
  mw_test
)

z_val_3b <- as.numeric(
  coin::statistic(
    mw_test,
    type = "standardized"
  )
)

cliff_delta_3b <- effectsize::cliffs_delta(
  snp_pairs ~ category,
  data =
    raw_data_3b
)

eff_size_3b <- as.numeric(
  cliff_delta_3b$estimate
)

eff_ci_low_3b <- as.numeric(
  cliff_delta_3b$CI_low
)

eff_ci_high_3b <- as.numeric(
  cliff_delta_3b$CI_high
)


desc_stats_3b <- raw_data_3b %>%

  group_by(
    category
  ) %>%

  summarise(
    n =
      n(),

    mean =
      mean(
        snp_pairs
      ),

    median =
      median(
        snp_pairs
      ),

    q25 =
      quantile(
        snp_pairs,
        0.25
      ),

    q75 =
      quantile(
        snp_pairs,
        0.75
      ),

    .groups =
      "drop"
  )


cat(
  "Figure3b P =",
  format(
    p_val_3b,
    scientific = TRUE
  ),
  "\n"
)

print(
  desc_stats_3b
)


sig_label_3b <- case_when(
  p_val_3b < 0.001 ~ "***",
  p_val_3b < 0.01 ~ "**",
  p_val_3b < 0.05 ~ "*",
  TRUE ~ "ns"
)


###############################################################################
# 3b-3. Plot
###############################################################################

color_pal_3b <- c(
  "Microbial Origin" =
    "#66c2a5",

  "Non-microbial Origin" =
    "#8da0cb"
)


nature_theme_3b <- theme_bw() +

  theme(
    panel.border =
      element_rect(
        linewidth = 0.6,
        color = "black",
        fill = NA
      ),

    panel.grid =
      element_blank(),

    axis.line =
      element_line(
        linewidth = 0.6,
        color = "black"
      ),

    axis.ticks =
      element_line(
        linewidth = 0.6,
        color = "black"
      ),

    axis.ticks.length =
      unit(
        1,
        "mm"
      ),

    axis.text =
      element_text(
        size = 10,
        color = "black",
        family = "Arial"
      ),

    axis.title =
      element_text(
        size = 12,
        color = "black",
        family = "Arial",
        face = "bold"
      ),

    plot.title =
      element_blank(),

    legend.position =
      "top",

    legend.title =
      element_blank(),

    legend.text =
      element_text(
        size = 10,
        family = "Arial"
      ),

    legend.background =
      element_blank(),

    legend.key =
      element_blank(),

    plot.margin =
      margin(
        0.5,
        0.5,
        0.5,
        0.5,
        "cm"
      ),

    plot.background =
      element_rect(
        fill = "white",
        color = NA
      )
  )


p_3b <- ggplot(
  raw_data_3b,
  aes(
    x = category,
    y = snp_pairs,
    fill = category
  )
) +

  geom_boxplot(
    width = 0.5,
    linewidth = 0.6,
    color = "black",
    alpha = 0.8,
    outlier.shape = NA
  ) +

  geom_jitter(
    width = 0.15,
    size = 2,
    color = "black",
    alpha = 0.7
  ) +

  stat_summary(
    fun = mean,
    geom = "point",
    shape = 21,
    size = 3,
    fill = "white",
    color = "black",
    stroke = 0.6
  ) +

  annotate(
    "text",
    x = 1.5,
    y =
      max(
        raw_data_3b$snp_pairs
      ) + 0.5,
    label =
      sig_label_3b,
    size = 6,
    family = "Arial"
  ) +

  geom_text(
    data =
      desc_stats_3b,

    aes(
      x = category,
      y = mean + 1,
      label =
        sprintf(
          "Mean: %.2f",
          mean
        )
    ),

    size = 3.5,
    color = "black",
    family = "Arial"
  ) +

  labs(
    x = NULL,
    y =
      "Number of SNP pairs per metabolite"
  ) +

  scale_fill_manual(
    values =
      color_pal_3b
  ) +

  scale_y_continuous(
    expand = c(
      0,
      0
    ),

    limits = c(
      0,
      max(
        raw_data_3b$snp_pairs
      ) + 2
    ),

    breaks =
      seq(
        0,
        max(
          raw_data_3b$snp_pairs
        ) + 2,
        2
      )
  ) +

  nature_theme_3b


ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure3b_Metabolite_SNP_Distribution.pdf"
    ),

  plot =
    p_3b,

  width = 8,
  height = 8,
  units = "cm",

  device =
    cairo_pdf,

  bg =
    "white"
)


write_csv(
  desc_stats_3b,
  file.path(
    OUTDIR,
    "Figure3b_descriptive_statistics.csv"
  )
)


write_lines(
  c(
    paste0(
      "Mann_Whitney_Z=",
      sprintf(
        "%.6f",
        z_val_3b
      )
    ),

    paste0(
      "P_value=",
      format(
        p_val_3b,
        scientific = TRUE
      )
    ),

    paste0(
      "Cliffs_delta=",
      sprintf(
        "%.6f",
        eff_size_3b
      )
    ),

    paste0(
      "Cliffs_delta_CI_low=",
      sprintf(
        "%.6f",
        eff_ci_low_3b
      )
    ),

    paste0(
      "Cliffs_delta_CI_high=",
      sprintf(
        "%.6f",
        eff_ci_high_3b
      )
    )
  ),

  file.path(
    OUTDIR,
    "Figure3b_statistics.txt"
  )
)

cat(
  "Figure3b = PASS\n"
)


###############################################################################
###############################################################################
# FIGURE 3c
# Five candidate genes
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 3c\n")
cat("============================================================\n")


plot_data_3c <- data.frame(
  gene = c(
    "FYB86_RS02425",
    "FYB86_RS05885",
    "FYB86_RS02490",
    "FYB86_RS03830",
    "FYB86_RS08375"
  ),

  count = c(
    42,
    21,
    14,
    11,
    3
  )
) %>%

  arrange(
    desc(
      count
    )
  ) %>%

  mutate(
    gene =
      factor(
        gene,
        levels =
          gene
      )
  )


plot_colors_3c <- c(
  "#BFD8F3",
  "#66A3D2",
  "#337AB7",
  "#286090",
  "#1A4060"
)


p_3c <- ggplot(
  plot_data_3c,
  aes(
    x = gene,
    y = count
  )
) +

  geom_col(
    fill =
      plot_colors_3c
  ) +

  labs(
    x = NULL,
    y =
      "Number of metabolite pairs per gene"
  ) +

  theme_bw() +

  theme(
    axis.text.x =
      element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),

    plot.title =
      element_blank(),

    panel.border =
      element_rect(
        color = "black",
        linewidth = 1,
        fill = NA
      ),

    panel.grid.major =
      element_blank(),

    panel.grid.minor =
      element_blank()
  )


ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure3c_metabolite_gene_sorted.pdf"
    ),

  plot =
    p_3c,

  width = 8,
  height = 8,
  units = "in",

  device =
    cairo_pdf,

  bg =
    "white"
)


write_csv(
  plot_data_3c %>%
    mutate(
      gene =
        as.character(
          gene
        )
    ),

  file.path(
    OUTDIR,
    "Figure3c_gene_counts.csv"
  )
)

cat(
  "Figure3c = PASS\n"
)


###############################################################################
###############################################################################
# FIGURE 3d
# SNP-metabolite violin plots
# TRUE Z-score corrected FINAL
#
# IMPORTANT
# ---------
# This panel preserves the verified genotype/sample-matching logic.
#
# Visualization scale:
#
#       Z = (x - mean) / SD
#
# No rank normalization.
# No qnorm.
# No median centering.
# No pmax/pmin data truncation.
#
# Statistics remain on ORIGINAL metabolite values.
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 3d\n")
cat("============================================================\n")


###############################################################################
# 3d-1. Inputs and outputs
###############################################################################

group_file <- file.path(
  ROOT,
  FIG3D_GROUP_FILE
)

vcf_file <- file.path(
  ROOT,
  FIG3D_VCF_FILE
)

metabolite_file <- file.path(
  ROOT,
  FIG3D_METABOLITE_FILE
)


output_pdf_3d <- file.path(
  OUTDIR,
  "Figure3d_TRUE_Zscore_FINAL.pdf"
)

output_png_3d <- file.path(
  OUTDIR,
  "Figure3d_TRUE_Zscore_FINAL_600dpi.png"
)

output_data_3d <- file.path(
  OUTDIR,
  "Figure3d_TRUE_Zscore_plot_data_FINAL.tsv"
)

output_qc_3d <- file.path(
  OUTDIR,
  "Figure3d_TRUE_Zscore_QC_FINAL.tsv"
)

output_reference_3d <- file.path(
  OUTDIR,
  "Figure3d_TRUE_Zscore_reference_FINAL.tsv"
)


###############################################################################
# 3d-2. Target pairs
###############################################################################

target_pairs_3d <- tibble(
  POS = c(
    518898,
    519652,
    518847,
    519652,
    518898,
    518847
  ),

  metabolite = c(
    "hippurate",
    "isoleucine",
    "cinnamoylglycine",
    "isoursodeoxycholate",
    "p-cresol sulfate",
    "isoursodeoxycholate sulfate (1)"
  )
)

target_pos_list_3d <- unique(
  target_pairs_3d$POS
)


###############################################################################
# 3d-3. Colors and theme
###############################################################################

advanced_pal_3d <- c(
  "0/0" = "#2E8B57",
  "0/1" = "#FF8C00",
  "1/1" = "#6A5ACD"
)


advanced_theme_3d <- theme_bw() +

  theme(
    panel.border =
      element_rect(
        linewidth = 0.7,
        color = "black",
        fill = NA
      ),

    panel.grid.major =
      element_line(
        linewidth = 0.20,
        color = "grey90"
      ),

    panel.grid.minor =
      element_blank(),

    axis.line =
      element_blank(),

    axis.ticks =
      element_line(
        linewidth = 0.5,
        color = "black"
      ),

    axis.text =
      element_text(
        size = 9,
        color = "black"
      ),

    axis.title =
      element_text(
        size = 10,
        color = "black"
      ),

    plot.title =
      element_blank(),

    legend.position =
      "none",

    plot.margin =
      margin(
        0.25,
        0.25,
        0.25,
        0.25,
        "cm"
      ),

    plot.background =
      element_blank()
  )


###############################################################################
# 3d-4. Sample-name standardization
###############################################################################

standardize_sample_name_3d <- function(name) {

  sapply(
    name,

    function(x) {

      if (
        is.na(
          x
        )
      ) {
        return(
          NA_character_
        )
      }

      x <- as.character(
        x
      )

      x <- str_trim(
        x
      )

      x <- str_remove_all(
        x,
        '"'
      )


      pattern1 <-
        "(.+)-clean\\.bam_\\1-clean\\.bam$"

      if (
        str_detect(
          x,
          pattern1
        )
      ) {

        x <- str_replace(
          x,
          pattern1,
          "\\1-clean.bam"
        )
      }


      pattern2 <-
        "(.+)\\.clean\\.bam_\\1-clean\\.bam$"

      if (
        str_detect(
          x,
          pattern2
        )
      ) {

        x <- str_replace(
          x,
          pattern2,
          "\\1-clean.bam"
        )
      }


      pattern3 <-
        "(.+)\\.clean\\.bam_\\1\\.clean\\.bam$"

      if (
        str_detect(
          x,
          pattern3
        )
      ) {

        x <- str_replace(
          x,
          pattern3,
          "\\1-clean.bam"
        )
      }


      x <- str_replace_all(
        x,
        "\\.clean\\.bam",
        "-clean.bam"
      )

      x
    },

    USE.NAMES = FALSE
  )
}


###############################################################################
# 3d-5. Metabolite matcher
###############################################################################

match_metabolite_3d <- function(
    target_name,
    metab_cols
) {

  target_clean <- target_name %>%

    str_remove_all(
      "[\\(\\)\\s\\-\\.'\\*]"
    ) %>%

    str_to_lower()


  metab_cols_clean <- metab_cols %>%

    str_remove_all(
      "[\\.\\_\\(\\)\\s\\-\\*']"
    ) %>%

    str_to_lower()


  match_idx <- which(
    metab_cols_clean ==
      target_clean
  )

  if (
    length(
      match_idx
    ) > 0
  ) {

    return(
      metab_cols[
        match_idx[1]
      ]
    )
  }


  match_idx <- which(
    str_detect(
      metab_cols_clean,
      fixed(
        target_clean
      )
    )
  )

  if (
    length(
      match_idx
    ) > 0
  ) {

    return(
      metab_cols[
        match_idx[1]
      ]
    )
  }


  NA_character_
}


###############################################################################
# 3d-6. Group file
###############################################################################

cat(
  "\nREAD GROUP FILE\n"
)

group_df_3d <- read_excel(
  group_file
) %>%

  rename(
    sample_raw =
      contains(
        "sample",
        ignore.case = TRUE
      ),

    group =
      contains(
        "group",
        ignore.case = TRUE
      )
  ) %>%

  mutate(
    sample_raw =
      as.character(
        sample_raw
      ),

    group =
      as.character(
        group
      )
  ) %>%

  filter(
    !is.na(
      sample_raw
    ),
    !is.na(
      group
    )
  ) %>%

  mutate(
    sample_std =
      standardize_sample_name_3d(
        sample_raw
      )
  )


all_samples_3d <- unique(
  group_df_3d$sample_std
)

cat(
  "Group samples =",
  length(
    all_samples_3d
  ),
  "\n"
)


###############################################################################
# 3d-7. VCF
###############################################################################

cat(
  "\nREAD VCF\n"
)

vcf_lines_3d <- readLines(
  vcf_file,
  n = 100
)

chrom_line_3d <- vcf_lines_3d[
  str_detect(
    vcf_lines_3d,
    "^#CHROM"
  )
][1]

if (
  is.na(
    chrom_line_3d
  )
) {

  stop(
    "Figure3d: VCF #CHROM line not found."
  )
}


vcf_header_3d <- chrom_line_3d %>%

  str_remove(
    "^#"
  ) %>%

  str_split(
    "\t"
  ) %>%

  unlist()


vcf_data_3d <- read.delim(
  vcf_file,
  comment.char = "#",
  header = FALSE,
  sep = "\t",
  col.names = vcf_header_3d,
  fill = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


vcf_fixed_cols_3d <- c(
  "CHROM",
  "POS",
  "ID",
  "REF",
  "ALT",
  "QUAL",
  "FILTER",
  "INFO",
  "FORMAT"
)


vcf_sample_cols_raw_3d <- setdiff(
  colnames(
    vcf_data_3d
  ),
  vcf_fixed_cols_3d
)


vcf_sample_cols_std_3d <-
  standardize_sample_name_3d(
    vcf_sample_cols_raw_3d
  )


if (
  any(
    duplicated(
      vcf_sample_cols_std_3d
    )
  )
) {

  stop(
    "Figure3d: duplicated standardized VCF sample names detected."
  )
}


colnames(
  vcf_data_3d
)[
  10:ncol(
    vcf_data_3d
  )
] <- vcf_sample_cols_std_3d


vcf_sample_cols_3d <-
  vcf_sample_cols_std_3d


vcf_data_3d$POS <-
  as.numeric(
    vcf_data_3d$POS
  )


cat(
  "VCF sample columns =",
  length(
    vcf_sample_cols_3d
  ),
  "\n"
)


###############################################################################
# 3d-8. Raw genotype QC
###############################################################################

for (
  current_pos in
  target_pos_list_3d
) {

  current_row <- vcf_data_3d %>%

    filter(
      POS ==
        current_pos
    )


  if (
    nrow(
      current_row
    ) !=
    1
  ) {

    stop(
      paste0(
        "Figure3d: VCF has ",
        nrow(
          current_row
        ),
        " rows for SNP ",
        current_pos
      )
    )
  }


  current_gt <- current_row %>%

    select(
      all_of(
        vcf_sample_cols_3d
      )
    ) %>%

    pivot_longer(
      cols =
        everything(),

      names_to =
        "sample_std",

      values_to =
        "genotype"
    )


  cat(
    "\nSNP ",
    current_pos,
    " raw genotype counts:\n",
    sep = ""
  )

  print(
    table(
      current_gt$genotype,
      useNA =
        "ifany"
    )
  )
}


###############################################################################
# 3d-9. Metabolite table
###############################################################################

cat(
  "\nREAD METABOLITE FILE\n"
)


first_line_3d <- readLines(
  metabolite_file,
  n = 1
)

has_comma_3d <- str_detect(
  first_line_3d,
  ","
)

has_tab_3d <- str_detect(
  first_line_3d,
  "\t"
)


if (
  has_comma_3d &&
  !has_tab_3d
) {

  sep_char_3d <- ","

} else if (
  has_tab_3d &&
  !has_comma_3d
) {

  sep_char_3d <- "\t"

} else {

  comma_count_3d <- str_count(
    first_line_3d,
    ","
  )

  tab_count_3d <- str_count(
    first_line_3d,
    "\t"
  )

  sep_char_3d <- ifelse(
    comma_count_3d >
      tab_count_3d,
    ",",
    "\t"
  )
}


metab_df_3d <- read.delim(
  metabolite_file,
  sep = sep_char_3d,
  header = TRUE,
  stringsAsFactors = FALSE,
  na.strings = c(
    "NA",
    "",
    "N/A"
  ),
  check.names = FALSE
)


sample_col_candidates_3d <- c(
  "sample",
  "Sample",
  "SAMPLE",
  "ID",
  "Id",
  "iid",
  "IID"
)


sample_col_found_3d <- NULL


for (
  current_col in
  sample_col_candidates_3d
) {

  if (
    current_col %in%
    colnames(
      metab_df_3d
    )
  ) {

    sample_col_found_3d <-
      current_col

    break
  }
}


if (
  is.null(
    sample_col_found_3d
  )
) {

  sample_col_found_3d <-
    colnames(
      metab_df_3d
    )[1]
}


metab_df_clean_3d <- metab_df_3d %>%

  rename(
    sample_raw =
      all_of(
        sample_col_found_3d
      )
  ) %>%

  mutate(
    sample_raw =
      as.character(
        sample_raw
      ),

    sample_std =
      standardize_sample_name_3d(
        sample_raw
      )
  ) %>%

  filter(
    !is.na(
      sample_std
    )
  ) %>%

  distinct(
    sample_std,
    .keep_all = TRUE
  ) %>%

  select(
    -sample_raw
  )


metab_cols_3d <- colnames(
  metab_df_clean_3d
)

metab_cols_3d <- metab_cols_3d[
  metab_cols_3d !=
    "sample_std"
]


###############################################################################
# 3d-10. Common samples
###############################################################################

common_samples_3d <- intersect(
  all_samples_3d,
  intersect(
    metab_df_clean_3d$sample_std,
    vcf_sample_cols_3d
  )
)


cat(
  "\nCommon samples =",
  length(
    common_samples_3d
  ),
  "\n"
)


if (
  length(
    common_samples_3d
  ) ==
  0
) {

  stop(
    "Figure3d: no common samples."
  )
}


###############################################################################
# 3d-11. Match metabolite columns
###############################################################################

metabolite_map_3d <- tibble(
  metabolite =
    unique(
      target_pairs_3d$metabolite
    )
)


metabolite_map_3d$matched_column <-
  vapply(
    metabolite_map_3d$metabolite,

    FUN = function(x) {

      match_metabolite_3d(
        x,
        metab_cols_3d
      )
    },

    FUN.VALUE =
      character(1)
  )


print(
  metabolite_map_3d
)


if (
  any(
    is.na(
      metabolite_map_3d$matched_column
    )
  )
) {

  stop(
    "Figure3d: one or more target metabolites could not be matched."
  )
}


###############################################################################
# 3d-12. TRUE Z-score reference
#
# For each metabolite:
#
#       Z = (x - mean) / SD
#
# mean and SD are calculated across ALL common samples.
# NOT separately by genotype.
###############################################################################

zscore_reference_list_3d <- list()
reference_parameter_list_3d <- list()


for (
  current_metab in
  metabolite_map_3d$metabolite
) {

  matched_col <-
    metabolite_map_3d$matched_column[
      metabolite_map_3d$metabolite ==
        current_metab
    ][1]


  reference_df <- metab_df_clean_3d %>%

    filter(
      sample_std %in%
        common_samples_3d
    ) %>%

    transmute(
      sample_std =
        sample_std,

      metabolite =
        current_metab,

      metabolite_raw =
        suppressWarnings(
          as.numeric(
            .data[[
              matched_col
            ]]
          )
        )
    ) %>%

    filter(
      !is.na(
        metabolite_raw
      )
    )


  reference_mean <-
    mean(
      reference_df$metabolite_raw,
      na.rm = TRUE
    )


  reference_sd <-
    sd(
      reference_df$metabolite_raw,
      na.rm = TRUE
    )


  if (
    !is.finite(
      reference_sd
    ) ||
    reference_sd <=
      0
  ) {

    stop(
      paste0(
        "Figure3d: invalid SD for ",
        current_metab
      )
    )
  }


  reference_df <- reference_df %>%

    mutate(
      zscore =
        (
          metabolite_raw -
            reference_mean
        ) /
        reference_sd
    )


  zscore_reference_list_3d[[
    current_metab
  ]] <- reference_df


  reference_parameter_list_3d[[
    current_metab
  ]] <- tibble(
    metabolite =
      current_metab,

    reference_n =
      nrow(
        reference_df
      ),

    reference_mean =
      reference_mean,

    reference_sd =
      reference_sd,

    z_mean =
      mean(
        reference_df$zscore
      ),

    z_sd =
      sd(
        reference_df$zscore
      ),

    z_min =
      min(
        reference_df$zscore
      ),

    z_max =
      max(
        reference_df$zscore
      )
  )
}


reference_parameters_3d <-
  bind_rows(
    reference_parameter_list_3d
  )


write.table(
  reference_parameters_3d,
  output_reference_3d,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


###############################################################################
# 3d-13. Extract pair data and statistics
###############################################################################

plot_data_list_3d <- list()
qc_list_3d <- list()


for (
  i in
  seq_len(
    nrow(
      target_pairs_3d
    )
  )
) {

  current_pos <-
    target_pairs_3d$POS[i]

  current_metab <-
    target_pairs_3d$metabolite[i]


  cat(
    "\nPAIR ",
    i,
    ": SNP ",
    current_pos,
    " × ",
    current_metab,
    "\n",
    sep = ""
  )


  current_vcf_row <- vcf_data_3d %>%

    filter(
      POS ==
        current_pos
    )


  if (
    nrow(
      current_vcf_row
    ) !=
    1
  ) {

    stop(
      paste0(
        "Figure3d: SNP ",
        current_pos,
        " does not have exactly one VCF row."
      )
    )
  }


  ref_allele <-
    as.character(
      current_vcf_row$REF[1]
    )

  alt_allele <-
    as.character(
      current_vcf_row$ALT[1]
    )


  snp_data <- current_vcf_row %>%

    select(
      all_of(
        c(
          "POS",
          vcf_sample_cols_3d
        )
      )
    ) %>%

    pivot_longer(
      cols =
        -POS,

      names_to =
        "sample_std",

      values_to =
        "genotype"
    ) %>%

    filter(
      sample_std %in%
        common_samples_3d,

      genotype %in%
        c(
          "0/0",
          "0/1",
          "1/1"
        )
    )


  if (
    n_distinct(
      snp_data$genotype
    ) <
    2
  ) {

    stop(
      paste0(
        "Figure3d: SNP ",
        current_pos,
        " has fewer than two genotype groups before metabolite join."
      )
    )
  }


  current_zref <-
    zscore_reference_list_3d[[
      current_metab
    ]]


  current_data <- current_zref %>%

    inner_join(
      snp_data,
      by =
        "sample_std"
    ) %>%

    filter(
      !is.na(
        metabolite_raw
      ),

      !is.na(
        zscore
      ),

      !is.na(
        genotype
      )
    )


  if (
    n_distinct(
      current_data$genotype
    ) <
    2
  ) {

    stop(
      paste0(
        "Figure3d: SNP ",
        current_pos,
        " has fewer than two genotype groups after metabolite join."
      )
    )
  }


  genotype_levels <- c(
    "0/0",
    "0/1",
    "1/1"
  )

  genotype_levels <-
    genotype_levels[
      genotype_levels %in%
        unique(
          current_data$genotype
        )
    ]


  current_data <- current_data %>%

    mutate(
      genotype =
        factor(
          genotype,
          levels =
            genotype_levels
        )
    )


  current_data <- current_data %>%

    mutate(
      genotype_display =
        case_when(
          genotype ==
            "0/0" ~
            ref_allele,

          genotype ==
            "1/1" ~
            alt_allele,

          genotype ==
            "0/1" ~
            paste0(
              ref_allele,
              "/",
              alt_allele
            ),

          TRUE ~
            as.character(
              genotype
            )
        )
    )


  display_levels <- character(
    0
  )

  if (
    "0/0" %in%
    genotype_levels
  ) {

    display_levels <-
      c(
        display_levels,
        ref_allele
      )
  }

  if (
    "0/1" %in%
    genotype_levels
  ) {

    display_levels <-
      c(
        display_levels,
        paste0(
          ref_allele,
          "/",
          alt_allele
        )
      )
  }

  if (
    "1/1" %in%
    genotype_levels
  ) {

    display_levels <-
      c(
        display_levels,
        alt_allele
      )
  }


  current_data$genotype_display <-
    factor(
      current_data$genotype_display,
      levels =
        display_levels
    )


  # Statistics are deliberately calculated on ORIGINAL metabolite values.
  kw_test <-
    kruskal.test(
      metabolite_raw ~
        genotype,
      data =
        current_data
    )


  p_value <-
    kw_test$p.value


  if (
    p_value <
    0.0001
  ) {

    p_label <-
      "P < 0.0001"

  } else {

    p_label <-
      paste0(
        "P = ",
        sprintf(
          "%.4f",
          p_value
        )
      )
  }


  current_data <- current_data %>%

    mutate(
      pair_index =
        i,

      POS =
        current_pos,

      REF =
        ref_allele,

      ALT =
        alt_allele,

      p_value =
        p_value,

      p_label =
        p_label
    )


  plot_data_list_3d[[
    i
  ]] <-
    current_data


  qc_list_3d[[
    i
  ]] <- current_data %>%

    group_by(
      pair_index,
      POS,
      metabolite,
      REF,
      ALT,
      genotype,
      genotype_display
    ) %>%

    summarise(
      n =
        n(),

      raw_mean =
        mean(
          metabolite_raw
        ),

      raw_median =
        median(
          metabolite_raw
        ),

      z_mean =
        mean(
          zscore
        ),

      z_median =
        median(
          zscore
        ),

      z_min =
        min(
          zscore
        ),

      z_max =
        max(
          zscore
        ),

      negative_z_n =
        sum(
          zscore <
            0
        ),

      zero_z_n =
        sum(
          abs(
            zscore
          ) <
            1e-12
        ),

      positive_z_n =
        sum(
          zscore >
            0
        ),

      p_value =
        first(
          p_value
        ),

      .groups =
        "drop"
    )
}


###############################################################################
# 3d-14. Combine and save tables
###############################################################################

all_plot_data_3d <-
  bind_rows(
    plot_data_list_3d
  )

all_qc_3d <-
  bind_rows(
    qc_list_3d
  )


write.table(
  all_plot_data_3d,
  output_data_3d,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


write.table(
  all_qc_3d,
  output_qc_3d,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


###############################################################################
# 3d-15. SNP518847 sulfate critical QC
###############################################################################

critical_data_3d <-
  all_plot_data_3d %>%

  filter(
    POS ==
      518847,

    metabolite ==
      "isoursodeoxycholate sulfate (1)"
  )


critical_summary_3d <-
  critical_data_3d %>%

  group_by(
    genotype,
    genotype_display
  ) %>%

  summarise(
    n =
      n(),

    z_min =
      min(
        zscore
      ),

    z_median =
      median(
        zscore
      ),

    z_max =
      max(
        zscore
      ),

    negative_z =
      sum(
        zscore <
          0
      ),

    positive_z =
      sum(
        zscore >
          0
      ),

    .groups =
      "drop"
  )


print(
  critical_summary_3d
)


total_negative_3d <-
  sum(
    critical_data_3d$zscore <
      0
  )

total_positive_3d <-
  sum(
    critical_data_3d$zscore >
      0
  )


if (
  total_negative_3d >
  0 &&
  total_positive_3d >
  0
) {

  cat(
    "FIGURE3D_SNP518847_TRUE_ZSCORE_GATE=PASS\n"
  )

} else {

  stop(
    "Figure3d SNP518847 TRUE Z-score gate failed."
  )
}


###############################################################################
# 3d-16. Plot six representative pairs
###############################################################################

plot_list_3d <- list()


for (
  i in
  seq_len(
    nrow(
      target_pairs_3d
    )
  )
) {

  current_data <-
    plot_data_list_3d[[
      i
    ]]

  current_pos <-
    target_pairs_3d$POS[i]

  current_metab <-
    target_pairs_3d$metabolite[i]

  p_value <-
    unique(
      current_data$p_value
    )[1]

  p_label <-
    unique(
      current_data$p_label
    )[1]


  # Panel-specific display range based on the central 98% of true Z-scores.
  # coord_cartesian() changes only the visible window; it does not alter data.
  y_q01 <-
    as.numeric(
      quantile(
        current_data$zscore,
        probs = 0.01,
        na.rm = TRUE
      )
    )

  y_q99 <-
    as.numeric(
      quantile(
        current_data$zscore,
        probs = 0.99,
        na.rm = TRUE
      )
    )

  y_range <-
    y_q99 -
    y_q01

  if (
    !is.finite(
      y_range
    ) ||
    y_range <=
      0
  ) {

    y_range <-
      1
  }

  y_lower <-
    y_q01 -
    0.12 *
    y_range

  y_upper <-
    y_q99 +
    0.12 *
    y_range

  y_lower <-
    min(
      y_lower,
      0
    )

  y_upper <-
    max(
      y_upper,
      0
    )

  y_breaks <-
    pretty(
      c(
        y_lower,
        y_upper
      ),
      n = 5
    )

  p_y <-
    y_upper -
    0.06 *
    (
      y_upper -
        y_lower
    )

  n_y <-
    y_lower +
    0.06 *
    (
      y_upper -
        y_lower
    )


  n_stats <- current_data %>%

    count(
      genotype_display,
      name = "n"
    ) %>%

    mutate(
      label =
        paste0(
          "n=",
          n
        )
    )


  p_current <- ggplot(
    current_data,
    aes(
      x =
        genotype_display,
      y =
        zscore
    )
  ) +

    geom_hline(
      yintercept = 0,
      linewidth = 0.28,
      linetype = "dashed",
      color = "grey55"
    ) +

    geom_violin(
      aes(
        fill =
          genotype
      ),
      width = 0.94,
      alpha = 0.32,
      scale = "width",
      trim = TRUE,
      linewidth = 0.55,
      color = "black"
    ) +

    geom_boxplot(
      width = 0.10,
      linewidth = 0.36,
      fill = "white",
      alpha = 0.80,
      outlier.shape = NA,
      color = "black"
    ) +

    geom_point(
      aes(
        fill =
          genotype
      ),
      position =
        position_jitter(
          width = 0.055,
          height = 0,
          seed =
            20260818 +
            i
        ),
      shape = 21,
      size = 2.00,
      alpha = 0.76,
      color = "black",
      stroke = 0.28
    ) +

    stat_summary(
      fun = median,
      geom = "crossbar",
      width = 0.09,
      linewidth = 0.40,
      color = "white"
    ) +

    geom_text(
      data =
        n_stats,

      aes(
        x =
          genotype_display,
        y =
          n_y,
        label =
          label
      ),

      inherit.aes =
        FALSE,

      size = 2.55,
      fontface = "bold"
    ) +

    annotate(
      "text",

      x =
        mean(
          seq_len(
            nlevels(
              current_data$genotype_display
            )
          )
        ),

      y =
        p_y,

      label =
        p_label,

      size = 2.9,

      fontface =
        "bold",

      color =
        ifelse(
          p_value <
            0.05,
          "#C73737",
          "black"
        )
    ) +

    scale_fill_manual(
      values =
        advanced_pal_3d,
      drop =
        FALSE
    ) +

    coord_cartesian(
      ylim = c(
        y_lower,
        y_upper
      )
    ) +

    scale_y_continuous(
      breaks =
        y_breaks,

      expand =
        expansion(
          mult = c(
            0.01,
            0.01
          )
        )
    ) +

    labs(
      x =
        paste(
          "SNP",
          current_pos
        ),

      y =
        paste0(
          current_metab,
          "\nZ-score"
        )
    ) +

    advanced_theme_3d +

    theme(
      panel.grid.major.x =
        element_blank(),

      panel.grid.minor =
        element_blank(),

      plot.margin =
        margin(
          0.06,
          0.06,
          0.06,
          0.06,
          "cm"
        ),

      axis.title.x =
        element_text(
          size = 9,
          margin =
            margin(
              t = 2
            )
        ),

      axis.title.y =
        element_text(
          size = 9,
          margin =
            margin(
              r = 3
            )
        ),

      axis.text =
        element_text(
          size = 8
        )
    )


  plot_list_3d[[
    i
  ]] <-
    p_current
}


###############################################################################
# 3d-17. Combine
###############################################################################

p_3d <- wrap_plots(
  plot_list_3d,
  ncol = 2,
  nrow = 3
)


###############################################################################
# 3d-18. Export
###############################################################################

ggsave(
  filename =
    output_pdf_3d,

  plot =
    p_3d,

  width = 6.1,
  height = 7.1,
  units = "in",

  device =
    cairo_pdf,

  bg =
    "white"
)


ggsave(
  filename =
    output_png_3d,

  plot =
    p_3d,

  width = 6.1,
  height = 7.1,
  units = "in",

  dpi = 600,

  bg =
    "white"
)


###############################################################################
# 3d-19. Individual panels
###############################################################################

for (
  i in
  seq_len(
    nrow(
      target_pairs_3d
    )
  )
) {

  safe_name <-
    target_pairs_3d$metabolite[i] %>%

    str_replace_all(
      "[^A-Za-z0-9]+",
      "_"
    ) %>%

    str_replace_all(
      "^_|_$",
      ""
    )


  individual_file <-
    file.path(
      OUTDIR,

      paste0(
        "Figure3d_",
        target_pairs_3d$POS[i],
        "_",
        safe_name,
        "_TRUE_Zscore.pdf"
      )
    )


  ggsave(
    filename =
      individual_file,

    plot =
      plot_list_3d[[
        i
      ]],

    width = 3.4,
    height = 3.4,
    units = "in",

    device =
      cairo_pdf,

    bg =
      "white"
  )
}


cat(
  "Figure3d common samples =",
  length(
    common_samples_3d
  ),
  "\n"
)

cat(
  "Figure3d panels generated =",
  length(
    plot_list_3d
  ),
  "/6\n"
)

cat(
  "Figure3d = PASS\n"
)


###############################################################################
###############################################################################
# FIGURE 3 FINAL QC
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 3 FINAL QC\n")
cat("============================================================\n")


final_qc <- tibble(
  metric = c(
    "Figure3a_significant_rows",
    "Figure3a_unique_genes",
    "Figure3a_unique_metabolites",
    "Figure3b_microbial_metabolites",
    "Figure3b_nonmicrobial_metabolites",
    "Figure3b_P_value",
    "Figure3c_candidate_genes",
    "Figure3d_common_samples",
    "Figure3d_target_pairs",
    "Figure3d_generated_panels"
  ),

  value = c(
    nrow(
      snp_met
    ),

    n_distinct(
      snp_met$Gene
    ),

    n_distinct(
      snp_met$Metabolite
    ),

    nrow(
      microbial_df
    ),

    nrow(
      non_microbial_df
    ),

    p_val_3b,

    nrow(
      plot_data_3c
    ),

    length(
      common_samples_3d
    ),

    nrow(
      target_pairs_3d
    ),

    length(
      plot_list_3d
    )
  )
)


print(
  final_qc
)


write_csv(
  final_qc,
  file.path(
    OUTDIR,
    "Figure3_FINAL_QC_summary.csv"
  )
)


###############################################################################
# Expected outputs
###############################################################################

expected_outputs <- c(
  "Figure3a_Gene_POS_Metabolite_Network.pdf",
  "Figure3b_Metabolite_SNP_Distribution.pdf",
  "Figure3c_metabolite_gene_sorted.pdf",
  "Figure3d_TRUE_Zscore_FINAL.pdf",
  "Figure3d_TRUE_Zscore_FINAL_600dpi.png",
  "Figure3d_TRUE_Zscore_plot_data_FINAL.tsv",
  "Figure3d_TRUE_Zscore_QC_FINAL.tsv",
  "Figure3d_TRUE_Zscore_reference_FINAL.tsv"
)


output_exists <- file.exists(
  file.path(
    OUTDIR,
    expected_outputs
  )
)


output_gate <- tibble(
  file =
    expected_outputs,

  status =
    ifelse(
      output_exists,
      "PASS",
      "FAIL"
    )
)


print(
  output_gate
)


write_csv(
  output_gate,
  file.path(
    OUTDIR,
    "Figure3_FINAL_output_gate.csv"
  )
)


###############################################################################
# Session information
###############################################################################

sink(
  file.path(
    OUTDIR,
    "sessionInfo.txt"
  )
)

sessionInfo()

sink()


###############################################################################
# Final report
###############################################################################

cat("\n============================================================\n")

if (
  all(
    output_exists
  )
) {

  cat(
    "FIGURE3_CODE_STATUS=PASS\n"
  )

} else {

  cat(
    "FIGURE3_CODE_STATUS=FAIL\n"
  )
}

cat(
  "Figure 3e included = NO\n"
)

cat(
  "Figure 3c candidate genes = 5\n"
)

cat(
  "Figure 3d visualization = TRUE Z-score\n"
)

cat(
  "Figure 3d statistics = Kruskal-Wallis on original metabolite values\n"
)

cat(
  "Output directory:\n",
  OUTDIR,
  "\n"
)

cat("============================================================\n")

###############################################################################
# END
###############################################################################
