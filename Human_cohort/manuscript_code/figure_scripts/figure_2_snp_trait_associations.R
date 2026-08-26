###############################################################################
# Figure 2 FINAL
# Version: v1.1 (Figure 2a join/factor-name collision fix)
# Roseburia hominis cardiometabolic trait-associated SNP analysis
#
# Panels
# -------
# 2a  Multi-phenotype circular SNP association landscape
# 2b  Functional enrichment of genes harboring trait-associated SNPs
# 2c  Overall non-reference allele proportion: HC vs UMMC
# 2d  603-SNP balanced random forest ROC
# 2e  Gene-level enrichment and six candidate genes
# 2f  85-SNP phylogenetic tree with phenotype rings
# 2g  Sliding-window UMMC enrichment
# 2h  85-SNP allele-frequency difference volcano plot
# 2i  Cardiometabolic phenotype comparison: enriched vs background UMMC
#
# Important
# ---------
# Run this script directly. The input directory can be overridden with
# HUMAN_COHORT_FIGURE2_DATA_DIR.
###############################################################################


###############################################################################
# 0. Clean environment
###############################################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)


###############################################################################
# 1. Project paths
###############################################################################

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
SCRIPT_DIR <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
HUMAN_COHORT_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", ".."), mustWork = TRUE)
LEGACY_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "\u56fe2R")
PORTABLE_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "data", "figure_2")
DEFAULT_DATA_DIR <- if (dir.exists(LEGACY_DATA_DIR)) LEGACY_DATA_DIR else PORTABLE_DATA_DIR
ROOT <- Sys.getenv("HUMAN_COHORT_FIGURE2_DATA_DIR", unset = DEFAULT_DATA_DIR)
ROOT <- normalizePath(ROOT, winslash = "/", mustWork = TRUE)

OUTDIR <- file.path(
  HUMAN_COHORT_ROOT,
  "results",
  "figure_2"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n============================================================\n")
cat("FIGURE 2 FINAL\n")
cat("============================================================\n")
cat("ROOT   =", ROOT, "\n")
cat("OUTDIR =", OUTDIR, "\n")


###############################################################################
# 2. Packages
###############################################################################

cran_packages <- c(
  "readxl",
  "readr",
  "dplyr",
  "tidyr",
  "stringr",
  "janitor",
  "vcfR",
  "randomForest",
  "pROC",
  "ggplot2",
  "tibble",
  "ggrepel",
  "scales",
  "mgcv",
  "ape",
  "ggnewscale",
  "ggpubr",
  "patchwork"
)

missing_cran_packages <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]

# ggtree / treeio are Bioconductor packages.
bioc_packages <- c("ggtree", "treeio")

missing_bioc_packages <- bioc_packages[
  !vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)
]

missing_packages <- c(missing_cran_packages, missing_bioc_packages)
if (length(missing_packages) > 0L) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(janitor)
  library(vcfR)
  library(randomForest)
  library(pROC)
  library(ggplot2)
  library(tibble)
  library(ggrepel)
  library(scales)
  library(mgcv)
  library(ape)
  library(ggtree)
  library(treeio)
  library(ggnewscale)
  library(ggpubr)
  library(patchwork)
})


###############################################################################
# 3. Input files
###############################################################################

GWAS_FILES <- c(
  HbA1c = "HbA1c_all_add.txt",
  BMI = "BMI_all_add.txt",
  Waist_circumference = "Waist_circumference_all_add.txt",
  Fasting_plasma_triglycerides = "Fasting_plasma_triglycerides_all_add.txt",
  Fasting_plasma_CRP = "Fasting_plasma_CRP_all_add.txt",
  Systolic_blood_pressure = "Systolic_blood_pressure_all_add.txt",
  Diastolic_blood_pressure = "Diastolic_blood_pressure_all_add.txt",
  Fasting_plasma_adiponectin = "Fasting_plasma_adiponectin_all_add.txt"
)

GENE_ENRICHMENT_FILE <- "gene_enrichment_analysis.csv"
FIG2E_GENE_FILE <- "fig 2d_gene_enrichment_analysis.csv"

FULL_VCF_FILE <- "final_filtered_vcf.vcf"
CANDIDATE_VCF_FILE <- "candidate SNP.vcf"
TREE_FILE <- "candidate SNP.treefile"

PHENO_TREE_FILE <- "pheno.csv"
PHENO_ROC_FILE <- "metadata.xlsx"
SNP_ASSOC_FILE <- "SNPandpheno.csv"


###############################################################################
# 4. Global constants
###############################################################################

CONTROL_LEVEL <- "HC"
CASE_LEVEL <- "UMMC"

EXPECTED_GENE_N <- 68
EXPECTED_SNP_N <- 603
EXPECTED_CANDIDATE_SNP_N <- 85
EXPECTED_SAMPLE_N <- 429

SEED <- 2026
NTREE <- 1000

GENOME_LENGTH <- 3592125


###############################################################################
# 5. Input QC
###############################################################################

required_files <- c(
  unname(GWAS_FILES),
  GENE_ENRICHMENT_FILE,
  FIG2E_GENE_FILE,
  FULL_VCF_FILE,
  CANDIDATE_VCF_FILE,
  TREE_FILE,
  PHENO_TREE_FILE,
  PHENO_ROC_FILE,
  SNP_ASSOC_FILE
)

missing_files <- required_files[!file.exists(file.path(ROOT, required_files))]

if (length(missing_files) > 0) {
  cat("\nMissing files:\n")
  print(missing_files)
  stop("FIGURE2_INPUT_GATE=FAIL")
}

cat("\nFIGURE2_INPUT_GATE=PASS\n")


###############################################################################
# 6. Helper functions
###############################################################################

clean_sample_id <- function(x) {
  x %>%
    as.character() %>%
    str_trim() %>%
    str_replace("-clean\\.bam.*$", "") %>%
    str_replace("_clean\\.bam.*$", "") %>%
    str_replace("\\.bam.*$", "")
}


normalize_group <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x <- toupper(x)
  x[x == "UMCC"] <- "UMMC"
  x
}


find_column <- function(df, patterns) {
  nms <- names(df)

  for (pat in patterns) {
    hit <- grep(
      pat,
      nms,
      ignore.case = TRUE,
      value = TRUE
    )

    if (length(hit) > 0) {
      return(hit[1])
    }
  }

  NA_character_
}


extract_snp_positions <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]

  # First try the historical phenotype:.:position format.
  pos <- unlist(
    str_extract_all(
      x,
      ":\\.:(\\d+)"
    )
  )

  pos <- str_replace(
    pos,
    ":\\.:",
    ""
  )

  pos <- suppressWarnings(as.integer(pos))
  pos <- pos[!is.na(pos)]

  # Fallback: parse colon-separated records and use the third field.
  if (length(pos) == 0) {
    entries <- unlist(str_split(x, "\\|"))

    pos <- vapply(
      entries,
      function(z) {
        parts <- str_split(z, ":", simplify = FALSE)[[1]]

        if (length(parts) >= 3) {
          suppressWarnings(as.integer(parts[3]))
        } else {
          NA_integer_
        }
      },
      integer(1)
    )

    pos <- pos[!is.na(pos)]
  }

  sort(unique(pos))
}


format_p <- function(p, threshold = 0.0001) {
  if (is.na(p)) {
    return("P = NA")
  }

  if (p < threshold) {
    return(
      paste0(
        "P < ",
        format(
          threshold,
          scientific = FALSE,
          trim = TRUE
        )
      )
    )
  }

  paste0(
    "P = ",
    format(
      p,
      scientific = TRUE,
      digits = 3
    )
  )
}


encode_binary_gt <- function(gt) {

  gt_main <- sub(":.*$", "", gt)

  out <- matrix(
    NA_real_,
    nrow = nrow(gt_main),
    ncol = ncol(gt_main),
    dimnames = dimnames(gt_main)
  )

  out[
    gt_main %in% c(
      "0/0",
      "0|0",
      "0"
    )
  ] <- 0

  out[
    gt_main %in% c(
      "1/1",
      "1|1",
      "1"
    )
  ] <- 1

  # Preserve the frozen analysis convention:
  # heterozygous calls are treated as unavailable for binary
  # reference/non-reference comparison.
  out[
    gt_main %in% c(
      "0/1",
      "1/0",
      "0|1",
      "1|0",
      "./.",
      ".|.",
      ".",
      ""
    )
  ] <- NA_real_

  out
}


calculate_roc <- function(y, probability) {

  y01 <- ifelse(
    y == CASE_LEVEL,
    1,
    0
  )

  pROC::roc(
    response = y01,
    predictor = probability,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
}


save_panel <- function(
    plot,
    name,
    width,
    height,
    units = "in",
    dpi = 600
) {

  ggsave(
    filename = file.path(
      OUTDIR,
      paste0(name, ".pdf")
    ),
    plot = plot,
    width = width,
    height = height,
    units = units,
    device = grDevices::cairo_pdf,
    bg = "white"
  )

  ggsave(
    filename = file.path(
      OUTDIR,
      paste0(name, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    units = units,
    dpi = dpi,
    bg = "white"
  )
}


###############################################################################
# 7. Common phenotype metadata for Figure 2c / 2d
###############################################################################

pheno_raw <- read_excel(
  file.path(
    ROOT,
    PHENO_ROC_FILE
  ),
  sheet = 1
)

pheno <- pheno_raw %>%
  clean_names()

sample_col <- find_column(
  pheno,
  c(
    "^sample$",
    "^sample_id$",
    "^sampleid$",
    "^id$"
  )
)

group_col <- find_column(
  pheno,
  c(
    "^group$",
    "case_control",
    "casecontrol",
    "status"
  )
)

country_col <- find_column(
  pheno,
  c(
    "^country$",
    "country"
  )
)

gender_col <- find_column(
  pheno,
  c(
    "^gender$",
    "^sex$"
  )
)

age_col <- find_column(
  pheno,
  c(
    "^age$",
    "age_year"
  )
)

if (
  is.na(sample_col) ||
  is.na(group_col)
) {
  stop(
    "Could not identify sample/group columns in ",
    PHENO_ROC_FILE
  )
}

meta_group <- pheno %>%
  transmute(
    sample_id = clean_sample_id(.data[[sample_col]]),
    Group = normalize_group(.data[[group_col]])
  ) %>%
  filter(
    Group %in% c(
      CONTROL_LEVEL,
      CASE_LEVEL
    )
  ) %>%
  distinct(
    sample_id,
    .keep_all = TRUE
  )

meta_group$Group <- factor(
  meta_group$Group,
  levels = c(
    CONTROL_LEVEL,
    CASE_LEVEL
  )
)


###############################################################################
# ============================================================================
# FIGURE 2a
# Multi-phenotype circular SNP association landscape
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 2a\n")
cat("============================================================\n")

phenotype_short <- c(
  "HbA1c",
  "BMI",
  "Waist_circumference",
  "Fasting_plasma_triglycerides",
  "Fasting_plasma_CRP",
  "Systolic_blood_pressure",
  "Diastolic_blood_pressure",
  "Fasting_plasma_adiponectin"
)

phenotype_display <- c(
  "HbA1c",
  "BMI",
  "Waist",
  "Triglycerides",
  "CRP",
  "SBP",
  "DBP",
  "Adiponectin"
)

phenotype_full <- c(
  "HbA1c",
  "Body Mass Index",
  "Waist Circumference",
  "Plasma Triglycerides",
  "C-Reactive Protein",
  "Systolic Blood Pressure",
  "Diastolic Blood Pressure",
  "Plasma Adiponectin"
)

gwas_files_reordered <- unname(
  GWAS_FILES[
    phenotype_short
  ]
)

phenotype_mapping <- data.frame(
  short = phenotype_short,
  display = phenotype_display,
  full = phenotype_full,
  file = gwas_files_reordered
)

gwas_data <- vector(
  "list",
  length(
    phenotype_short
  )
)

for (i in seq_along(phenotype_short)) {

  cat(
    "Reading:",
    gwas_files_reordered[i],
    "\n"
  )

  dat <- read.table(
    file.path(
      ROOT,
      gwas_files_reordered[i]
    ),
    header = TRUE,
    stringsAsFactors = FALSE
  )

  beta_col <- find_column(
    dat,
    c(
      "^BETA$",
      "^Beta$",
      "^beta$",
      "^EFFECT$",
      "^Effect$",
      "^effect$"
    )
  )

  if (is.na(beta_col)) {
    stop(
      "No BETA/effect column found in ",
      gwas_files_reordered[i]
    )
  }

  if (!"BETA" %in% names(dat)) {
    dat$BETA <- dat[[beta_col]]
  }

  if (!all(c("BP", "P") %in% names(dat))) {
    stop(
      "GWAS file lacks BP and/or P columns: ",
      gwas_files_reordered[i]
    )
  }

  dat$phenotype_short <- phenotype_short[i]
  dat$phenotype_display <- phenotype_display[i]
  dat$phenotype_full <- phenotype_full[i]

  dat$log10P <- -log10(
    pmax(
      dat$P,
      .Machine$double.xmin
    )
  )

  dat$beta_color <- ifelse(
    dat$BETA > 0,
    "Positive",
    "Negative"
  )

  dat$beta_color <- factor(
    dat$beta_color,
    levels = c(
      "Positive",
      "Negative"
    )
  )

  gwas_data[[i]] <- dat
}

all_gwas <- bind_rows(
  gwas_data
)

hotspot_genes <- read_csv(
  file.path(
    ROOT,
    GENE_ENRICHMENT_FILE
  ),
  show_col_types = FALSE
)

selected_genes <- hotspot_genes %>%
  filter(
    unique_phenotypes > 6
  ) %>%
  mutate(
    gene_label = gene_id,
    is_all_phenotypes = ifelse(
      unique_phenotypes == 8,
      "All 8 phenotypes",
      "7 phenotypes"
    ),
    gene_center = (
      start +
      end
    ) / 2,
    gene_log10P = -log10(
      pmax(
        min_p_value,
        .Machine$double.xmin
      )
    )
  )

cat(
  "Selected 7/8-trait genes =",
  nrow(
    selected_genes
  ),
  "\n"
)

if (
  nrow(
    selected_genes
  ) !=
  EXPECTED_GENE_N
) {
  warning(
    "Expected 68 genes; detected ",
    nrow(
      selected_genes
    )
  )
}


extract_snps_from_gene <- function(
    phenotype_snps_str,
    gene_id
) {

  if (
    is.na(
      phenotype_snps_str
    ) ||
    phenotype_snps_str == ""
  ) {
    return(
      tibble()
    )
  }

  snp_entries <- str_split(
    phenotype_snps_str,
    "\\|"
  )[[1]]

  bind_rows(
    lapply(
      snp_entries,
      function(entry) {

        parts <- str_split(
          entry,
          ":"
        )[[1]]

        if (
          length(
            parts
          ) >= 3
        ) {

          tibble(
            phenotype = parts[1],
            snp_id = parts[3],
            position = suppressWarnings(
              as.numeric(
                parts[3]
              )
            ),
            gene_id = gene_id
          )

        } else {

          NULL
        }
      }
    )
  )
}


gene_snps_df <- bind_rows(
  lapply(
    seq_len(
      nrow(
        selected_genes
      )
    ),
    function(i) {

      gene <- selected_genes[
        i,
        ,
        drop = FALSE
      ]

      snps <- extract_snps_from_gene(
        gene$phenotype_snps,
        gene$gene_id
      )

      if (
        nrow(
          snps
        ) > 0
      ) {

        snps$unique_phenotypes <-
          gene$unique_phenotypes

        snps$is_all_phenotypes <-
          gene$is_all_phenotypes
      }

      snps
    }
  )
)


significant_snps <- gene_snps_df %>%
  left_join(
    all_gwas,
    by = c(
      "phenotype" =
        "phenotype_short",
      "position" =
        "BP"
    )
  ) %>%
  filter(
    !is.na(
      log10P
    ),
    !is.na(
      BETA
    )
  )


base_radius <- 6
ring_height <- 0.5
total_rings <- 8

radius_ranges <- data.frame(
  phenotype_display = phenotype_display,
  phenotype_short = phenotype_short,
  phenotype_full = phenotype_full,
  ring_order = 1:8,
  radius_inner =
    base_radius +
    (0:7) *
      ring_height,
  radius_outer =
    base_radius +
    (1:8) *
      ring_height
)


plot_data_a <- significant_snps %>%
  # significant_snps already contains phenotype_display / phenotype_full.
  # Join ONLY the radial coordinates to avoid creating
  # phenotype_display.x / phenotype_display.y after left_join().
  left_join(
    radius_ranges %>%
      select(
        phenotype_short,
        radius_inner,
        radius_outer
      ),
    by = c(
      "phenotype" =
        "phenotype_short"
    )
  ) %>%
  mutate(
    # Use .env explicitly so the 8-level global display vector is used
    # as factor levels rather than the data-frame column itself.
    phenotype_display = factor(
      .data$phenotype_display,
      levels =
        .env$phenotype_display
    )
  ) %>%
  group_by(
    phenotype_display
  ) %>%
  mutate(
    circle_radius =
      (
        radius_inner +
        radius_outer
      ) / 2,
    circle_size =
      if (
        max(
          log10P,
          na.rm = TRUE
        ) ==
        min(
          log10P,
          na.rm = TRUE
        )
      ) {
        3
      } else {
        1.5 +
          4 *
          (
            log10P -
              min(
                log10P,
                na.rm = TRUE
              )
          ) /
          (
            max(
              log10P,
              na.rm = TRUE
            ) -
              min(
                log10P,
                na.rm = TRUE
              )
          )
      },
    circle_size =
      pmin(
        5.5,
        pmax(
          1.5,
          circle_size
        )
      )
  ) %>%
  ungroup()


gene_labels <- selected_genes %>%
  mutate(
    angle =
      360 *
      (
        gene_center /
          GENOME_LENGTH
      ),
    gene_r =
      base_radius +
      total_rings *
      ring_height +
      0.5,
    gene_size =
      if (
        max(
          gene_log10P,
          na.rm = TRUE
        ) ==
        min(
          gene_log10P,
          na.rm = TRUE
        )
      ) {
        4
      } else {
        3 +
          4 *
          (
            gene_log10P -
              min(
                gene_log10P,
                na.rm = TRUE
              )
          ) /
          (
            max(
              gene_log10P,
              na.rm = TRUE
            ) -
              min(
                gene_log10P,
                na.rm = TRUE
              )
          )
      },
    label_r =
      gene_r +
      1.0,
    hjust =
      ifelse(
        angle > 90 &
          angle <= 270,
        1,
        0
      ),
    angle_display =
      ifelse(
        angle > 90 &
          angle <= 270,
        angle - 180,
        angle
      )
  )


beta_colors <- c(
  "Positive" = "#e74c3c",
  "Negative" = "#3498db"
)


p_a <- ggplot() +

  # Central mask first, before data layers.
  annotate(
    "rect",
    xmin = 0,
    xmax = GENOME_LENGTH,
    ymin = 0,
    ymax = base_radius,
    fill = "white",
    color = NA
  ) +

  geom_point(
    data = plot_data_a,
    aes(
      x = position,
      y = circle_radius,
      size = circle_size,
      color = beta_color
    ),
    shape = 19,
    alpha = 0.75
  ) +

  geom_point(
    data = gene_labels,
    aes(
      x = gene_center,
      y = gene_r,
      size = gene_size,
      fill =
        is_all_phenotypes
    ),
    shape = 21,
    color = "black",
    stroke = 0.4
  ) +

  geom_text(
    data = gene_labels,
    aes(
      x = gene_center,
      y = label_r,
      label = gene_id,
      angle = angle_display,
      hjust = hjust
    ),
    size = 2.0,
    fontface = "italic",
    color = "#333333",
    check_overlap = FALSE
  ) +

  coord_polar(
    start = -pi / 2,
    direction = -1
  ) +

  scale_color_manual(
    name = "Beta direction",
    values = beta_colors,
    labels = c(
      "Positive" = "Positive",
      "Negative" = "Negative"
    )
  ) +

  scale_fill_manual(
    name = "Associated\nphenotypes",
    values = c(
      "All 8 phenotypes" =
        "#d62728",
      "7 phenotypes" =
        "#2ca02c"
    )
  ) +

  scale_size_continuous(
    name =
      expression(
        -log[10](P)
      ),
    range = c(
      1,
      6
    )
  ) +

  scale_y_continuous(
    limits = c(
      0,
      base_radius +
        total_rings *
        ring_height +
        4
    ),
    breaks =
      radius_ranges$radius_inner +
      ring_height / 2,
    labels =
      phenotype_display,
    expand =
      expansion(
        mult = c(
          0,
          0.1
        )
      )
  ) +

  scale_x_continuous(
    limits = c(
      0,
      GENOME_LENGTH
    ),
    breaks =
      seq(
        0,
        GENOME_LENGTH,
        length.out = 12
      ),
    labels =
      label_number(
        scale = 1e-3,
        suffix = "K"
      )
  ) +

  theme_minimal(
    base_size = 10
  ) +

  theme(
    panel.grid.major =
      element_line(
        color = "grey90",
        linewidth = 0.2
      ),
    panel.grid.minor =
      element_blank(),
    axis.title =
      element_blank(),
    axis.text =
      element_text(
        color = "black",
        size = 7
      ),
    legend.title =
      element_text(
        size = 8,
        face = "bold"
      ),
    legend.text =
      element_text(
        size = 7
      ),
    legend.position =
      "right",
    plot.title =
      element_blank(),
    plot.subtitle =
      element_blank(),
    plot.background =
      element_rect(
        fill = "white",
        color = NA
      )
  )


save_panel(
  p_a,
  "Figure2a_multi_phenotype_circular_GWAS",
  8,
  8
)


###############################################################################
# ============================================================================
# FIGURE 2b
# Functional enrichment
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 2b\n")
cat("============================================================\n")

go_data <- data.frame(
  pathway = c(
    "Primary metabolic process",
    "Organic substance metabolic process",
    "Metabolic process",
    "aminoacyl-tRNA editing activity",
    "ATP hydrolysis activity",
    "Zinc ion binding",
    "Purine ribonucleotide binding",
    "Cytosol",
    "Cytoplasm"
  ),
  pvalue = c(
    0.00085,
    0.0034,
    0.0045,
    0.0223,
    0.0146,
    0.0154,
    0.0154,
    8.47e-06,
    7.94e-05
  ),
  Number_of_genes = c(
    29,
    30,
    31,
    3,
    6,
    8,
    14,
    25,
    27
  ),
  classification = c(
    "BP",
    "BP",
    "BP",
    "MF",
    "MF",
    "MF",
    "MF",
    "CC",
    "CC"
  )
)

go_data <- go_data %>%
  mutate(
    log_pvalue =
      -log10(
        pvalue
      ),
    classification_full =
      recode(
        classification,
        BP =
          "Biological process",
        MF =
          "Molecular function",
        CC =
          "Cellular component"
      ),
    pathway =
      factor(
        pathway,
        levels =
          rev(
            pathway[
              order(
                log_pvalue
              )
            ]
          )
      )
  )


p_b <- ggplot(
  go_data,
  aes(
    x = log_pvalue,
    y = pathway
  )
) +

  geom_point(
    aes(
      size =
        Number_of_genes,
      fill =
        classification_full
    ),
    color = "black",
    alpha = 0.8,
    stroke = 0.5,
    shape = 21
  ) +

  scale_fill_manual(
    values = c(
      "Biological process" =
        "#c7522a",
      "Molecular function" =
        "#74a892",
      "Cellular component" =
        "#008585"
    )
  ) +

  scale_size(
    range = c(
      3,
      8
    )
  ) +

  labs(
    x =
      expression(
        -log[10](
          P
        )
      ),
    y = NULL,
    size =
      "Number of genes",
    fill =
      "Classification"
  ) +

  theme_bw(
    base_size = 10
  ) +

  theme(
    plot.title =
      element_blank(),
    axis.text =
      element_text(
        size = 8,
        color = "black"
      ),
    axis.title =
      element_text(
        size = 9,
        color = "black",
        face = "bold"
      ),
    legend.text =
      element_text(
        size = 7
      ),
    legend.title =
      element_text(
        size = 8,
        face = "bold"
      ),
    legend.position =
      "right",
    panel.grid.major =
      element_line(
        color = "grey90",
        linewidth = 0.3
      ),
    panel.grid.minor =
      element_blank(),
    panel.border =
      element_rect(
        color = "black",
        linewidth = 0.6
      )
  )


save_panel(
  p_b,
  "Figure2b_GO_enrichment",
  5,
  5
)


###############################################################################
# ============================================================================
# FIGURE 2c
# Overall non-reference allele proportion: HC vs UMMC
#
# Definition used here:
# For each participant, across ALL variants in final_filtered_vcf.vcf,
# proportion = number of called non-reference homozygous genotypes /
#              number of called binary genotypes.
#
# This follows the project's binary reference (0) / non-reference (1)
# genotype framework. Heterozygous and missing calls are excluded from
# the denominator.
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 2c\n")
cat("============================================================\n")

cat("Reading full filtered VCF once for Figure 2c and 2d...\n")

vcf_full <- read.vcfR(
  file.path(
    ROOT,
    FULL_VCF_FILE
  ),
  verbose = FALSE
)

cat(
  "Full VCF variants =",
  nrow(
    vcf_full@fix
  ),
  "\n"
)

cat(
  "Full VCF samples  =",
  ncol(
    extract.gt(
      vcf_full,
      element = "GT"
    )
  ),
  "\n"
)

gt_all <- extract.gt(
  vcf_full,
  element = "GT"
)

geno_all_binary <- encode_binary_gt(
  gt_all
)

called_n <- colSums(
  !is.na(
    geno_all_binary
  )
)

nonref_n <- colSums(
  geno_all_binary == 1,
  na.rm = TRUE
)

nonref_prop <- ifelse(
  called_n > 0,
  nonref_n /
    called_n,
  NA_real_
)

fig2c_df <- tibble(
  sample_id =
    clean_sample_id(
      colnames(
        geno_all_binary
      )
    ),
  called_genotypes =
    called_n,
  nonreference_genotypes =
    nonref_n,
  nonreference_proportion =
    nonref_prop
) %>%
  inner_join(
    meta_group,
    by = "sample_id"
  ) %>%
  filter(
    !is.na(
      nonreference_proportion
    )
  )

cat(
  "Figure 2c participants =",
  nrow(
    fig2c_df
  ),
  "\n"
)

print(
  table(
    fig2c_df$Group
  )
)

fig2c_test <- t.test(
  nonreference_proportion ~ Group,
  data = fig2c_df
)

fig2c_p <- fig2c_test$p.value
fig2c_label <- format_p(
  fig2c_p,
  threshold = 0.0001
)

write_csv(
  fig2c_df,
  file.path(
    OUTDIR,
    "Figure2c_nonreference_proportion_data.csv"
  )
)

writeLines(
  c(
    paste0(
      "T_TEST_P=",
      format(
        fig2c_p,
        scientific = TRUE
      )
    ),
    paste0(
      "HC_N=",
      sum(
        fig2c_df$Group ==
          CONTROL_LEVEL
      )
    ),
    paste0(
      "UMMC_N=",
      sum(
        fig2c_df$Group ==
          CASE_LEVEL
      )
    )
  ),
  file.path(
    OUTDIR,
    "Figure2c_stats.txt"
  )
)


fig2c_ymax <- max(
  fig2c_df$nonreference_proportion,
  na.rm = TRUE
)

fig2c_yrange <- diff(
  range(
    fig2c_df$nonreference_proportion,
    na.rm = TRUE
  )
)

if (
  !is.finite(
    fig2c_yrange
  ) ||
  fig2c_yrange == 0
) {
  fig2c_yrange <- 0.05
}

fig2c_ytext <-
  fig2c_ymax +
  0.08 *
  fig2c_yrange


p_c <- ggplot(
  fig2c_df,
  aes(
    x = Group,
    y =
      nonreference_proportion,
    fill = Group
  )
) +

  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    linewidth = 0.5,
    alpha = 0.75
  ) +

  geom_jitter(
    width = 0.13,
    shape = 21,
    size = 1.6,
    stroke = 0.2,
    alpha = 0.75
  ) +

  annotate(
    "text",
    x = 1.5,
    y = fig2c_ytext,
    label =
      fig2c_label,
    size = 3.2
  ) +

  scale_fill_manual(
    values = c(
      "HC" =
        "#2E86AB",
      "UMMC" =
        "#A23B72"
    )
  ) +

  labs(
    x = NULL,
    y =
      "Non-reference\nallele proportion"
  ) +

  coord_cartesian(
    ylim = c(
      NA,
      fig2c_ytext +
        0.05 *
        fig2c_yrange
    )
  ) +

  theme_classic(
    base_size = 9
  ) +

  theme(
    legend.position =
      "none",
    axis.text =
      element_text(
        color = "black"
      ),
    axis.title.y =
      element_text(
        size = 9
      )
  )


save_panel(
  p_c,
  "Figure2c_nonreference_allele_proportion",
  3.5,
  3.5
)


###############################################################################
# ============================================================================
# FIGURE 2d
# FINAL frozen 603-SNP balanced random forest ROC
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 2d\n")
cat("============================================================\n")


###############################################################################
# 2d-1. Reconstruct frozen 603-SNP set
###############################################################################

snp_assoc <- read_csv(
  file.path(
    ROOT,
    SNP_ASSOC_FILE
  ),
  show_col_types = FALSE
)

required_columns <- c(
  "unique_phenotypes",
  "phenotype_snps"
)

missing_columns <- setdiff(
  required_columns,
  names(
    snp_assoc
  )
)

if (
  length(
    missing_columns
  ) > 0
) {
  stop(
    "Missing required columns in SNP association table: ",
    paste(
      missing_columns,
      collapse = ", "
    )
  )
}

snp_assoc_78 <- snp_assoc %>%
  filter(
    unique_phenotypes %in%
      c(
        7,
        8
      )
  )

selected_positions <- extract_snp_positions(
  snp_assoc_78$phenotype_snps
)

cat(
  "7/8-trait genes =",
  nrow(
    snp_assoc_78
  ),
  "\n"
)

cat(
  "Distinct SNP positions =",
  length(
    selected_positions
  ),
  "\n"
)

if (
  nrow(
    snp_assoc_78
  ) !=
  EXPECTED_GENE_N
) {
  stop(
    "68-gene gate FAILED: detected ",
    nrow(
      snp_assoc_78
    )
  )
}

if (
  length(
    selected_positions
  ) !=
  EXPECTED_SNP_N
) {
  stop(
    "603-SNP gate FAILED: detected ",
    length(
      selected_positions
    )
  )
}


###############################################################################
# 2d-2. Metadata
###############################################################################

if (
  is.na(
    country_col
  ) ||
  is.na(
    gender_col
  ) ||
  is.na(
    age_col
  )
) {
  stop(
    "Could not detect country/gender/age columns in ",
    PHENO_ROC_FILE
  )
}

meta <- pheno %>%
  transmute(
    sample_id =
      clean_sample_id(
        .data[[sample_col]]
      ),
    Group =
      normalize_group(
        .data[[group_col]]
      ),
    Country =
      as.character(
        .data[[country_col]]
      ),
    Gender =
      as.character(
        .data[[gender_col]]
      ),
    Age =
      suppressWarnings(
        as.numeric(
          .data[[age_col]]
        )
      )
  ) %>%
  filter(
    Group %in%
      c(
        CONTROL_LEVEL,
        CASE_LEVEL
      )
  ) %>%
  distinct(
    sample_id,
    .keep_all = TRUE
  )

meta$Group <- factor(
  meta$Group,
  levels = c(
    CONTROL_LEVEL,
    CASE_LEVEL
  )
)


###############################################################################
# 2d-3. R. hominis abundance
###############################################################################

abundance_df <- NULL

hominis_columns <- names(
  pheno
)[
  grepl(
    "hominis",
    names(
      pheno
    ),
    ignore.case = TRUE
  )
]

if (
  length(
    hominis_columns
  ) > 0
) {

  abundance_candidates <- hominis_columns[
    grepl(
      "abund|relative",
      hominis_columns,
      ignore.case = TRUE
    )
  ]

  if (
    length(
      abundance_candidates
    ) > 0
  ) {

    abundance_col <-
      abundance_candidates[1]

    abundance_df <- pheno %>%
      transmute(
        sample_id =
          clean_sample_id(
            .data[[sample_col]]
          ),
        Hominis_abundance =
          suppressWarnings(
            as.numeric(
              .data[[abundance_col]]
            )
          )
      ) %>%
      distinct(
        sample_id,
        .keep_all = TRUE
      )

    cat(
      "Abundance column =",
      abundance_col,
      "\n"
    )
  }
}

if (
  is.null(
    abundance_df
  )
) {
  stop(
    "R. hominis abundance was not detected in ",
    PHENO_ROC_FILE,
    ". The frozen ROC script previously expected it here or in an external abundance file."
  )
}

meta <- meta %>%
  left_join(
    abundance_df,
    by = "sample_id"
  ) %>%
  filter(
    !is.na(
      Group
    ),
    !is.na(
      Country
    ),
    !is.na(
      Gender
    ),
    !is.na(
      Age
    ),
    !is.na(
      Hominis_abundance
    )
  )

meta$Country <- droplevels(
  factor(
    meta$Country
  )
)

meta$Gender <- droplevels(
  factor(
    meta$Gender
  )
)


###############################################################################
# 2d-4. Extract the 603 SNPs from the already loaded full VCF
###############################################################################

fix_df <- as.data.frame(
  vcf_full@fix,
  stringsAsFactors = FALSE
) %>%
  mutate(
    POS_int =
      as.integer(
        POS
      ),
    SNP_ID =
      paste(
        CHROM,
        POS,
        REF,
        ALT,
        sep = "_"
      )
  )

keep_idx <- which(
  fix_df$POS_int %in%
    selected_positions
)

cat(
  "Matched VCF records =",
  length(
    keep_idx
  ),
  "\n"
)

if (
  length(
    keep_idx
  ) !=
  EXPECTED_SNP_N
) {
  stop(
    "VCF 603-SNP matching FAILED: matched ",
    length(
      keep_idx
    )
  )
}

vcf_603 <- vcf_full[
  keep_idx,
]

matched_info <- fix_df[
  keep_idx,
  ,
  drop = FALSE
]

matched_info$SNP_column <- make.unique(
  matched_info$SNP_ID
)

gt_603 <- extract.gt(
  vcf_603,
  element = "GT"
)

rownames(
  gt_603
) <- matched_info$SNP_column

geno_603 <- encode_binary_gt(
  gt_603
)

geno_603 <- t(
  geno_603
)

geno_df <- as.data.frame(
  geno_603,
  check.names = FALSE
)

geno_df$sample_id <- clean_sample_id(
  rownames(
    geno_df
  )
)

geno_df <- geno_df %>%
  relocate(
    sample_id
  )

analysis_df <- meta %>%
  inner_join(
    geno_df,
    by = "sample_id"
  )

SNP_COLS <- setdiff(
  names(
    geno_df
  ),
  "sample_id"
)

cat(
  "ROC participants =",
  nrow(
    analysis_df
  ),
  "\n"
)

print(
  table(
    analysis_df$Group
  )
)

if (
  nrow(
    analysis_df
  ) !=
  EXPECTED_SAMPLE_N
) {
  warning(
    "Expected N = 429; detected ",
    nrow(
      analysis_df
    )
  )
}


###############################################################################
# 2d-5. SNP matrix and median imputation
###############################################################################

X_SNP <- as.matrix(
  analysis_df[
    SNP_COLS
  ]
)

storage.mode(
  X_SNP
) <- "numeric"

snp_medians <- apply(
  X_SNP,
  2,
  function(z) {
    observed <- z[
      !is.na(
        z
      )
    ]

    if (
      length(
        observed
      ) == 0
    ) {
      return(0)
    }

    median(
      observed
    )
  }
)

for (
  j in seq_len(
    ncol(
      X_SNP
    )
  )
) {
  missing_idx <- is.na(
    X_SNP[
      ,
      j
    ]
  )

  if (
    any(
      missing_idx
    )
  ) {
    X_SNP[
      missing_idx,
      j
    ] <- snp_medians[j]
  }
}

X_SNP[
  X_SNP > 0
] <- 1

X_SNP[
  X_SNP <= 0
] <- 0

nonzero_variance <- apply(
  X_SNP,
  2,
  function(z) {
    length(
      unique(
        z
      )
    ) > 1
  }
)

X_SNP <- X_SNP[
  ,
  nonzero_variance,
  drop = FALSE
]

cat(
  "Final model SNPs =",
  ncol(
    X_SNP
  ),
  "\n"
)


###############################################################################
# 2d-6. Four frozen models
###############################################################################

COVARIATES <- model.matrix(
  ~ Country +
    Gender +
    Age,
  data =
    analysis_df
)

if (
  "(Intercept)" %in%
  colnames(
    COVARIATES
  )
) {
  COVARIATES <- COVARIATES[
    ,
    colnames(
      COVARIATES
    ) != "(Intercept)",
    drop = FALSE
  ]
}

ABUNDANCE <- matrix(
  analysis_df$Hominis_abundance,
  ncol = 1
)

colnames(
  ABUNDANCE
) <- "Hominis_abundance"

MODEL_X <- list(
  Covariates =
    COVARIATES,

  Covariates_abundance =
    cbind(
      COVARIATES,
      ABUNDANCE
    ),

  Covariates_SNP =
    cbind(
      COVARIATES,
      X_SNP
    ),

  Covariates_abundance_SNP =
    cbind(
      COVARIATES,
      ABUNDANCE,
      X_SNP
    )
)

Y <- factor(
  analysis_df$Group,
  levels = c(
    CONTROL_LEVEL,
    CASE_LEVEL
  )
)


fit_balanced_rf <- function(
    X,
    y,
    seed = SEED,
    ntree = NTREE
) {

  y <- factor(
    y,
    levels = c(
      CONTROL_LEVEL,
      CASE_LEVEL
    )
  )

  class_counts <- table(
    y
  )

  balanced_n <- min(
    class_counts
  )

  balanced_sampsize <- rep(
    balanced_n,
    length(
      levels(
        y
      )
    )
  )

  names(
    balanced_sampsize
  ) <- levels(
    y
  )

  set.seed(
    seed
  )

  fit <- randomForest(
    x = X,
    y = y,
    ntree = ntree,
    strata = y,
    sampsize =
      balanced_sampsize,
    importance = FALSE,
    proximity = FALSE,
    keep.forest = TRUE
  )

  probability <- fit$votes[
    ,
    CASE_LEVEL
  ]

  roc_object <- calculate_roc(
    y,
    probability
  )

  list(
    fit = fit,
    probability = probability,
    roc = roc_object,
    auc =
      as.numeric(
        pROC::auc(
          roc_object
        )
      )
  )
}


RF_RESULTS <- list()

for (
  model_name in
  names(
    MODEL_X
  )
) {

  cat(
    "Running RF:",
    model_name,
    "\n"
  )

  RF_RESULTS[[model_name]] <-
    fit_balanced_rf(
      MODEL_X[[model_name]],
      Y
    )

  cat(
    "AUC =",
    sprintf(
      "%.4f",
      RF_RESULTS[[model_name]]$auc
    ),
    "\n"
  )
}


AUC_TABLE <- tibble(
  model = c(
    "Covariates",
    "Covariates + abundance",
    "Covariates + SNP",
    "Covariates + abundance + SNP"
  ),
  auc = c(
    RF_RESULTS$Covariates$auc,
    RF_RESULTS$Covariates_abundance$auc,
    RF_RESULTS$Covariates_SNP$auc,
    RF_RESULTS$Covariates_abundance_SNP$auc
  )
)

print(
  AUC_TABLE
)

write_csv(
  AUC_TABLE,
  file.path(
    OUTDIR,
    "Figure2d_AUC.csv"
  )
)

prediction_table <- tibble(
  sample_id =
    analysis_df$sample_id,
  Group =
    as.character(
      analysis_df$Group
    ),
  Covariates =
    RF_RESULTS$Covariates$probability,
  Covariates_abundance =
    RF_RESULTS$Covariates_abundance$probability,
  Covariates_SNP =
    RF_RESULTS$Covariates_SNP$probability,
  Covariates_abundance_SNP =
    RF_RESULTS$Covariates_abundance_SNP$probability
)

write_csv(
  prediction_table,
  file.path(
    OUTDIR,
    "Figure2d_OOB_predictions.csv"
  )
)


roc_list <- list(
  RF_RESULTS$Covariates$roc,
  RF_RESULTS$Covariates_abundance$roc,
  RF_RESULTS$Covariates_SNP$roc,
  RF_RESULTS$Covariates_abundance_SNP$roc
)

names(
  roc_list
) <- c(
  paste0(
    "Covariates = ",
    sprintf(
      "%.3f",
      RF_RESULTS$Covariates$auc
    )
  ),
  paste0(
    "Covariates + abundance = ",
    sprintf(
      "%.3f",
      RF_RESULTS$Covariates_abundance$auc
    )
  ),
  paste0(
    "Covariates + SNP = ",
    sprintf(
      "%.3f",
      RF_RESULTS$Covariates_SNP$auc
    )
  ),
  paste0(
    "Covariates + abundance + SNP = ",
    sprintf(
      "%.3f",
      RF_RESULTS$Covariates_abundance_SNP$auc
    )
  )
)


p_d <- ggroc(
  roc_list,
  legacy.axes = TRUE,
  linewidth = 0.9
) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +

  labs(
    x = "1 - Specificity",
    y = "Sensitivity"
  ) +

  coord_equal() +

  theme_classic(
    base_size = 9
  ) +

  theme(
    legend.title =
      element_blank(),
    legend.position =
      c(
        0.68,
        0.20
      ),
    legend.text =
      element_text(
        size = 6.5
      ),
    legend.background =
      element_rect(
        fill = "white",
        color = NA
      )
  )


save_panel(
  p_d,
  "Figure2d_603SNP_ROC_FINAL",
  4,
  3.7
)


###############################################################################
# Free large full-VCF objects before tree analysis
###############################################################################

rm(
  gt_all,
  geno_all_binary,
  gt_603,
  geno_603,
  vcf_603,
  geno_df,
  X_SNP
)

gc()


###############################################################################
# ============================================================================
# FIGURE 2e
# Six candidate genes from gene-level enrichment analysis
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 2e\n")
cat("============================================================\n")

gene_data <- read_csv(
  file.path(
    ROOT,
    FIG2E_GENE_FILE
  ),
  show_col_types = FALSE
)

gene_clean <- gene_data %>%
  filter(
    !is.na(
      unique_phenotypes
    ),
    !is.na(
      gene_id
    )
  ) %>%
  mutate(
    enrichment_pvalue =
      ifelse(
        is.na(
          enrichment_pvalue
        ),
        1,
        enrichment_pvalue
      ),
    log10_p =
      case_when(
        enrichment_pvalue <= 0 ~ 10,
        enrichment_pvalue >= 1 ~ 0,
        TRUE ~
          -log10(
            enrichment_pvalue
          )
      ),
    enrichment_ratio =
      ifelse(
        is.na(
          enrichment_ratio
        ),
        0,
        enrichment_ratio
      ),
    gene_highlight =
      case_when(
        unique_phenotypes == 8 &
          !is.na(
            fdr
          ) &
          fdr < 0.05 ~
          "8 Phenotypes (Significant)",
        TRUE ~
          "All Genes"
      )
  ) %>%
  filter(
    log10_p <= 10
  )

core_genes <- gene_clean %>%
  filter(
    gene_highlight ==
      "8 Phenotypes (Significant)"
  )

cat(
  "Candidate genes highlighted =",
  nrow(
    core_genes
  ),
  "\n"
)

print(
  core_genes[
    ,
    c(
      "gene_id",
      "enrichment_ratio",
      "log10_p"
    )
  ]
)

x_seq <- seq(
  min(
    gene_clean$enrichment_ratio,
    na.rm = TRUE
  ),
  max(
    gene_clean$enrichment_ratio,
    na.rm = TRUE
  ),
  length.out = 200
)

fit_all <- gam(
  log10_p ~
    s(
      enrichment_ratio
    ),
  data =
    gene_clean
)

pred_all <- predict(
  fit_all,
  newdata =
    data.frame(
      enrichment_ratio =
        x_seq
    ),
  se.fit = TRUE
)

trend_df <- data.frame(
  enrichment_ratio =
    x_seq,
  fit =
    pred_all$fit,
  lower =
    pred_all$fit -
    1.96 *
    pred_all$se.fit,
  upper =
    pred_all$fit +
    1.96 *
    pred_all$se.fit
)

eq_text <- paste0(
  "R² = ",
  round(
    summary(
      fit_all
    )$r.sq,
    3
  )
)


p_e <- ggplot() +

  geom_ribbon(
    data = trend_df,
    aes(
      x =
        enrichment_ratio,
      ymin =
        lower,
      ymax =
        upper
    ),
    fill = "#E8E8E8",
    alpha = 0.4
  ) +

  geom_point(
    data =
      gene_clean %>%
      filter(
        gene_highlight ==
          "All Genes"
      ),
    aes(
      x =
        enrichment_ratio,
      y =
        log10_p
    ),
    fill = "#2D69C4",
    color = "white",
    shape = 21,
    size = 2.3,
    stroke = 0.25,
    alpha = 0.7
  ) +

  geom_point(
    data =
      core_genes,
    aes(
      x =
        enrichment_ratio,
      y =
        log10_p
    ),
    fill = "#CC2529",
    color = "white",
    shape = 21,
    size = 3.2,
    stroke = 0.4
  ) +

  geom_line(
    data =
      trend_df,
    aes(
      x =
        enrichment_ratio,
      y =
        fit
    ),
    color = "#1F1F1F",
    linewidth = 1
  ) +

  geom_text_repel(
    data =
      core_genes,
    aes(
      x =
        enrichment_ratio,
      y =
        log10_p,
      label =
        gene_id
    ),
    color = "#CC2529",
    size = 2.7,
    fontface = "bold.italic",
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.15,
    min.segment.length = 0
  ) +

  annotate(
    "text",
    x =
      max(
        gene_clean$enrichment_ratio,
        na.rm = TRUE
      ) *
      0.70,
    y =
      max(
        gene_clean$log10_p,
        na.rm = TRUE
      ) *
      0.92,
    label =
      eq_text,
    size = 3
  ) +

  labs(
    x =
      "Enrichment ratio",
    y =
      expression(
        -log[10](
          P
        )
      )
  ) +

  theme_bw(
    base_size = 9
  ) +

  theme(
    panel.grid.major.x =
      element_blank(),
    panel.grid.major.y =
      element_line(
        color = "#E0E0E0",
        linewidth = 0.2
      ),
    panel.grid.minor =
      element_blank(),
    panel.border =
      element_rect(
        color = "black",
        linewidth = 0.6,
        fill = NA
      ),
    axis.title =
      element_text(
        size = 9,
        face = "bold"
      ),
    axis.text =
      element_text(
        size = 8,
        color = "black"
      )
  )


save_panel(
  p_e,
  "Figure2e_gene_enrichment_six_candidates",
  4,
  4
)


###############################################################################
# ============================================================================
# FIGURE 2f / 2g / 2h / 2i
# 85-SNP phylogeny, UMMC enrichment, AF differences and phenotype differences
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("FIGURE 2f-i\n")
cat("============================================================\n")


###############################################################################
# 2f-i Step 1. Tree and phenotype metadata
###############################################################################

tr <- read.tree(
  file.path(
    ROOT,
    TREE_FILE
  )
)

meta_df <- read_csv(
  file.path(
    ROOT,
    PHENO_TREE_FILE
  ),
  show_col_types = FALSE
) %>%
  filter(
    sample %in%
      tr$tip.label
  ) %>%
  drop_na(
    Group
  ) %>%
  mutate(
    Group =
      normalize_group(
        Group
      )
  )

meta_clean <- meta_df %>%
  mutate(
    HbA1c =
      as.numeric(
        HbA1c
      ),
    BMI =
      as.numeric(
        BMI
      ),
    Waist =
      as.numeric(
        `Waist circumference`
      ),
    Hominis =
      as.numeric(
        `Hominis abundance`
      ),
    Triglycerides =
      as.numeric(
        `Fasting plasma triglycerides (mmol/L)`
      ),
    CRP =
      as.numeric(
        `Fasting plasma CRP (mg/L)`
      ),
    SBP =
      as.numeric(
        `Systolic blood pressure (mmHg)`
      ),
    DBP =
      as.numeric(
        `Diastolic blood pressure (mmHg)`
      ),
    Adiponectin =
      as.numeric(
        `Fasting plasma adiponectin (mg/L)`
      )
  ) %>%
  drop_na(
    HbA1c,
    BMI,
    Waist,
    Hominis,
    Triglycerides,
    CRP,
    SBP,
    DBP,
    Adiponectin
  )


tree_layout <- fortify(
  tr
)

tips <- tree_layout %>%
  filter(
    isTip
  ) %>%
  filter(
    label %in%
      meta_clean$sample
  ) %>%
  left_join(
    meta_clean %>%
      select(
        sample,
        Group
      ),
    by = c(
      "label" =
        "sample"
    )
  ) %>%
  rename(
    angle_y =
      y
  )

total_y_range <-
  max(
    tips$angle_y
  ) -
  min(
    tips$angle_y
  )

angle_data <- tips %>%
  mutate(
    angle_degrees =
      (
        angle_y -
        min(
          angle_y
        )
      ) /
      total_y_range *
      360,
    group =
      Group
  ) %>%
  select(
    label,
    angle_degrees,
    group
  )


###############################################################################
# 2g Step 2. Sliding-window UMMC enrichment
###############################################################################

window_size <- 30
step_size <- 5

total_samples <- nrow(
  angle_data
)

total_umcc <- sum(
  angle_data$group ==
    CASE_LEVEL
)

total_hc <-
  total_samples -
  total_umcc

overall_umcc_prop <-
  total_umcc /
  total_samples *
  100


hypergeom_test <- function(
    observed_umcc,
    window_samples,
    total_umcc,
    total_samples
) {

  expected_umcc <-
    window_samples *
    (
      total_umcc /
        total_samples
    )

  p_value <- phyper(
    observed_umcc - 1,
    total_umcc,
    total_samples -
      total_umcc,
    window_samples,
    lower.tail = FALSE
  )

  enrichment_ratio <-
    observed_umcc /
    expected_umcc

  list(
    observed =
      observed_umcc,
    expected =
      expected_umcc,
    enrichment =
      enrichment_ratio,
    p_value =
      p_value
  )
}


n_windows <- length(
  seq(
    0,
    360 -
      window_size,
    by =
      step_size
  )
)

alpha_corrected <-
  0.05 /
  n_windows

all_windows <- bind_rows(
  lapply(
    seq(
      0,
      360 -
        window_size,
      by =
        step_size
    ),
    function(start_angle) {

      end_angle <-
        start_angle +
        window_size

      window_samples_df <- angle_data %>%
        filter(
          angle_degrees >=
            start_angle,
          angle_degrees <=
            end_angle
        )

      window_total <- nrow(
        window_samples_df
      )

      if (
        window_total ==
        0
      ) {
        return(NULL)
      }

      window_umcc <- sum(
        window_samples_df$group ==
          CASE_LEVEL
      )

      test_result <- hypergeom_test(
        window_umcc,
        window_total,
        total_umcc,
        total_samples
      )

      tibble(
        start_angle =
          start_angle,
        end_angle =
          end_angle,
        window_center =
          (
            start_angle +
              end_angle
          ) / 2,
        total_samples =
          window_total,
        observed_umcc =
          window_umcc,
        expected_umcc =
          test_result$expected,
        enrichment =
          test_result$enrichment,
        p_value =
          test_result$p_value,
        significant =
          test_result$p_value <
          alpha_corrected,
        umcc_proportion =
          window_umcc /
          window_total *
          100
      )
    }
  )
)


significant_windows <- all_windows %>%
  filter(
    significant
  ) %>%
  arrange(
    start_angle
  )

cat(
  "Significant windows =",
  nrow(
    significant_windows
  ),
  "\n"
)


###############################################################################
# Merge overlapping significant windows
###############################################################################

continuous_regions <- list()

if (
  nrow(
    significant_windows
  ) >
  0
) {

  current_region <- list(
    start_angle =
      significant_windows$start_angle[1],
    end_angle =
      significant_windows$end_angle[1],
    window_count =
      1,
    max_enrichment =
      significant_windows$enrichment[1],
    min_p_value =
      significant_windows$p_value[1]
  )

  if (
    nrow(
      significant_windows
    ) >
    1
  ) {
    for (
      i in 2:nrow(
        significant_windows
      )
    ) {

      curr_start <-
        significant_windows$start_angle[i]

      if (
        curr_start <=
        current_region$end_angle +
        step_size
      ) {

        current_region$end_angle <-
          max(
            current_region$end_angle,
            significant_windows$end_angle[i]
          )

        current_region$window_count <-
          current_region$window_count +
          1

        current_region$max_enrichment <-
          max(
            current_region$max_enrichment,
            significant_windows$enrichment[i]
          )

        current_region$min_p_value <-
          min(
            current_region$min_p_value,
            significant_windows$p_value[i]
          )

      } else {

        continuous_regions[[
          length(
            continuous_regions
          ) +
          1
        ]] <- current_region

        current_region <- list(
          start_angle =
            significant_windows$start_angle[i],
          end_angle =
            significant_windows$end_angle[i],
          window_count =
            1,
          max_enrichment =
            significant_windows$enrichment[i],
          min_p_value =
            significant_windows$p_value[i]
        )
      }
    }
  }

  continuous_regions[[
    length(
      continuous_regions
    ) +
    1
  ]] <- current_region
}

cat(
  "Continuous enriched regions =",
  length(
    continuous_regions
  ),
  "\n"
)

if (
  length(
    continuous_regions
  ) <
  2
) {
  stop(
    "Expected at least two significant UMMC-enriched regions. ",
    "No manual reference region will be fabricated. Please audit tree/window inputs."
  )
}


###############################################################################
# Define region objects
###############################################################################

build_region <- function(
    region_info
) {

  region_samples <- angle_data %>%
    filter(
      angle_degrees >=
        region_info$start_angle,
      angle_degrees <=
        region_info$end_angle
    )

  region_total <- nrow(
    region_samples
  )

  region_umcc <- sum(
    region_samples$group ==
      CASE_LEVEL
  )

  test_result <- hypergeom_test(
    region_umcc,
    region_total,
    total_umcc,
    total_samples
  )

  list(
    start_angle =
      region_info$start_angle,
    end_angle =
      region_info$end_angle,
    total_samples =
      region_total,
    umcc_observed =
      region_umcc,
    umcc_proportion =
      region_umcc /
      region_total,
    enrichment =
      test_result$enrichment,
    p_value =
      test_result$p_value,
    sample_names =
      region_samples$label
  )
}


region1 <- build_region(
  continuous_regions[[1]]
)

region2 <- build_region(
  continuous_regions[[2]]
)


###############################################################################
# 2f Step 3. Circular phylogenetic tree and phenotype rings
###############################################################################

p_f <- ggtree(
  tr,
  layout = "circular",
  linewidth = 0.7,
  linetype = "solid",
  open.angle = 5,
  branch.length =
    "branch.length"
) %<+%
  (
    meta_clean %>%
    select(
      sample,
      Group
    )
  ) +

  aes(
    color =
      Group
  ) +

  scale_color_manual(
    values = c(
      "HC" =
        "#2E86AB",
      "UMMC" =
        "#A23B72"
    ),
    name = NULL
  )


tips_plot <- tree_layout %>%
  filter(
    isTip
  ) %>%
  filter(
    label %in%
      meta_clean$sample
  ) %>%
  left_join(
    meta_clean,
    by = c(
      "label" =
        "sample"
    )
  )


ring_width <- 0.35
ring_spacing <- 0.05

max_tree_x <- max(
  tips_plot$x
)

extend_line_length <- 0.3

ring_vars <- c(
  "HbA1c",
  "BMI",
  "Waist",
  "Triglycerides",
  "CRP",
  "SBP",
  "DBP",
  "Adiponectin",
  "Hominis"
)

ring_x <- setNames(
  max_tree_x +
    extend_line_length +
    (
      seq_along(
        ring_vars
      ) -
      1
    ) *
    (
      ring_width +
        ring_spacing
    ) +
    ring_width / 2,
  ring_vars
)


p_f <- p_f +

  geom_segment(
    data =
      tips_plot,
    aes(
      x =
        x,
      xend =
        max_tree_x +
        extend_line_length,
      y =
        y,
      yend =
        y,
      color =
        Group
    ),
    linewidth = 0.35,
    inherit.aes = FALSE
  )


base_colors <- list(
  HbA1c =
    c(
      "#f3f3f3",
      "#33c5b2",
      "#024e52"
    ),
  BMI =
    c(
      "#f3f3f3",
      "#8a83a0",
      "#776f76"
    ),
  Waist =
    c(
      "#f3f3f3",
      "#32a4b4",
      "#024e52"
    ),
  Triglycerides =
    c(
      "#f3f3f3",
      "#9ad8c8",
      "#33c5b2"
    ),
  CRP =
    c(
      "#f3f3f3",
      "#8f9092",
      "#776f76"
    ),
  SBP =
    c(
      "#f3f3f3",
      "#8a83a0",
      "#024e52"
    ),
  DBP =
    c(
      "#f3f3f3",
      "#8f9092",
      "#024e52"
    ),
  Adiponectin =
    c(
      "#f3f3f3",
      "#b8cdab",
      "#008585"
    ),
  Hominis =
    c(
      "#f3f3f3",
      "#32a4b4",
      "#026c2c"
    )
)


ring_titles <- c(
  HbA1c =
    "HbA1c",
  BMI =
    "BMI",
  Waist =
    "Waist",
  Triglycerides =
    "TG",
  CRP =
    "CRP",
  SBP =
    "SBP",
  DBP =
    "DBP",
  Adiponectin =
    "Adiponectin",
  Hominis =
    "R. hominis"
)


for (
  ring_var in
  ring_vars
) {

  vals <- tips_plot[[
    ring_var
  ]]

  p_f <- p_f +
    ggnewscale::new_scale_fill() +

    geom_tile(
      data =
        tips_plot,
      aes(
        x =
          ring_x[
            ring_var
          ],
        y =
          y,
        width =
          ring_width,
        height =
          0.98,
        fill =
          .data[[
            ring_var
          ]]
      ),
      inherit.aes = FALSE
    ) +

    scale_fill_gradientn(
      name =
        ring_titles[
          ring_var
        ],
      colors =
        base_colors[[
          ring_var
        ]],
      na.value =
        "#EEEEEE",
      limits = c(
        min(
          vals,
          na.rm = TRUE
        ),
        max(
          vals,
          na.rm = TRUE
        )
      ),
      oob =
        scales::squish
    )
}


###############################################################################
# Shade the two UMMC-enriched regions
###############################################################################

y_min <- min(
  tips_plot$y
)

y_max <- max(
  tips_plot$y
)

deg_to_y <- function(deg) {
  y_min +
    (
      deg /
        360
    ) *
    (
      y_max -
        y_min
    )
}

fan_inner_radius <-
  max_tree_x +
  extend_line_length

fan_outer_radius <-
  max(
    ring_x
  ) +
  0.2

for (
  i in seq_along(
    continuous_regions[
      1:2
    ]
  )
) {

  region <-
    continuous_regions[[i]]

  p_f <- p_f +

    geom_rect(
      data =
        data.frame(
          xmin =
            fan_inner_radius,
          xmax =
            fan_outer_radius,
          ymin =
            deg_to_y(
              region$start_angle
            ),
          ymax =
            deg_to_y(
              region$end_angle
            )
        ),
      aes(
        xmin =
          xmin,
        xmax =
          xmax,
        ymin =
          ymin,
        ymax =
          ymax
      ),
      fill =
        "#E84A4A",
      alpha =
        0.14,
      color =
        NA,
      inherit.aes =
        FALSE
    )
}


p_f <- p_f +

  coord_polar(
    theta = "y",
    start =
      pi / 2 -
      (
        5 *
        pi /
        180
      ) /
      2,
    clip =
      "off"
  ) +

  xlim(
    0,
    max(
      ring_x
    ) +
      0.8
  ) +

  theme_void() +

  theme(
    legend.box =
      "vertical",
    legend.spacing.y =
      unit(
        0.15,
        "cm"
      ),
    legend.text =
      element_text(
        size = 5.5
      ),
    legend.title =
      element_text(
        size = 6,
        face = "bold"
      ),
    plot.margin =
      margin(
        10,
        10,
        10,
        10
      )
  )


save_panel(
  p_f,
  "Figure2f_85SNP_phylogenetic_tree",
  8,
  8
)


###############################################################################
# 2g Sliding-window curve
###############################################################################

p_g <- ggplot(
  all_windows,
  aes(
    x =
      window_center
  )
) +

  geom_rect(
    data =
      tibble(
        xmin = c(
          region1$start_angle,
          region2$start_angle
        ),
        xmax = c(
          region1$end_angle,
          region2$end_angle
        ),
        ymin =
          -Inf,
        ymax =
          Inf
      ),
    aes(
      xmin =
        xmin,
      xmax =
        xmax,
      ymin =
        ymin,
      ymax =
        ymax
    ),
    inherit.aes =
      FALSE,
    fill =
      "#A23B72",
    alpha =
      0.08
  ) +

  geom_hline(
    yintercept =
      overall_umcc_prop,
    color =
      "#2E86AB",
    linetype =
      "dashed",
    linewidth =
      0.5
  ) +

  geom_line(
    aes(
      y =
        umcc_proportion,
      color =
        "UMMC proportion"
    ),
    linewidth =
      0.9
  ) +

  # Enrichment ratio is rescaled to the primary percentage axis for plotting.
  # Because enrichment = local UMMC proportion / overall UMMC proportion,
  # multiplying by the overall UMMC percentage gives the corresponding
  # position on the primary y-axis. The secondary axis reverses this mapping.
  geom_line(
    aes(
      y =
        enrichment *
        overall_umcc_prop,
      color =
        "Enrichment ratio"
    ),
    linewidth =
      0.75,
    linetype =
      "dashed"
  ) +

  geom_point(
    data =
      significant_windows,
    aes(
      y =
        observed_umcc /
        total_samples *
        100
    ),
    color =
      "#C70039",
    size =
      1.5
  ) +

  scale_color_manual(
    values = c(
      "UMMC proportion" =
        "#A23B72",
      "Enrichment ratio" =
        "#2E86AB"
    )
  ) +

  scale_x_continuous(
    limits = c(
      0,
      360
    ),
    breaks =
      seq(
        0,
        360,
        by =
          60
      )
  ) +

  scale_y_continuous(
    limits = c(
      0,
      100
    ),
    sec.axis =
      sec_axis(
        trans =
          ~ . /
          overall_umcc_prop,
        name =
          "Enrichment ratio"
      )
  ) +

  labs(
    x =
      "Angle position (degrees)",
    y =
      "UMMC proportion (%)",
    color =
      NULL
  ) +

  theme_classic(
    base_size = 8
  ) +

  theme(
    legend.position =
      c(
        0.28,
        0.88
      ),
    legend.background =
      element_rect(
        fill = "white",
        color = NA
      ),
    legend.text =
      element_text(
        size = 6.5
      ),
    axis.title =
      element_text(
        size = 8
      ),
    axis.text =
      element_text(
        size = 7
      )
  )


save_panel(
  p_g,
  "Figure2g_UMMC_sliding_window",
  4,
  3.2
)


###############################################################################
# 2h 85 candidate SNP AF differences
###############################################################################

vcf_85 <- read.vcfR(
  file.path(
    ROOT,
    CANDIDATE_VCF_FILE
  ),
  verbose = FALSE
)

if (
  nrow(
    vcf_85@fix
  ) !=
  EXPECTED_CANDIDATE_SNP_N
) {
  warning(
    "Expected candidate VCF to contain 85 SNPs; detected ",
    nrow(
      vcf_85@fix
    )
  )
}

geno_85_raw <- extract.gt(
  vcf_85,
  element = "GT"
)

geno_85_num <- encode_binary_gt(
  geno_85_raw
)


hot_samples <- unique(
  c(
    region1$sample_names,
    region2$sample_names
  )
)

umcc_samples <- meta_clean$sample[
  meta_clean$Group ==
    CASE_LEVEL
]

hc_samples <- meta_clean$sample[
  meta_clean$Group ==
    CONTROL_LEVEL
]

bg_samples <- setdiff(
  colnames(
    geno_85_num
  ),
  hot_samples
)

groups <- list(
  hot_umcc =
    intersect(
      hot_samples,
      umcc_samples
    ),
  bg_umcc =
    intersect(
      bg_samples,
      umcc_samples
    ),
  hot_hc =
    intersect(
      hot_samples,
      hc_samples
    ),
  bg_hc =
    intersect(
      bg_samples,
      hc_samples
    )
)


calc_af <- function(
    geno_mat,
    sample_list
) {

  sample_list <- intersect(
    sample_list,
    colnames(
      geno_mat
    )
  )

  if (
    length(
      sample_list
    ) ==
    0
  ) {
    return(
      rep(
        NA_real_,
        nrow(
          geno_mat
        )
      )
    )
  }

  sub_mat <- geno_mat[
    ,
    sample_list,
    drop = FALSE
  ]

  apply(
    sub_mat,
    1,
    function(x) {

      valid <-
        !is.na(
          x
        )

      if (
        sum(
          valid
        ) ==
        0
      ) {
        return(
          NA_real_
        )
      }

      mean(
        x[
          valid
        ] ==
        1
      )
    }
  )
}


af_hot_umcc <- calc_af(
  geno_85_num,
  groups$hot_umcc
)

af_bg_umcc <- calc_af(
  geno_85_num,
  groups$bg_umcc
)

af_hot_hc <- calc_af(
  geno_85_num,
  groups$hot_hc
)

af_bg_hc <- calc_af(
  geno_85_num,
  groups$bg_hc
)


af_df <- tibble(
  SNP =
    rownames(
      geno_85_num
    ),
  hot_umcc_af =
    af_hot_umcc,
  bg_umcc_af =
    af_bg_umcc,
  hot_hc_af =
    af_hot_hc,
  bg_hc_af =
    af_bg_hc,
  af_diff =
    af_hot_umcc -
    af_bg_umcc
)


p_vals <- vapply(
  seq_len(
    nrow(
      geno_85_num
    )
  ),
  function(i) {

    hot_geno <-
      geno_85_num[
        i,
        intersect(
          groups$hot_umcc,
          colnames(
            geno_85_num
          )
        )
      ]

    bg_geno <-
      geno_85_num[
        i,
        intersect(
          groups$bg_umcc,
          colnames(
            geno_85_num
          )
        )
      ]

    hot_geno <- hot_geno[
      !is.na(
        hot_geno
      )
    ]

    bg_geno <- bg_geno[
      !is.na(
        bg_geno
      )
    ]

    if (
      length(
        hot_geno
      ) ==
      0 ||
      length(
        bg_geno
      ) ==
      0
    ) {
      return(
        NA_real_
      )
    }

    tbl <- matrix(
      c(
        sum(
          hot_geno ==
            1
        ),
        sum(
          hot_geno ==
            0
        ),
        sum(
          bg_geno ==
            1
        ),
        sum(
          bg_geno ==
            0
        )
      ),
      nrow = 2,
      byrow = TRUE
    )

    tryCatch(
      fisher.test(
        tbl,
        simulate.p.value = TRUE,
        B = 10000
      )$p.value,
      error =
        function(e) {
          NA_real_
        }
    )
  },
  numeric(1)
)


af_df$p_value <- p_vals

af_df$p_adj <- p.adjust(
  af_df$p_value,
  method = "BH"
)

af_df$significant <-
  !is.na(
    af_df$p_adj
  ) &
  af_df$p_adj <
  0.05

write_csv(
  af_df,
  file.path(
    OUTDIR,
    "Figure2h_85SNP_AF_analysis.csv"
  )
)


volcano_df <- af_df %>%
  mutate(
    log_p =
      -log10(
        pmax(
          p_adj,
          .Machine$double.xmin
        )
      ),
    group =
      case_when(
        significant &
          af_diff >
          0 ~
          "Higher in enriched UMMC",
        significant &
          af_diff <
          0 ~
          "Lower in enriched UMMC",
        TRUE ~
          "Not significant"
      )
  )


p_h <- ggplot(
  volcano_df,
  aes(
    x =
      af_diff,
    y =
      log_p,
    color =
      group
  )
) +

  geom_point(
    size = 1.8,
    alpha = 0.8,
    na.rm = TRUE
  ) +

  geom_hline(
    yintercept =
      -log10(
        0.05
      ),
    linetype =
      "dashed",
    color =
      "gray50",
    linewidth =
      0.4
  ) +

  geom_vline(
    xintercept =
      0,
    color =
      "black",
    linewidth =
      0.4
  ) +

  geom_text_repel(
    data =
      volcano_df %>%
      filter(
        significant
      ),
    aes(
      label =
        SNP
    ),
    size = 2.2,
    max.overlaps = 20,
    show.legend = FALSE
  ) +

  scale_color_manual(
    values = c(
      "Higher in enriched UMMC" =
        "#A23B72",
      "Lower in enriched UMMC" =
        "#2E86AB",
      "Not significant" =
        "#999999"
    )
  ) +

  labs(
    x =
      "AF difference\n(enriched - background)",
    y =
      expression(
        -log[10](
          adjusted ~ P
        )
      ),
    color =
      NULL
  ) +

  theme_classic(
    base_size = 8
  ) +

  theme(
    legend.position =
      "none",
    axis.title =
      element_text(
        size = 8
      ),
    axis.text =
      element_text(
        size = 7
      )
  )


save_panel(
  p_h,
  "Figure2h_85SNP_AF_volcano",
  4,
  3.2
)


###############################################################################
# 2i Phenotype comparisons
###############################################################################

umcc_all_samples <- meta_df$sample[
  normalize_group(
    meta_df$Group
  ) ==
  CASE_LEVEL
]

hot_umcc_samples <- intersect(
  umcc_all_samples,
  hot_samples
)

bg_umcc_samples <- setdiff(
  umcc_all_samples,
  hot_umcc_samples
)


pheno_data_umcc <- meta_df %>%
  filter(
    normalize_group(
      Group
    ) ==
    CASE_LEVEL
  ) %>%
  mutate(
    Region_UMCC =
      case_when(
        sample %in%
          hot_umcc_samples ~
          "Enriched",
        TRUE ~
          "Background"
      ),
    HbA1c =
      as.numeric(
        HbA1c
      ),
    BMI =
      as.numeric(
        BMI
      ),
    Waist =
      as.numeric(
        `Waist circumference`
      ),
    Triglycerides =
      as.numeric(
        `Fasting plasma triglycerides (mmol/L)`
      ),
    CRP =
      as.numeric(
        `Fasting plasma CRP (mg/L)`
      ),
    SBP =
      as.numeric(
        `Systolic blood pressure (mmHg)`
      ),
    DBP =
      as.numeric(
        `Diastolic blood pressure (mmHg)`
      ),
    Adiponectin =
      as.numeric(
        `Fasting plasma adiponectin (mg/L)`
      )
  )


target_phenotypes <- c(
  "HbA1c",
  "BMI",
  "CRP",
  "SBP",
  "Waist",
  "DBP",
  "Triglycerides",
  "Adiponectin"
)

phenotype_labels <- c(
  HbA1c =
    "HbA1c",
  BMI =
    "BMI",
  CRP =
    "C-reactive protein",
  SBP =
    "Systolic blood pressure",
  Waist =
    "Waist circumference",
  DBP =
    "Diastolic blood pressure",
  Triglycerides =
    "Triglycerides",
  Adiponectin =
    "Adiponectin"
)

plot_list_i <- list()
stats_list_i <- list()


for (
  phenotype in
  target_phenotypes
) {

  pheno_single <- pheno_data_umcc %>%
    select(
      sample,
      Region_UMCC,
      all_of(
        phenotype
      )
    ) %>%
    drop_na(
      all_of(
        phenotype
      )
    )

  pheno_single$Region_UMCC <- factor(
    pheno_single$Region_UMCC,
    levels = c(
      "Background",
      "Enriched"
    )
  )

  n_bg <- sum(
    pheno_single$Region_UMCC ==
      "Background"
  )

  n_hot <- sum(
    pheno_single$Region_UMCC ==
      "Enriched"
  )

  if (
    n_bg > 0 &&
    n_hot > 0
  ) {

    test_result <- wilcox.test(
      as.formula(
        paste(
          phenotype,
          "~ Region_UMCC"
        )
      ),
      data =
        pheno_single,
      exact =
        FALSE
    )

    p_val <-
      test_result$p.value

  } else {

    p_val <-
      NA_real_
  }

  p_label <- if (
    is.na(
      p_val
    )
  ) {
    "P = NA"
  } else if (
    p_val <
    0.001
  ) {
    "P < 0.001"
  } else {
    paste0(
      "P = ",
      formatC(
        p_val,
        format = "f",
        digits = 3
      )
    )
  }

  stats_list_i[[
    phenotype
  ]] <- tibble(
    Phenotype =
      phenotype,
    n_Background =
      n_bg,
    n_Enriched =
      n_hot,
    P_value =
      p_val
  )

  ymax <- max(
    pheno_single[[
      phenotype
    ]],
    na.rm = TRUE
  )

  yrange <- diff(
    range(
      pheno_single[[
        phenotype
      ]],
      na.rm = TRUE
    )
  )

  if (
    !is.finite(
      yrange
    ) ||
    yrange ==
    0
  ) {
    yrange <- 1
  }

  label_df <- tibble(
    Region_UMCC =
      factor(
        c(
          "Background",
          "Enriched"
        ),
        levels = c(
          "Background",
          "Enriched"
        )
      ),
    y =
      ymax +
      0.04 *
      yrange,
    label = c(
      paste0(
        "n = ",
        n_bg
      ),
      paste0(
        "n = ",
        n_hot
      )
    )
  )


  p_i_single <- ggplot(
    pheno_single,
    aes(
      x =
        Region_UMCC,
      y =
        .data[[
          phenotype
        ]],
      fill =
        Region_UMCC
    )
  ) +

    geom_boxplot(
      width = 0.6,
      alpha = 0.8,
      outlier.shape = NA,
      linewidth = 0.55
    ) +

    geom_jitter(
      width = 0.15,
      size = 1.0,
      alpha = 0.65,
      shape = 21,
      stroke = 0
    ) +

    scale_fill_manual(
      values = c(
        "Background" =
          "#2E86AB",
        "Enriched" =
          "#A23B72"
      )
    ) +

    geom_text(
      data =
        label_df,
      aes(
        x =
          Region_UMCC,
        y =
          y,
        label =
          label
      ),
      inherit.aes =
        FALSE,
      size =
        2.4
    ) +

    annotate(
      "text",
      x =
        1.5,
      y =
        ymax +
        0.13 *
        yrange,
      label =
        p_label,
      size =
        2.5
    ) +

    coord_cartesian(
      ylim = c(
        NA,
        ymax +
          0.20 *
          yrange
      )
    ) +

    labs(
      x =
        NULL,
      y =
        NULL,
      title =
        phenotype_labels[
          phenotype
        ]
    ) +

    theme_classic(
      base_size = 7
    ) +

    theme(
      plot.title =
        element_text(
          size = 7.2,
          face = "bold",
          hjust = 0.5
        ),
      axis.text.x =
        element_blank(),
      axis.ticks.x =
        element_blank(),
      legend.position =
        "none",
      axis.text.y =
        element_text(
          size = 6.2
        )
    )

  plot_list_i[[
    phenotype
  ]] <-
    p_i_single
}


stats_df_i <- bind_rows(
  stats_list_i
)

write_csv(
  stats_df_i,
  file.path(
    OUTDIR,
    "Figure2i_UMMC_subgroup_phenotype_stats.csv"
  )
)


p_i <- wrap_plots(
  plot_list_i[
    target_phenotypes
  ],
  ncol = 2,
  nrow = 4
)


ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure2i_UMMC_subgroup_phenotypes.pdf"
    ),
  plot =
    p_i,
  width =
    5,
  height =
    7,
  units =
    "in",
  device =
    grDevices::cairo_pdf,
  bg =
    "white"
)

ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure2i_UMMC_subgroup_phenotypes.png"
    ),
  plot =
    p_i,
  width =
    5,
  height =
    7,
  units =
    "in",
  dpi =
    600,
  bg =
    "white"
)


###############################################################################
# ============================================================================
# FIGURE 2 FINAL COMBINATION
# Layout approximates the current manuscript Figure 2:
#
# Top:
#   a | b c
#     | d e
#
# Bottom:
#   f | g | i
#     | h |
# ============================================================================
###############################################################################

cat("\n============================================================\n")
cat("ASSEMBLING FINAL FIGURE 2\n")
cat("============================================================\n")


# Treat the eight mini-boxplots as one Figure 2i panel.
p_i_block <- patchwork::wrap_elements(
  full =
    p_i
)

top_right <- (
  p_b |
  p_c
) /
  (
    p_d |
    p_e
)

top_row <- (
  p_a |
  top_right
) +
  plot_layout(
    widths = c(
      1.55,
      1
    )
  )

middle_column <- (
  p_g /
  p_h
) +
  plot_layout(
    heights = c(
      1,
      1
    )
  )

bottom_row <- (
  p_f |
  middle_column |
  p_i_block
) +
  plot_layout(
    widths = c(
      1.65,
      0.9,
      1.05
    )
  )

Figure2_FINAL <- (
  top_row /
  bottom_row
) +
  plot_layout(
    heights = c(
      1,
      1.12
    )
  ) +
  plot_annotation(
    tag_levels = "a",
    theme =
      theme(
        plot.tag =
          element_text(
            face = "bold",
            size = 12
          )
      )
  )


ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure2_FINAL_combined.pdf"
    ),
  plot =
    Figure2_FINAL,
  width =
    14,
  height =
    10,
  units =
    "in",
  device =
    grDevices::cairo_pdf,
  bg =
    "white",
  limitsize =
    FALSE
)

ggsave(
  filename =
    file.path(
      OUTDIR,
      "Figure2_FINAL_combined.png"
    ),
  plot =
    Figure2_FINAL,
  width =
    14,
  height =
    10,
  units =
    "in",
  dpi =
    600,
  bg =
    "white",
  limitsize =
    FALSE
)


###############################################################################
# 8. Final QC summary
###############################################################################

final_qc <- tibble(
  Item = c(
    "Figure2a_7or8_trait_genes",
    "Figure2c_participants",
    "Figure2c_t_test_P",
    "Figure2d_7or8_trait_genes",
    "Figure2d_selected_SNPs",
    "Figure2d_ROC_participants",
    "Figure2d_AUC_covariates",
    "Figure2d_AUC_covariates_abundance",
    "Figure2d_AUC_covariates_SNP",
    "Figure2d_AUC_full",
    "Figure2e_candidate_genes",
    "Figure2g_significant_windows",
    "Figure2g_continuous_regions",
    "Figure2h_candidate_SNPs",
    "Figure2i_phenotypes"
  ),
  Value = c(
    nrow(
      selected_genes
    ),
    nrow(
      fig2c_df
    ),
    fig2c_p,
    nrow(
      snp_assoc_78
    ),
    length(
      selected_positions
    ),
    nrow(
      analysis_df
    ),
    RF_RESULTS$Covariates$auc,
    RF_RESULTS$Covariates_abundance$auc,
    RF_RESULTS$Covariates_SNP$auc,
    RF_RESULTS$Covariates_abundance_SNP$auc,
    nrow(
      core_genes
    ),
    nrow(
      significant_windows
    ),
    length(
      continuous_regions
    ),
    nrow(
      af_df
    ),
    length(
      target_phenotypes
    )
  )
)

write_csv(
  final_qc,
  file.path(
    OUTDIR,
    "Figure2_FINAL_QC_summary.csv"
  )
)

cat("\n============================================================\n")
cat("FIGURE 2 FINAL QC\n")
cat("============================================================\n")

print(
  final_qc
)


###############################################################################
# 9. Expected output gate
###############################################################################

expected_outputs <- c(
  "Figure2a_multi_phenotype_circular_GWAS.pdf",
  "Figure2b_GO_enrichment.pdf",
  "Figure2c_nonreference_allele_proportion.pdf",
  "Figure2d_603SNP_ROC_FINAL.pdf",
  "Figure2e_gene_enrichment_six_candidates.pdf",
  "Figure2f_85SNP_phylogenetic_tree.pdf",
  "Figure2g_UMMC_sliding_window.pdf",
  "Figure2h_85SNP_AF_volcano.pdf",
  "Figure2i_UMMC_subgroup_phenotypes.pdf",
  "Figure2_FINAL_combined.pdf"
)

output_exists <- file.exists(
  file.path(
    OUTDIR,
    expected_outputs
  )
)

output_gate <- tibble(
  File =
    expected_outputs,
  Status =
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
    "Figure2_FINAL_output_gate.csv"
  )
)


###############################################################################
# 10. Session information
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
# 11. Final report
###############################################################################

cat("\n============================================================\n")

if (
  all(
    output_exists
  )
) {
  cat("FIGURE2_CODE_STATUS=PASS\n")
} else {
  cat("FIGURE2_CODE_STATUS=FAIL\n")
}

cat("Output directory:\n")
cat(OUTDIR, "\n")

cat("============================================================\n")
