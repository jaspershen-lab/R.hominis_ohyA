###############################################################################
# Figure4_FINAL.R
# Figure 4b-g
#
# IMPORTANT:
# 1. Figure 4a is a schematic and is intentionally NOT included.
# 2. Run this script directly. The input directory can be overridden with
#    HUMAN_COHORT_FIGURE4_DATA_DIR.
#
# Final panels:
#   4b  META: disease-derived dGBS vs phenotype-derived dGBS
#   4c  META UMMC: phenotype-derived dGBS percentile vs BMI
#   4d  META UMMC: phenotype-derived dGBS percentile vs adiponectin
#   4e  META UMMC: phenotype-derived dGBS percentile vs CRP
#   4f  FBIP: longitudinal phenotype-derived dGBS (W0-W16)
#   4g  FBIP: delta dGBS vs delta HbA1c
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
LEGACY_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "\u56fe4R")
PORTABLE_DATA_DIR <- file.path(HUMAN_COHORT_ROOT, "data", "figure_4")
DEFAULT_DATA_DIR <- if (dir.exists(LEGACY_DATA_DIR)) LEGACY_DATA_DIR else PORTABLE_DATA_DIR
ROOT <- Sys.getenv("HUMAN_COHORT_FIGURE4_DATA_DIR", unset = DEFAULT_DATA_DIR)
ROOT <- normalizePath(ROOT, winslash = "/", mustWork = TRUE)
setwd(ROOT)

cat("\n============================================================\n")
cat("FIGURE 4 FINAL (b-g)\n")
cat("============================================================\n")
cat("Current working directory:\n")
cat(getwd(), "\n")
cat("============================================================\n\n")


###############################################################################
# 2. Packages
###############################################################################

required_packages <- c(
  "tidyverse",
  "data.table",
  "vcfR",
  "patchwork"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(vcfR)
  library(patchwork)
})


###############################################################################
# 3. Output directory
###############################################################################

OUTDIR <- file.path(
  HUMAN_COHORT_ROOT,
  "results",
  "figure_4"
)

DIR_FIG <- file.path(
  OUTDIR,
  "figures"
)

DIR_TABLE <- file.path(
  OUTDIR,
  "tables"
)

DIR_DATA <- file.path(
  OUTDIR,
  "plot_data"
)

dir.create(
  DIR_FIG,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  DIR_TABLE,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  DIR_DATA,
  recursive = TRUE,
  showWarnings = FALSE
)


###############################################################################
# 4. Input files
###############################################################################

# META
META_PHENO_FILE <- "Fig 4bc_META.csv"
META_SNP_FILE   <- "Fig 4bc_META.txt"
META_VCF_FILE   <- "Fig 4bc_META_final_filtered_vcf.vcf"

# FBIP: reconstruct Figure 4f
FBIP_SNP_FILE   <- "Fig 4b-d_FBIP.txt"
FBIP_VCF_FILE   <- "Fig 4b-d_FBIP_maf0.20011output.vcf"
FBIP_GROUP_FILE <- "Fig 4b-d_FBIP_group.csv"
FBIP_PHENO_FILE <- "Fig 4b-d_FBIP_phnotype_1.csv"

# FBIP: frozen longitudinal input used for Figure 4g
FBIP_LONG_FILE  <- "Fig 4ef_FBIP_longitudinal_with_dGBS.csv"


###############################################################################
# 5. Input gate
###############################################################################

required_files <- c(
  META_PHENO_FILE,
  META_SNP_FILE,
  META_VCF_FILE,
  FBIP_SNP_FILE,
  FBIP_VCF_FILE,
  FBIP_GROUP_FILE,
  FBIP_PHENO_FILE,
  FBIP_LONG_FILE
)

missing_files <- required_files[
  !file.exists(
    required_files
  )
]

if (length(missing_files) > 0) {

  cat("\nMissing Figure 4 input files:\n")
  print(missing_files)

  cat("\nFiles currently present:\n")
  print(
    list.files()
  )

  stop(
    "FIGURE4_INPUT_GATE=FAIL"
  )
}

cat("FIGURE4_INPUT_GATE=PASS\n\n")


###############################################################################
# 6. Global settings
###############################################################################

COLOR_HC   <- "#7FC8C3"
COLOR_UMMC <- "#8B89BC"

FINAL_WEIGHTS <- c(
  Waist = 1,
  TG = 1,
  BP = 1,
  HbA1c = 1
)

TIME_POINTS <- c(
  "W0",
  "W2",
  "W4",
  "W8",
  "W12",
  "W16"
)

TIME_COLORS <- c(
  "W0"  = "#8E7CC3",
  "W2"  = "#C8B6D2",
  "W4"  = "#E0E0F8",
  "W8"  = "#9ad8c8",
  "W12" = "#32A4B4",
  "W16" = "#5F78B6"
)

FIG_DPI <- 600


###############################################################################
# 7. Theme
###############################################################################

theme_fig4 <- function(base_size = 9) {

  theme_classic(
    base_size = base_size
  ) +

    theme(
      plot.background =
        element_rect(
          fill = "white",
          color = NA
        ),

      panel.background =
        element_rect(
          fill = "white",
          color = "black",
          linewidth = 0.55
        ),

      panel.grid =
        element_blank(),

      axis.line =
        element_line(
          color = "black",
          linewidth = 0.4
        ),

      axis.ticks =
        element_line(
          color = "black",
          linewidth = 0.4
        ),

      axis.text =
        element_text(
          color = "black",
          size = base_size
        ),

      axis.title =
        element_text(
          color = "black",
          size = base_size + 1
        ),

      plot.title =
        element_text(
          color = "black",
          size = base_size + 1,
          face = "bold",
          hjust = 0.5
        ),

      plot.subtitle =
        element_blank(),

      plot.tag =
        element_text(
          color = "black",
          size = base_size + 4,
          face = "bold"
        ),

      plot.tag.position =
        c(
          0.01,
          0.99
        ),

      legend.title =
        element_text(
          size = base_size
        ),

      legend.text =
        element_text(
          size = base_size - 1
        ),

      plot.margin =
        margin(
          3,
          3,
          3,
          3,
          "mm"
        )
    )
}


###############################################################################
# 8. Helper functions
###############################################################################

safe_zscore <- function(x) {

  x <- as.numeric(
    x
  )

  m <- mean(
    x,
    na.rm = TRUE
  )

  s <- sd(
    x,
    na.rm = TRUE
  )

  if (
    !is.finite(s) ||
    s == 0
  ) {

    z <- rep(
      NA_real_,
      length(x)
    )

    z[
      !is.na(x)
    ] <- 0

    return(
      z
    )
  }

  (
    x -
      m
  ) /
    s
}


get_mode <- function(x) {

  x2 <- x[
    !is.na(x)
  ]

  if (
    length(x2) ==
    0
  ) {
    return(0)
  }

  tab <- table(
    x2
  )

  as.numeric(
    names(
      tab
    )[
      which.max(
        tab
      )
    ]
  )
}


clean_sample_name <- function(x) {

  if (
    length(x) >
    1
  ) {

    return(
      vapply(
        x,
        clean_sample_name,
        character(1)
      )
    )
  }

  x <- as.character(
    x
  )

  x <- gsub(
    "\\.bam$",
    "",
    x
  )

  x <- gsub(
    "-clean$|_clean$|-clean\\.bam$|_clean\\.bam$",
    "",
    x
  )

  if (
    grepl(
      "_",
      x
    )
  ) {

    parts <- strsplit(
      x,
      "_"
    )[[1]]

    if (
      length(parts) >=
      2
    ) {

      x <- parts[1]
    }
  }

  x
}


normalize_group <- function(x) {

  x <- toupper(
    trimws(
      as.character(x)
    )
  )

  # Historical spelling normalization
  x[
    x ==
      "UMCC"
  ] <- "UMMC"

  x
}


extract_genotype_matrix <- function(
    vcf,
    selected_idx,
    vcf_positions
) {

  if (
    length(
      selected_idx
    ) ==
    0
  ) {

    stop(
      "No selected SNP positions were found in the VCF."
    )
  }

  gt_matrix <- extract.gt(
    vcf,
    element = "GT"
  )[
    selected_idx,
    ,
    drop = FALSE
  ]


  convert_gt <- function(gt) {

    if (
      is.na(gt)
    ) {
      return(
        NA_real_
      )
    }

    gt <- sub(
      ":.*$",
      "",
      gt
    )

    if (
      gt %in%
      c(
        "./.",
        ".|.",
        ".",
        ""
      )
    ) {
      return(
        NA_real_
      )
    }

    if (
      gt %in%
      c(
        "0/0",
        "0|0",
        "0"
      )
    ) {
      return(0)
    }

    if (
      gt %in%
      c(
        "1/1",
        "1|1",
        "1"
      )
    ) {
      return(1)
    }

    # Preserve the frozen binary genotype strategy:
    # heterozygous calls are treated as missing.
    if (
      gt %in%
      c(
        "0/1",
        "1/0",
        "0|1",
        "1|0"
      )
    ) {
      return(
        NA_real_
      )
    }

    NA_real_
  }


  geno_numeric <- apply(
    gt_matrix,
    c(
      1,
      2
    ),
    convert_gt
  )


  # Protect dimensions when only one SNP is retained
  if (
    is.null(
      dim(
        geno_numeric
      )
    )
  ) {

    geno_numeric <- matrix(
      geno_numeric,
      nrow = length(
        selected_idx
      ),
      dimnames = dimnames(
        gt_matrix
      )
    )
  }


  geno_df <- as.data.frame(
    t(
      geno_numeric
    )
  )


  colnames(
    geno_df
  ) <- paste0(
    "SNP_",
    vcf_positions[
      selected_idx
    ]
  )


  rownames(
    geno_df
  ) <- colnames(
    gt_matrix
  )


  geno_df
}


calculate_4comp_axis_equal <- function(
    data,
    weights = FINAL_WEIGHTS
) {

  data %>%

    mutate(
      Gender =
        as.character(
          Gender
        ),

      risk_Waist =
        case_when(
          is.na(
            Waist
          ) ~
            NA_integer_,

          Gender %in%
            c(
              "M",
              "Male",
              "male",
              "MALE"
            ) &
            Waist >=
            94 ~
            1L,

          Gender %in%
            c(
              "F",
              "Female",
              "female",
              "FEMALE"
            ) &
            Waist >=
            80 ~
            1L,

          TRUE ~
            0L
        ),

      risk_TG =
        case_when(
          is.na(
            TG
          ) ~
            NA_integer_,

          TG >=
            1.7 ~
            1L,

          TRUE ~
            0L
        ),

      risk_BP =
        case_when(
          is.na(
            Systolic
          ) |
            is.na(
              Diastolic
            ) ~
            NA_integer_,

          Systolic >=
            130 |
            Diastolic >=
            85 ~
            1L,

          TRUE ~
            0L
        ),

      risk_HbA1c =
        case_when(
          is.na(
            HbA1c
          ) ~
            NA_integer_,

          HbA1c >=
            5.7 ~
            1L,

          TRUE ~
            0L
        ),

      MetS_score =
        risk_Waist *
        weights[
          "Waist"
        ] +
        risk_TG *
        weights[
          "TG"
        ] +
        risk_BP *
        weights[
          "BP"
        ] +
        risk_HbA1c *
        weights[
          "HbA1c"
        ]
    ) %>%

    mutate(
      pheno_axis_z =
        safe_zscore(
          MetS_score
        )
    )
}


impute_mode_by_snps <- function(
    geno_df,
    snp_keep
) {

  snp_keep <- intersect(
    snp_keep,
    colnames(
      geno_df
    )
  )

  if (
    length(
      snp_keep
    ) ==
    0
  ) {

    stop(
      "No SNP columns available for mode imputation."
    )
  }

  geno2 <- geno_df[
    ,
    c(
      "sample",
      snp_keep
    ),
    drop = FALSE
  ]


  for (
    snp in
    snp_keep
  ) {

    mode_val <- get_mode(
      geno2[[
        snp
      ]]
    )

    geno2[[
      snp
    ]][
      is.na(
        geno2[[
          snp
        ]]
      )
    ] <- mode_val
  }

  geno2
}


calculate_dGBS <- function(
    geno_data,
    weights,
    prefix = "dGBS"
) {

  snp_cols <- intersect(
    weights$SNP,
    colnames(
      geno_data
    )
  )

  if (
    length(
      snp_cols
    ) ==
    0
  ) {

    stop(
      "No overlapping SNPs between genotype matrix and dGBS weights."
    )
  }


  w <- weights$Beta[
    match(
      snp_cols,
      weights$SNP
    )
  ]

  names(
    w
  ) <- snp_cols


  X <- as.matrix(
    geno_data[
      ,
      snp_cols,
      drop = FALSE
    ]
  )

  X[
    is.na(
      X
    )
  ] <- 0


  score <- rowSums(
    sweep(
      X,
      2,
      w,
      "*"
    ),
    na.rm = TRUE
  )


  out <- data.frame(
    sample =
      geno_data$sample,
    stringsAsFactors =
      FALSE
  )

  out[[
    prefix
  ]] <- as.numeric(
    score
  )

  out[[
    paste0(
      prefix,
      "_z"
    )
  ]] <- safe_zscore(
    score
  )

  out
}


train_SNP_weights_group_logistic <- function(
    geno_data,
    pheno_data,
    cohort_name = "META"
) {

  cat(
    "\n[",
    cohort_name,
    "] Train group-derived dGBS weights\n",
    sep = ""
  )


  df <- pheno_data %>%

    mutate(
      Group =
        normalize_group(
          Group
        )
    ) %>%

    filter(
      Group %in%
        c(
          "HC",
          "UMMC"
        )
    ) %>%

    mutate(
      case_control =
        ifelse(
          Group ==
            "UMMC",
          1,
          0
        )
    ) %>%

    transmute(
      sample =
        as.character(
          sample
        ),

      case_control =
        case_control,

      Age =
        as.numeric(
          Age
        ),

      Gender =
        factor(
          Gender
        )
    ) %>%

    drop_na()


  analysis_data <- geno_data %>%

    mutate(
      sample =
        as.character(
          sample
        )
    ) %>%

    inner_join(
      df,
      by =
        "sample"
    )


  snp_cols <- grep(
    "^SNP_",
    colnames(
      analysis_data
    ),
    value = TRUE
  )


  result_list <- vector(
    "list",
    length(
      snp_cols
    )
  )


  for (
    j in
    seq_along(
      snp_cols
    )
  ) {

    snp <- snp_cols[j]


    if (
      length(
        unique(
          na.omit(
            analysis_data[[
              snp
            ]]
          )
        )
      ) <
      2
    ) {

      next
    }


    result_list[[
      j
    ]] <- tryCatch(

      {

        fit <- glm(
          as.formula(
            paste(
              "case_control ~",
              snp,
              "+ Age + Gender"
            )
          ),

          data =
            analysis_data,

          family =
            binomial()
        )


        sm <- summary(
          fit
        )$coefficients


        if (
          !snp %in%
          rownames(
            sm
          )
        ) {

          return(
            NULL
          )
        }


        tibble(
          SNP =
            snp,

          Position =
            as.numeric(
              gsub(
                "^SNP_",
                "",
                snp
              )
            ),

          Beta =
            sm[
              snp,
              "Estimate"
            ],

          SE =
            sm[
              snp,
              "Std. Error"
            ],

          P =
            sm[
              snp,
              "Pr(>|z|)"
            ],

          Cohort =
            cohort_name,

          Method =
            "Group_Logistic"
        )
      },

      error =
        function(e) {

          NULL
        }
    )
  }


  out <- bind_rows(
    result_list
  )


  if (
    nrow(
      out
    ) ==
    0
  ) {

    stop(
      "No META group-derived SNP weights were successfully estimated."
    )
  }


  out %>%

    arrange(
      P
    ) %>%

    mutate(
      FDR =
        p.adjust(
          P,
          method =
            "fdr"
        )
    )
}


train_SNP_weights_axis_linear <- function(
    geno_data,
    pheno_scored,
    cohort_name = "META"
) {

  cat(
    "\n[",
    cohort_name,
    "] Train phenotype-derived dGBS weights\n",
    sep = ""
  )


  df <- pheno_scored %>%

    transmute(
      sample =
        as.character(
          sample
        ),

      pheno_axis_z =
        as.numeric(
          pheno_axis_z
        ),

      Age =
        as.numeric(
          Age
        ),

      Gender =
        factor(
          Gender
        )
    ) %>%

    drop_na()


  if (
    nrow(
      df
    ) <
    30
  ) {

    stop(
      "Too few samples for phenotype-axis SNP weight training."
    )
  }


  analysis_data <- geno_data %>%

    mutate(
      sample =
        as.character(
          sample
        )
    ) %>%

    inner_join(
      df,
      by =
        "sample"
    )


  snp_cols <- grep(
    "^SNP_",
    colnames(
      analysis_data
    ),
    value = TRUE
  )


  result_list <- vector(
    "list",
    length(
      snp_cols
    )
  )


  for (
    j in
    seq_along(
      snp_cols
    )
  ) {

    snp <- snp_cols[j]


    if (
      length(
        unique(
          na.omit(
            analysis_data[[
              snp
            ]]
          )
        )
      ) <
      2
    ) {

      next
    }


    result_list[[
      j
    ]] <- tryCatch(

      {

        fit <- lm(
          as.formula(
            paste(
              "pheno_axis_z ~",
              snp,
              "+ Age + Gender"
            )
          ),

          data =
            analysis_data
        )


        sm <- summary(
          fit
        )$coefficients


        if (
          !snp %in%
          rownames(
            sm
          )
        ) {

          return(
            NULL
          )
        }


        tibble(
          SNP =
            snp,

          Position =
            as.numeric(
              gsub(
                "^SNP_",
                "",
                snp
              )
            ),

          Beta =
            sm[
              snp,
              "Estimate"
            ],

          SE =
            sm[
              snp,
              "Std. Error"
            ],

          P =
            sm[
              snp,
              "Pr(>|t|)"
            ],

          Cohort =
            cohort_name,

          Method =
            "Axis_Linear_ALL"
        )
      },

      error =
        function(e) {

          NULL
        }
    )
  }


  out <- bind_rows(
    result_list
  )


  if (
    nrow(
      out
    ) ==
    0
  ) {

    stop(
      "No phenotype-derived SNP weights were successfully estimated."
    )
  }


  out %>%

    arrange(
      P
    ) %>%

    mutate(
      FDR =
        p.adjust(
          P,
          method =
            "fdr"
        )
    )
}


train_SNP_weights_axis_linear_W0 <- function(
    geno_data,
    pheno_w0_scored
) {

  cat(
    "\n[FBIP] Train W0 phenotype-derived dGBS weights\n"
  )


  df <- pheno_w0_scored %>%

    transmute(
      sample =
        as.character(
          sample
        ),

      pheno_axis_z =
        as.numeric(
          pheno_axis_z
        ),

      Age =
        as.numeric(
          Age
        ),

      Gender =
        factor(
          Gender
        )
    ) %>%

    drop_na()


  cat(
    "W0 N used =",
    nrow(
      df
    ),
    "\n"
  )


  if (
    nrow(
      df
    ) <
    30
  ) {

    stop(
      "FBIP W0 training N < 30."
    )
  }


  analysis_data <- geno_data %>%

    inner_join(
      df,
      by =
        "sample"
    )


  snp_cols <- grep(
    "^SNP_",
    colnames(
      analysis_data
    ),
    value = TRUE
  )


  result_list <- vector(
    "list",
    length(
      snp_cols
    )
  )


  for (
    j in
    seq_along(
      snp_cols
    )
  ) {

    snp <- snp_cols[j]


    if (
      length(
        unique(
          na.omit(
            analysis_data[[
              snp
            ]]
          )
        )
      ) <
      2
    ) {

      next
    }


    result_list[[
      j
    ]] <- tryCatch(

      {

        fit <- lm(
          as.formula(
            paste(
              "pheno_axis_z ~",
              snp,
              "+ Age + Gender"
            )
          ),

          data =
            analysis_data
        )


        sm <- summary(
          fit
        )$coefficients


        if (
          !snp %in%
          rownames(
            sm
          )
        ) {

          return(
            NULL
          )
        }


        tibble(
          SNP =
            snp,

          Position =
            as.numeric(
              gsub(
                "^SNP_",
                "",
                snp
              )
            ),

          Beta =
            sm[
              snp,
              "Estimate"
            ],

          SE =
            sm[
              snp,
              "Std. Error"
            ],

          P =
            sm[
              snp,
              "Pr(>|t|)"
            ],

          Cohort =
            "FBIP",

          Method =
            "Axis_Linear_W0"
        )
      },

      error =
        function(e) {

          NULL
        }
    )
  }


  out <- bind_rows(
    result_list
  )


  if (
    nrow(
      out
    ) ==
    0
  ) {

    stop(
      "No FBIP W0 SNP weights were successfully estimated."
    )
  }


  out %>%

    arrange(
      P
    ) %>%

    mutate(
      FDR =
        p.adjust(
          P,
          method =
            "fdr"
        )
    )
}


low_sat_pal <- function(n) {

  grDevices::hcl(
    h =
      seq(
        15,
        375,
        length.out =
          n +
          1
      )[1:n],

    c =
      35,

    l =
      65
  )
}


###############################################################################
###############################################################################
# FIGURE 4b-e
# META dGBS analysis
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("META: FIGURE 4b-e\n")
cat("============================================================\n")


###############################################################################
# 9. META phenotype data
###############################################################################

meta_pheno <- fread(
  META_PHENO_FILE
) %>%

  as.data.frame() %>%

  transmute(
    sample =
      as.character(
        sample
      ),

    Group =
      normalize_group(
        Group
      ),

    Gender =
      as.character(
        Gender
      ),

    Age =
      as.numeric(
        Age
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

    TG =
      as.numeric(
        `Fasting plasma triglycerides (mmol/L)`
      ),

    Adiponectin =
      as.numeric(
        `Fasting plasma adiponectin (mg/L)`
      ),

    CRP =
      as.numeric(
        `Fasting plasma CRP (mg/L)`
      ),

    Systolic =
      as.numeric(
        `Systolic blood pressure (mmHg)`
      ),

    Diastolic =
      as.numeric(
        `Diastolic blood pressure (mmHg)`
      )
  )


###############################################################################
# 10. META genotype matrix
###############################################################################

meta_snp_positions <- scan(
  META_SNP_FILE,
  what = numeric(),
  quiet = TRUE
)


meta_vcf <- read.vcfR(
  META_VCF_FILE,
  verbose = FALSE
)


meta_vcf_positions <- as.numeric(
  getPOS(
    meta_vcf
  )
)


meta_selected_idx <- which(
  meta_vcf_positions %in%
    meta_snp_positions
)


cat(
  "META requested SNPs =",
  length(
    meta_snp_positions
  ),
  "\n"
)


cat(
  "META SNPs found in VCF =",
  length(
    meta_selected_idx
  ),
  "\n"
)


meta_geno_raw <- extract_genotype_matrix(
  meta_vcf,
  meta_selected_idx,
  meta_vcf_positions
)


###############################################################################
# 11. META sample matching and genotype QC
###############################################################################

meta_matched <- meta_pheno %>%

  filter(
    sample %in%
      rownames(
        meta_geno_raw
      )
  )


if (
  nrow(
    meta_matched
  ) ==
  0
) {

  stop(
    "META sample matching failed."
  )
}


meta_geno_clean <- meta_geno_raw[
  meta_matched$sample,
  ,
  drop = FALSE
] %>%

  as.data.frame()


meta_geno_clean$sample <-
  meta_matched$sample


snp_cols <- grep(
  "^SNP_",
  colnames(
    meta_geno_clean
  ),
  value = TRUE
)


snp_missing <- colMeans(
  is.na(
    meta_geno_clean[
      ,
      snp_cols,
      drop = FALSE
    ]
  )
)


snp_pass <- snp_missing <
  0.30


meta_geno_qc <- meta_geno_clean[
  ,
  c(
    "sample",
    snp_cols[
      snp_pass
    ]
  ),
  drop = FALSE
]


for (
  snp in
  grep(
    "^SNP_",
    colnames(
      meta_geno_qc
    ),
    value = TRUE
  )
) {

  mode_val <- get_mode(
    meta_geno_qc[[
      snp
    ]]
  )

  meta_geno_qc[[
    snp
  ]][
    is.na(
      meta_geno_qc[[
        snp
      ]]
    )
  ] <- mode_val
}


cat(
  "META matched samples =",
  nrow(
    meta_matched
  ),
  "\n"
)


cat(
  "META SNPs after missing-rate QC =",
  sum(
    snp_pass
  ),
  "\n"
)


###############################################################################
# 12. META phenotype axis
###############################################################################

meta_pheno_scored <- meta_matched %>%

  calculate_4comp_axis_equal(
    weights =
      FINAL_WEIGHTS
  )


###############################################################################
# 13. Train two META dGBS systems
###############################################################################

weights_group <- train_SNP_weights_group_logistic(
  meta_geno_qc,
  meta_pheno_scored,
  cohort_name =
    "META"
)


weights_axis_all <- train_SNP_weights_axis_linear(
  meta_geno_qc,
  meta_pheno_scored,
  cohort_name =
    "META"
)


write.csv(
  weights_group,
  file.path(
    DIR_TABLE,
    "META_weights_group_logistic.csv"
  ),
  row.names =
    FALSE
)


write.csv(
  weights_axis_all,
  file.path(
    DIR_TABLE,
    "META_weights_axis_linear_ALL.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 14. META dGBS
###############################################################################

dgbs_group <- calculate_dGBS(
  meta_geno_qc,
  weights_group,
  prefix =
    "dGBS_group"
)


dgbs_axis_all <- calculate_dGBS(
  meta_geno_qc,
  weights_axis_all,
  prefix =
    "dGBS_axis_ALL"
)


meta_full <- meta_pheno_scored %>%

  left_join(
    dgbs_group,
    by =
      "sample"
  ) %>%

  left_join(
    dgbs_axis_all,
    by =
      "sample"
  )


write.csv(
  meta_full,
  file.path(
    DIR_DATA,
    "META_with_group_and_phenotype_dGBS.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 15. Figure 4b
# Disease-derived vs phenotype-derived dGBS
###############################################################################

plot_df_b <- meta_full %>%

  filter(
    Group %in%
      c(
        "HC",
        "UMMC"
      )
  ) %>%

  drop_na(
    dGBS_group_z,
    dGBS_axis_ALL_z
  )


cor_b <- cor.test(
  plot_df_b$dGBS_group_z,
  plot_df_b$dGBS_axis_ALL_z,
  method =
    "pearson"
)


label_b <- paste0(
  "R = ",
  sprintf(
    "%.3f",
    unname(
      cor_b$estimate
    )
  ),
  "\n",
  ifelse(
    cor_b$p.value <
      0.0001,
    "P < 0.0001",
    paste0(
      "P = ",
      format(
        cor_b$p.value,
        scientific = TRUE,
        digits = 2
      )
    )
  )
)


p_b <- ggplot(
  plot_df_b,
  aes(
    x =
      dGBS_group_z,
    y =
      dGBS_axis_ALL_z
  )
) +

  geom_point(
    aes(
      fill =
        Group
    ),
    shape =
      21,
    color =
      "grey45",
    stroke =
      0.35,
    size =
      2.6,
    alpha =
      0.75
  ) +

  geom_smooth(
    method =
      "lm",
    se =
      TRUE,
    color =
      "#7A5AA6",
    fill =
      "#D6CEE4",
    alpha =
      0.30,
    linewidth =
      0.7
  ) +

  geom_abline(
    slope =
      1,
    intercept =
      0,
    linetype =
      "dashed",
    color =
      "grey50",
    linewidth =
      0.35
  ) +

  scale_fill_manual(
    values =
      c(
        "HC" =
          COLOR_HC,
        "UMMC" =
          COLOR_UMMC
      ),
    name =
      NULL
  ) +

  labs(
    x =
      "Disease-derived dGBS",
    y =
      "Phenotype-derived dGBS",
    tag =
      "b"
  ) +

  annotate(
    "text",
    x =
      -Inf,
    y =
      Inf,
    hjust =
      -0.05,
    vjust =
      1.15,
    label =
      label_b,
    size =
      2.8
  ) +

  theme_fig4(
    base_size =
      8
  ) +

  theme(
    legend.position =
      c(
        0.20,
        0.86
      ),
    legend.background =
      element_rect(
        fill =
          "white",
        color =
          NA
      )
  )


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4b_META_disease_vs_phenotype_dGBS.pdf"
    ),
  plot =
    p_b,
  width =
    65,
  height =
    62,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white"
)


write.csv(
  plot_df_b,
  file.path(
    DIR_DATA,
    "Figure4b_plot_data.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 16. Function for Figure 4c-e
###############################################################################

plot_umcc_percentile_vs_pheno <- function(
    df,
    pheno_col,
    y_label,
    panel_label,
    panel_title
) {

  d <- df %>%

    filter(
      Group ==
        "UMMC"
    ) %>%

    transmute(
      sample =
        sample,

      pheno_dGBS =
        as.numeric(
          dGBS_axis_ALL_z
        ),

      phenotype =
        as.numeric(
          .data[[
            pheno_col
          ]]
        )
    ) %>%

    drop_na()


  if (
    nrow(
      d
    ) <
    15
  ) {

    stop(
      "Too few UMMC samples for ",
      pheno_col
    )
  }


  d <- d %>%

    mutate(
      pheno_percentile =
        dplyr::percent_rank(
          pheno_dGBS
        ) *
        100
    )


  sp <- suppressWarnings(
    cor.test(
      d$pheno_percentile,
      d$phenotype,
      method =
        "spearman",
      exact =
        FALSE
    )
  )


  ann <- paste0(
    "R = ",
    sprintf(
      "%.2f",
      unname(
        sp$estimate
      )
    ),
    "\nP = ",
    format(
      sp$p.value,
      scientific =
        TRUE,
      digits =
        2
    )
  )


  p <- ggplot(
    d,
    aes(
      x =
        pheno_percentile,
      y =
        phenotype
    )
  ) +

    annotate(
      "rect",
      xmin =
        0,
      xmax =
        25,
      ymin =
        -Inf,
      ymax =
        Inf,
      fill =
        COLOR_HC,
      alpha =
        0.08
    ) +

    annotate(
      "rect",
      xmin =
        75,
      xmax =
        100,
      ymin =
        -Inf,
      ymax =
        Inf,
      fill =
        COLOR_UMMC,
      alpha =
        0.08
    ) +

    geom_point(
      aes(
        fill =
          pheno_dGBS
      ),
      shape =
        21,
      color =
        "grey55",
      stroke =
        0.25,
      size =
        1.8,
      alpha =
        0.72
    ) +

    geom_smooth(
      method =
        "loess",
      method.args =
        list(
          span =
            0.55,
          degree =
            2
        ),
      se =
        TRUE,
      color =
        "black",
      fill =
        "grey75",
      alpha =
        0.28,
      linewidth =
        0.65
    ) +

    scale_fill_gradient2(
      low =
        COLOR_HC,
      mid =
        "grey85",
      high =
        COLOR_UMMC,
      midpoint =
        0,
      name =
        "dGBS"
    ) +

    scale_x_continuous(
      limits =
        c(
          0,
          100
        ),
      breaks =
        c(
          0,
          25,
          50,
          75,
          100
        )
    ) +

    labs(
      x =
        "Phenotype-derived dGBS percentile (UMMC)",
      y =
        y_label,
      title =
        panel_title,
      tag =
        panel_label
    ) +

    annotate(
      "text",
      x =
        3,
      y =
        Inf,
      hjust =
        0,
      vjust =
        1.20,
      label =
        ann,
      size =
        2.5
    ) +

    theme_fig4(
      base_size =
        7
    ) +

    theme(
      legend.position =
        "none"
    )


  list(
    plot =
      p,
    data =
      d,
    rho =
      unname(
        sp$estimate
      ),
    p =
      sp$p.value
  )
}


###############################################################################
# 17. Figure 4c
###############################################################################

res_c <- plot_umcc_percentile_vs_pheno(
  meta_full,
  pheno_col =
    "BMI",
  y_label =
    "BMI (kg/m²)",
  panel_label =
    "c",
  panel_title =
    "Body mass index"
)


p_c <- res_c$plot


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4c_META_UMMC_dGBS_percentile_BMI.pdf"
    ),
  plot =
    p_c,
  width =
    55,
  height =
    62,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white"
)


write.csv(
  res_c$data,
  file.path(
    DIR_DATA,
    "Figure4c_plot_data.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 18. Figure 4d
###############################################################################

res_d <- plot_umcc_percentile_vs_pheno(
  meta_full,
  pheno_col =
    "Adiponectin",
  y_label =
    "Adiponectin (mg/L)",
  panel_label =
    "d",
  panel_title =
    "Adiponectin"
)


p_d <- res_d$plot


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4d_META_UMMC_dGBS_percentile_Adiponectin.pdf"
    ),
  plot =
    p_d,
  width =
    55,
  height =
    62,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white"
)


write.csv(
  res_d$data,
  file.path(
    DIR_DATA,
    "Figure4d_plot_data.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 19. Figure 4e
###############################################################################

res_e <- plot_umcc_percentile_vs_pheno(
  meta_full,
  pheno_col =
    "CRP",
  y_label =
    "CRP (mg/L)",
  panel_label =
    "e",
  panel_title =
    "CRP"
)


p_e <- res_e$plot


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4e_META_UMMC_dGBS_percentile_CRP.pdf"
    ),
  plot =
    p_e,
  width =
    55,
  height =
    62,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white"
)


write.csv(
  res_e$data,
  file.path(
    DIR_DATA,
    "Figure4e_plot_data.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 20. META statistics table
###############################################################################

meta_stat_table <- tibble(
  Panel =
    c(
      "4b",
      "4c",
      "4d",
      "4e"
    ),

  Analysis =
    c(
      "Pearson correlation: disease-derived vs phenotype-derived dGBS",
      "Spearman correlation: phenotype-derived dGBS percentile vs BMI",
      "Spearman correlation: phenotype-derived dGBS percentile vs adiponectin",
      "Spearman correlation: phenotype-derived dGBS percentile vs CRP"
    ),

  Statistic =
    c(
      unname(
        cor_b$estimate
      ),
      res_c$rho,
      res_d$rho,
      res_e$rho
    ),

  P_value =
    c(
      cor_b$p.value,
      res_c$p,
      res_d$p,
      res_e$p
    )
)


write.csv(
  meta_stat_table,
  file.path(
    DIR_TABLE,
    "Figure4b_e_META_statistics.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
###############################################################################
# FIGURE 4f
# FBIP six-timepoint phenotype-derived dGBS
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FBIP: FIGURE 4f\n")
cat("============================================================\n")


###############################################################################
# 21. FBIP genotype data
###############################################################################

fbip_snp_positions <- scan(
  FBIP_SNP_FILE,
  what = numeric(),
  quiet = TRUE
)


fbip_vcf <- read.vcfR(
  FBIP_VCF_FILE,
  verbose = FALSE
)


fbip_vcf_positions <- as.numeric(
  getPOS(
    fbip_vcf
  )
)


fbip_selected_idx <- which(
  fbip_vcf_positions %in%
    fbip_snp_positions
)


cat(
  "FBIP requested SNPs =",
  length(
    fbip_snp_positions
  ),
  "\n"
)


cat(
  "FBIP SNPs found in VCF =",
  length(
    fbip_selected_idx
  ),
  "\n"
)


fbip_geno_raw <- extract_genotype_matrix(
  fbip_vcf,
  fbip_selected_idx,
  fbip_vcf_positions
)


###############################################################################
# 22. FBIP sample and phenotype matching
###############################################################################

fbip_groups <- fread(
  FBIP_GROUP_FILE
) %>%

  filter(
    GROUP ==
      "Group1"
  ) %>%

  mutate(
    sample_clean =
      clean_sample_name(
        run_accession
      ),

    subject_id =
      as.character(
        Sample
      ),

    time_point =
      as.character(
        TIME
      )
  ) %>%

  as.data.frame()


fbip_pheno <- fread(
  FBIP_PHENO_FILE
) %>%

  mutate(
    subject_id =
      as.character(
        Subject
      ),

    time_point =
      as.character(
        Time
      )
  ) %>%

  as.data.frame()


fbip_geno_samples <- data.frame(
  sample_vcf =
    rownames(
      fbip_geno_raw
    ),

  sample_clean =
    clean_sample_name(
      rownames(
        fbip_geno_raw
      )
    ),

  stringsAsFactors =
    FALSE
) %>%

  inner_join(
    fbip_groups,
    by =
      "sample_clean"
  ) %>%

  inner_join(
    fbip_pheno,
    by =
      c(
        "subject_id",
        "time_point"
      )
  ) %>%

  mutate(
    time_point =
      factor(
        time_point,
        levels =
          TIME_POINTS,
        ordered =
          TRUE
      )
  ) %>%

  filter(
    time_point %in%
      TIME_POINTS
  )


if (
  nrow(
    fbip_geno_samples
  ) ==
  0
) {

  stop(
    "FBIP sample matching failed."
  )
}


cat(
  "FBIP matched rows =",
  nrow(
    fbip_geno_samples
  ),
  "\n"
)


cat(
  "FBIP unique subjects =",
  n_distinct(
    fbip_geno_samples$subject_id
  ),
  "\n"
)


fbip_geno_clean <- fbip_geno_raw[
  fbip_geno_samples$sample_vcf,
  ,
  drop = FALSE
] %>%

  as.data.frame() %>%

  mutate(
    sample_vcf =
      rownames(
        .
      )
  ) %>%

  inner_join(
    fbip_geno_samples %>%

      select(
        sample_vcf,
        subject_id,
        time_point
      ),

    by =
      "sample_vcf"
  ) %>%

  rename(
    sample =
      subject_id
  )


fbip_pheno_clean <- fbip_geno_samples %>%

  mutate(
    sample =
      subject_id
  ) %>%

  transmute(
    sample =
      sample,

    time_point =
      time_point,

    Age =
      as.numeric(
        Age
      ),

    Gender =
      as.character(
        Gender
      ),

    HbA1c =
      as.numeric(
        HBA1C
      ),

    Waist =
      as.numeric(
        Waist
      ),

    TG =
      as.numeric(
        TG
      ),

    Systolic =
      as.numeric(
        Systolic
      ),

    Diastolic =
      as.numeric(
        Diastolic
      )
  )


###############################################################################
# 23. FBIP W0 training
###############################################################################

geno_w0 <- fbip_geno_clean %>%

  filter(
    time_point ==
      "W0"
  ) %>%

  select(
    -time_point,
    -sample_vcf
  )


pheno_w0 <- fbip_pheno_clean %>%

  filter(
    time_point ==
      "W0"
  )


pheno_w0_scored <- pheno_w0 %>%

  calculate_4comp_axis_equal(
    weights =
      FINAL_WEIGHTS
  )


common_w0 <- intersect(
  geno_w0$sample,
  pheno_w0_scored$sample
)


cat(
  "FBIP common W0 subjects =",
  length(
    common_w0
  ),
  "\n"
)


if (
  length(
    common_w0
  ) <
  10
) {

  stop(
    "Too few FBIP W0 matched samples."
  )
}


geno_w0 <- geno_w0 %>%

  filter(
    sample %in%
      common_w0
  )


pheno_w0_scored <- pheno_w0_scored %>%

  filter(
    sample %in%
      common_w0
  )


snp_cols_w0 <- grep(
  "^SNP_",
  colnames(
    geno_w0
  ),
  value = TRUE
)


geno_w0_imp <- impute_mode_by_snps(
  geno_w0,
  snp_keep =
    snp_cols_w0
)


weights_w0 <- train_SNP_weights_axis_linear_W0(
  geno_w0_imp,
  pheno_w0_scored
)


write.csv(
  weights_w0,
  file.path(
    DIR_TABLE,
    "FBIP_W0_weights_axis_linear.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 24. FBIP dGBS across six timepoints
###############################################################################

weight_snps <- unique(
  weights_w0$SNP
)


dGBS_list <- lapply(
  TIME_POINTS,

  function(tp) {

    geno_tp <- fbip_geno_clean %>%

      filter(
        time_point ==
          tp
      ) %>%

      select(
        -time_point,
        -sample_vcf
      )


    if (
      nrow(
        geno_tp
      ) ==
      0
    ) {

      return(
        NULL
      )
    }


    geno_tp_imp <- impute_mode_by_snps(
      geno_tp,
      snp_keep =
        weight_snps
    )


    calculate_dGBS(
      geno_tp_imp,
      weights_w0,
      prefix =
        "dGBS"
    ) %>%

      mutate(
        time_point =
          tp
      )
  }
) %>%

  bind_rows()


fbip_merged <- dGBS_list %>%

  inner_join(
    fbip_pheno_clean,
    by =
      c(
        "sample",
        "time_point"
      )
  ) %>%

  mutate(
    time_point =
      factor(
        time_point,
        levels =
          TIME_POINTS,
        ordered =
          TRUE
      )
  ) %>%

  arrange(
    sample,
    time_point
  )


# As in the validated historical analysis:
# global z-standardization across the six-timepoint dGBS table.
fbip_merged <- fbip_merged %>%

  mutate(
    dGBS_z =
      safe_zscore(
        dGBS
      )
  )


write.csv(
  fbip_merged,
  file.path(
    DIR_DATA,
    "FBIP_6timepoint_dGBS_longtable.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 25. Paired Wilcoxon tests: W0 vs W2/W4/W8/W12/W16
###############################################################################

dGBS_wide <- fbip_merged %>%

  select(
    sample,
    time_point,
    dGBS_z
  ) %>%

  pivot_wider(
    names_from =
      time_point,
    values_from =
      dGBS_z
  ) %>%

  drop_na(
    W0
  )


core_samples <- dGBS_wide$sample


test_tps <- c(
  "W2",
  "W4",
  "W8",
  "W12",
  "W16"
)


paired_wilcox_res <- map_dfr(
  test_tps,

  function(tp) {

    dat_sub <- dGBS_wide %>%

      select(
        W0,
        all_of(
          tp
        )
      ) %>%

      drop_na()


    if (
      nrow(
        dat_sub
      ) <
      5
    ) {

      return(
        tibble(
          TimePoint =
            tp,

          Compare =
            paste0(
              tp,
              " vs W0"
            ),

          N =
            nrow(
              dat_sub
            ),

          Median_W0 =
            NA_real_,

          Median_TP =
            NA_real_,

          Median_Diff =
            NA_real_,

          P_value =
            NA_real_,

          Significance =
            "NA"
        )
      )
    }


    wt <- suppressWarnings(
      wilcox.test(
        dat_sub[[
          tp
        ]],
        dat_sub$W0,
        paired =
          TRUE,
        exact =
          FALSE
      )
    )


    diffs <- dat_sub[[
      tp
    ]] -
      dat_sub$W0


    tibble(
      TimePoint =
        tp,

      Compare =
        paste0(
          tp,
          " vs W0"
        ),

      N =
        nrow(
          dat_sub
        ),

      Median_W0 =
        median(
          dat_sub$W0
        ),

      Median_TP =
        median(
          dat_sub[[
            tp
          ]]
        ),

      Median_Diff =
        median(
          diffs
        ),

      P_value =
        wt$p.value,

      Significance =
        case_when(
          wt$p.value <
            0.001 ~
            "***",

          wt$p.value <
            0.01 ~
            "**",

          wt$p.value <
            0.05 ~
            "*",

          TRUE ~
            "ns"
        )
    )
  }
)


print(
  paired_wilcox_res
)


write.csv(
  paired_wilcox_res,
  file.path(
    DIR_TABLE,
    "Figure4f_FBIP_paired_Wilcoxon_W0_vs_timepoints.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 26. Figure 4f
###############################################################################

plot_df_f <- fbip_merged %>%

  filter(
    sample %in%
      core_samples
  ) %>%

  mutate(
    time_point =
      factor(
        time_point,
        levels =
          TIME_POINTS,
        ordered =
          TRUE
      )
  )


y_max_f <- max(
  plot_df_f$dGBS_z,
  na.rm = TRUE
)


y_min_f <- min(
  plot_df_f$dGBS_z,
  na.rm = TRUE
)


y_range_f <- y_max_f -
  y_min_f


if (
  !is.finite(
    y_range_f
  ) ||
  y_range_f <=
  0
) {

  y_range_f <- 1
}


p_text_df_f <- paired_wilcox_res %>%

  mutate(
    time_point =
      factor(
        TimePoint,
        levels =
          TIME_POINTS,
        ordered =
          TRUE
      ),

    label =
      ifelse(
        is.na(
          P_value
        ),
        "p = NA",
        sprintf(
          "p = %.4f",
          P_value
        )
      ),

    y =
      y_max_f +
      0.12 *
      y_range_f
  ) %>%

  select(
    time_point,
    y,
    label
  )


p_f <- ggplot(
  plot_df_f,
  aes(
    x =
      time_point,
    y =
      dGBS_z,
    fill =
      time_point
  )
) +

  geom_line(
    aes(
      group =
        sample
    ),
    color =
      "grey60",
    alpha =
      0.35,
    linewidth =
      0.35
  ) +

  geom_boxplot(
    width =
      0.60,
    outlier.shape =
      NA,
    color =
      "black",
    linewidth =
      0.35,
    alpha =
      0.80
  ) +

  geom_jitter(
    width =
      0.14,
    shape =
      21,
    size =
      2.1,
    color =
      "grey35",
    stroke =
      0.25,
    alpha =
      0.75
  ) +

  scale_fill_manual(
    values =
      TIME_COLORS
  ) +

  geom_text(
    data =
      p_text_df_f,
    aes(
      x =
        time_point,
      y =
        y,
      label =
        label
    ),
    inherit.aes =
      FALSE,
    size =
      2.8
  ) +

  labs(
    x =
      "Time (week)",
    y =
      "Phenotype-derived dGBS",
    title =
      "Fiber-based diet (FBIP cohort)",
    tag =
      "f"
  ) +

  coord_cartesian(
    ylim =
      c(
        y_min_f -
          0.05 *
          y_range_f,
        y_max_f +
          0.24 *
          y_range_f
      ),
    clip =
      "off"
  ) +

  theme_fig4(
    base_size =
      8
  ) +

  theme(
    legend.position =
      "none"
  )


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4f_FBIP_longitudinal_dGBS.pdf"
    ),
  plot =
    p_f,
  width =
    125,
  height =
    88,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white"
)


write.csv(
  plot_df_f,
  file.path(
    DIR_DATA,
    "Figure4f_plot_data.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
###############################################################################
# FIGURE 4g
# Delta dGBS vs delta HbA1c
#
# Frozen historical logic:
# - scatter points = pooled non-W0 observations
# - points colored by subject
# - black overall linear regression line
# - displayed Spearman R and P are calculated from one mean-delta point
#   per subject, matching the validated historical Figure A logic
###############################################################################
###############################################################################

cat("\n============================================================\n")
cat("FBIP: FIGURE 4g\n")
cat("============================================================\n")


###############################################################################
# 27. Read frozen longitudinal table
###############################################################################

dat0_g <- fread(
  FBIP_LONG_FILE
) %>%

  as_tibble()


required_g_cols <- c(
  "subject_id",
  "time_point",
  "delta_dGBS"
)


missing_g_cols <- setdiff(
  required_g_cols,
  names(
    dat0_g
  )
)


if (
  length(
    missing_g_cols
  ) >
  0
) {

  stop(
    paste0(
      "Figure 4g input is missing required columns: ",
      paste(
        missing_g_cols,
        collapse =
          ", "
      )
    )
  )
}


dat0_g <- dat0_g %>%

  mutate(
    subject_id =
      as.character(
        subject_id
      ),

    time_point =
      as.character(
        time_point
      ),

    time_week =
      if (
        "time_week" %in%
        names(
          dat0_g
        )
      ) {

        as.numeric(
          time_week
        )

      } else {

        as.numeric(
          gsub(
            "^W",
            "",
            time_point
          )
        )
      }
  )


# Historical duplicate naming resolution
if (
  "HbA1c" %in%
  names(
    dat0_g
  ) &&
  "HBA1C" %in%
  names(
    dat0_g
  )
) {

  dat0_g <- dat0_g %>%

    select(
      -HBA1C
    )
}


if (
  !"HbA1c" %in%
  names(
    dat0_g
  )
) {

  if (
    "HBA1C" %in%
    names(
      dat0_g
    )
  ) {

    dat0_g <- dat0_g %>%

      rename(
        HbA1c =
          HBA1C
      )

  } else {

    stop(
      "Figure 4g input lacks HbA1c/HBA1C."
    )
  }
}


###############################################################################
# 28. Construct delta HbA1c if necessary
###############################################################################

mk_delta <- function(
    df,
    variable
) {

  delta_col <- paste0(
    "delta_",
    variable
  )


  if (
    delta_col %in%
    names(
      df
    )
  ) {

    return(
      df
    )
  }


  baseline_table <- df %>%

    filter(
      time_week ==
        0 |
        time_point ==
        "W0"
    ) %>%

    select(
      subject_id,
      all_of(
        variable
      )
    ) %>%

    distinct(
      subject_id,
      .keep_all =
        TRUE
    ) %>%

    rename(
      baseline =
        all_of(
          variable
        )
    )


  df %>%

    left_join(
      baseline_table,
      by =
        "subject_id"
    ) %>%

    mutate(
      !!delta_col :=
        .data[[
          variable
        ]] -
        baseline
    ) %>%

    select(
      -baseline
    )
}


dat_g <- dat0_g %>%

  arrange(
    subject_id,
    time_week
  ) %>%

  mk_delta(
    "HbA1c"
  )


###############################################################################
# 29. Pooled non-W0 observations
###############################################################################

d_nonw0 <- dat_g %>%

  filter(
    time_week >
      0,
    is.finite(
      delta_dGBS
    ),
    is.finite(
      delta_HbA1c
    )
  ) %>%

  select(
    subject_id,
    time_week,
    time_point,
    delta_dGBS,
    delta_HbA1c
  )


write.csv(
  d_nonw0,
  file.path(
    DIR_DATA,
    "Figure4g_nonW0_pooled_delta_points.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 30. Subject-level mean delta values for Spearman test
###############################################################################

sub_mean_g <- d_nonw0 %>%

  group_by(
    subject_id
  ) %>%

  summarise(
    n_visits =
      n(),

    mean_delta_dGBS =
      mean(
        delta_dGBS,
        na.rm =
          TRUE
      ),

    mean_delta_HbA1c =
      mean(
        delta_HbA1c,
        na.rm =
          TRUE
      ),

    .groups =
      "drop"
  ) %>%

  filter(
    is.finite(
      mean_delta_dGBS
    ),
    is.finite(
      mean_delta_HbA1c
    )
  )


write.csv(
  sub_mean_g,
  file.path(
    DIR_DATA,
    "Figure4g_subject_mean_delta.csv"
  ),
  row.names =
    FALSE
)


cor_g <- suppressWarnings(
  cor.test(
    sub_mean_g$mean_delta_dGBS,
    sub_mean_g$mean_delta_HbA1c,
    method =
      "spearman",
    exact =
      FALSE
  )
)


label_g <- paste0(
  "R=",
  sprintf(
    "%.2f",
    unname(
      cor_g$estimate
    )
  ),
  ",\nP=",
  format(
    cor_g$p.value,
    scientific =
      TRUE,
    digits =
      2
  )
)


###############################################################################
# 31. Subject colors
###############################################################################

subject_ids_g <- sort(
  unique(
    d_nonw0$subject_id
  )
)


subject_palette_g <- low_sat_pal(
  length(
    subject_ids_g
  )
)


names(
  subject_palette_g
) <- subject_ids_g


###############################################################################
# 32. Figure 4g
###############################################################################

p_g <- ggplot(
  d_nonw0,
  aes(
    x =
      delta_dGBS,
    y =
      delta_HbA1c,
    color =
      subject_id
  )
) +

  geom_point(
    size =
      2.2,
    alpha =
      0.58
  ) +

  geom_smooth(
    aes(
      group =
        1
    ),
    method =
      "lm",
    se =
      TRUE,
    color =
      "black",
    fill =
      "grey75",
    alpha =
      0.25,
    linewidth =
      0.75
  ) +

  scale_color_manual(
    values =
      subject_palette_g,
    guide =
      "none"
  ) +

  labs(
    x =
      "delta dGBS",
    y =
      "delta HbA1c",
    tag =
      "g"
  ) +

  annotate(
    "text",
    x =
      Inf,
    y =
      -Inf,
    hjust =
      1.08,
    vjust =
      -0.30,
    label =
      label_g,
    size =
      3.0
  ) +

  theme_fig4(
    base_size =
      8
  )


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4g_FBIP_delta_dGBS_vs_delta_HbA1c.pdf"
    ),
  plot =
    p_g,
  width =
    68,
  height =
    88,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white"
)


write.csv(
  tibble(
    Statistic =
      "Subject-mean Spearman correlation",

    R =
      unname(
        cor_g$estimate
      ),

    P_value =
      cor_g$p.value,

    N_subjects =
      nrow(
        sub_mean_g
      ),

    N_pooled_nonW0_points =
      nrow(
        d_nonw0
      )
  ),
  file.path(
    DIR_TABLE,
    "Figure4g_statistics.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
###############################################################################
# 33. Combined Figure 4b-g
#
# Figure 4a is not included because it is the separately prepared schematic.
###############################################################################
###############################################################################

meta_2x2 <- (
  p_b |
    p_c
) /
  (
    p_d |
      p_e
)


bottom_fg <- p_f |
  p_g


Figure4_b_to_g <- meta_2x2 /
  bottom_fg +
  plot_layout(
    heights =
      c(
        1,
        1.05
      )
  )


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4_b_to_g_combined.pdf"
    ),
  plot =
    Figure4_b_to_g,
  width =
    185,
  height =
    175,
  units =
    "mm",
  dpi =
    FIG_DPI,
  device =
    cairo_pdf,
  bg =
    "white",
  limitsize =
    FALSE
)


ggsave(
  filename =
    file.path(
      DIR_FIG,
      "Figure4_b_to_g_combined.png"
    ),
  plot =
    Figure4_b_to_g,
  width =
    185,
  height =
    175,
  units =
    "mm",
  dpi =
    FIG_DPI,
  bg =
    "white",
  limitsize =
    FALSE
)


###############################################################################
# 34. Final QC
###############################################################################

qc_table <- tibble(
  Metric =
    c(
      "META_matched_samples",
      "META_SNPs_requested",
      "META_SNPs_found",
      "META_SNPs_after_QC",
      "Figure4b_Pearson_R",
      "Figure4b_P_value",
      "Figure4c_Spearman_R",
      "Figure4c_P_value",
      "Figure4d_Spearman_R",
      "Figure4d_P_value",
      "Figure4e_Spearman_R",
      "Figure4e_P_value",
      "FBIP_matched_rows",
      "FBIP_unique_subjects",
      "FBIP_W0_training_subjects",
      "Figure4g_Spearman_R",
      "Figure4g_P_value",
      "Figure4g_subjects"
    ),

  Value =
    c(
      nrow(
        meta_matched
      ),
      length(
        meta_snp_positions
      ),
      length(
        meta_selected_idx
      ),
      sum(
        snp_pass
      ),
      unname(
        cor_b$estimate
      ),
      cor_b$p.value,
      res_c$rho,
      res_c$p,
      res_d$rho,
      res_d$p,
      res_e$rho,
      res_e$p,
      nrow(
        fbip_geno_samples
      ),
      n_distinct(
        fbip_geno_samples$subject_id
      ),
      length(
        common_w0
      ),
      unname(
        cor_g$estimate
      ),
      cor_g$p.value,
      nrow(
        sub_mean_g
      )
    )
)


print(
  qc_table
)


write.csv(
  qc_table,
  file.path(
    DIR_TABLE,
    "Figure4_FINAL_QC_summary.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 35. Output gate
###############################################################################

expected_outputs <- c(
  "Figure4b_META_disease_vs_phenotype_dGBS.pdf",
  "Figure4c_META_UMMC_dGBS_percentile_BMI.pdf",
  "Figure4d_META_UMMC_dGBS_percentile_Adiponectin.pdf",
  "Figure4e_META_UMMC_dGBS_percentile_CRP.pdf",
  "Figure4f_FBIP_longitudinal_dGBS.pdf",
  "Figure4g_FBIP_delta_dGBS_vs_delta_HbA1c.pdf",
  "Figure4_b_to_g_combined.pdf"
)


output_status <- file.exists(
  file.path(
    DIR_FIG,
    expected_outputs
  )
)


output_gate <- tibble(
  File =
    expected_outputs,

  Status =
    ifelse(
      output_status,
      "PASS",
      "FAIL"
    )
)


print(
  output_gate
)


write.csv(
  output_gate,
  file.path(
    DIR_TABLE,
    "Figure4_FINAL_output_gate.csv"
  ),
  row.names =
    FALSE
)


###############################################################################
# 36. Session information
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
# 37. Final report
###############################################################################

cat("\n============================================================\n")

if (
  all(
    output_status
  )
) {

  cat(
    "FIGURE4_CODE_STATUS=PASS\n"
  )

} else {

  cat(
    "FIGURE4_CODE_STATUS=FAIL\n"
  )
}


cat(
  "Figure 4a included = NO (schematic)\n"
)

cat(
  "Figure 4b-g included = YES\n"
)

cat(
  "Fixed working directory in code = NO\n"
)

cat(
  "Input directory selected automatically or through HUMAN_COHORT_FIGURE4_DATA_DIR.\n"
)

cat(
  "Output directory = ",
  file.path(
    getwd(),
    OUTDIR
  ),
  "\n",
  sep = ""
)

cat("============================================================\n")
