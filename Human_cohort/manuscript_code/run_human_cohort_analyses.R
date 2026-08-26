#!/usr/bin/env Rscript

# Unified entry point for the currently organized human-cohort analyses.
# The runner does not install packages, download data, or modify raw inputs.

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
human_cohort_root <- normalizePath(file.path(script_directory, ".."), mustWork = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")

resolve_data_directory <- function(figure_number) {
  environment_name <- paste0("HUMAN_COHORT_FIGURE", figure_number, "_DATA_DIR")
  configured <- Sys.getenv(environment_name, unset = "")
  if (nzchar(configured)) return(normalizePath(configured, mustWork = FALSE))

  legacy <- file.path(human_cohort_root, paste0("\u56fe", figure_number, "R"))
  if (dir.exists(legacy)) return(normalizePath(legacy, mustWork = TRUE))

  file.path(human_cohort_root, "data", paste0("figure_", figure_number))
}

catalog <- list(
  figure_1 = list(
    label = "Figure 1: cohort occurrence and abundance",
    status = "ready",
    script = "figure_scripts/figure_1_cohort_abundance.R",
    data_directory = resolve_data_directory(1),
    inputs = c(
      "Fig 1c_UpSet.xlsx",
      "Fig 1dSuzhou.xlsx",
      "Fig 1dMeta.xlsx",
      "Fig 1dFBIP.xlsx",
      "Fig 1dMED.xlsx",
      "Fig 1dPPT.xlsx"
    )
  ),
  figure_2 = list(
    label = "Figure 2: SNP and cardiometabolic-trait associations",
    status = "ready",
    script = "figure_scripts/figure_2_snp_trait_associations.R",
    data_directory = resolve_data_directory(2),
    inputs = c(
      "HbA1c_all_add.txt",
      "BMI_all_add.txt",
      "Waist_circumference_all_add.txt",
      "Fasting_plasma_triglycerides_all_add.txt",
      "Fasting_plasma_CRP_all_add.txt",
      "Systolic_blood_pressure_all_add.txt",
      "Diastolic_blood_pressure_all_add.txt",
      "Fasting_plasma_adiponectin_all_add.txt",
      "gene_enrichment_analysis.csv",
      "fig 2d_gene_enrichment_analysis.csv",
      "final_filtered_vcf.vcf",
      "candidate SNP.vcf",
      "candidate SNP.treefile",
      "pheno.csv",
      "metadata.xlsx",
      "SNPandpheno.csv"
    )
  ),
  figure_3 = list(
    label = "Figure 3: SNP-metabolite associations",
    status = "missing_input",
    script = "figure_scripts/figure_3_snp_metabolite_associations.R",
    data_directory = resolve_data_directory(3),
    inputs = c(
      "Fig3a_metabolite and SNP.xlsx",
      "1.xlsx",
      "final_filtered_vcf.vcf",
      "metabolites.csv"
    )
  ),
  figure_4 = list(
    label = "Figure 4: disease and phenotype dGBS analyses",
    status = "ready",
    script = "figure_scripts/figure_4_dgbs_analysis.R",
    data_directory = resolve_data_directory(4),
    inputs = c(
      "Fig 4bc_META.csv",
      "Fig 4bc_META.txt",
      "Fig 4bc_META_final_filtered_vcf.vcf",
      "Fig 4b-d_FBIP.txt",
      "Fig 4b-d_FBIP_maf0.20011output.vcf",
      "Fig 4b-d_FBIP_group.csv",
      "Fig 4b-d_FBIP_phnotype_1.csv",
      "Fig 4ef_FBIP_longitudinal_with_dGBS.csv"
    )
  )
)

usage <- function() {
  cat(
    "Usage:\n",
    "  Rscript Human_cohort/manuscript_code/run_human_cohort_analyses.R --list\n",
    "  Rscript Human_cohort/manuscript_code/run_human_cohort_analyses.R --check\n",
    "  Rscript Human_cohort/manuscript_code/run_human_cohort_analyses.R --analysis <id>\n",
    "  Rscript Human_cohort/manuscript_code/run_human_cohort_analyses.R --all\n",
    sep = ""
  )
}

missing_paths <- function(item) {
  script_path <- file.path(script_directory, item$script)
  input_paths <- file.path(item$data_directory, item$inputs)
  c(script_path[!file.exists(script_path)], input_paths[!file.exists(input_paths)])
}

list_catalog <- function() {
  rows <- do.call(rbind, lapply(names(catalog), function(id) {
    item <- catalog[[id]]
    data.frame(
      analysis_id = id,
      status = item$status,
      label = item$label,
      stringsAsFactors = FALSE
    )
  }))
  print(rows, row.names = FALSE, right = FALSE)
}

check_catalog <- function() {
  total_missing <- 0L
  for (id in names(catalog)) {
    item <- catalog[[id]]
    cat(sprintf("\n[%s] %s\n", id, item$label))
    cat("  Data directory: ", item$data_directory, "\n", sep = "")
    script_path <- file.path(script_directory, item$script)
    cat(if (file.exists(script_path)) "  OK script  " else "  MISSING script  ", script_path, "\n", sep = "")
    for (input in item$inputs) {
      path <- file.path(item$data_directory, input)
      exists <- file.exists(path)
      cat(if (exists) "  OK input   " else "  MISSING input   ", path, "\n", sep = "")
      if (!exists) total_missing <- total_missing + 1L
    }
  }
  cat(sprintf("\nPreflight complete: %d missing input path(s).\n", total_missing))
  invisible(total_missing)
}

run_analysis <- function(id) {
  if (!id %in% names(catalog)) stop("Unknown analysis ID: ", id)
  item <- catalog[[id]]
  missing <- missing_paths(item)
  if (length(missing) > 0L) {
    stop("Cannot run ", id, "; missing path(s): ", paste(missing, collapse = ", "))
  }

  script_path <- normalizePath(file.path(script_directory, item$script), mustWork = TRUE)
  cat(sprintf("\n==> %s: %s\n", id, item$label))
  status <- system2(rscript, shQuote(script_path))
  if (!identical(status, 0L)) stop(id, " failed with exit status ", status)
}

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) == 0L) {
  usage()
  quit(status = 1L)
}

if (identical(arguments[[1L]], "--list")) {
  list_catalog()
} else if (identical(arguments[[1L]], "--check")) {
  check_catalog()
} else if (identical(arguments[[1L]], "--analysis") && length(arguments) == 2L) {
  run_analysis(arguments[[2L]])
} else if (identical(arguments[[1L]], "--all")) {
  ready_ids <- names(catalog)[vapply(catalog, function(item) identical(item$status, "ready"), logical(1))]
  for (id in ready_ids) run_analysis(id)
} else {
  usage()
  quit(status = 1L)
}
