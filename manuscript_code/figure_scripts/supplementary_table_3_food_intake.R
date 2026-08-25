#!/usr/bin/env Rscript

# Supplementary Table 3: cage-level food-intake analysis.
# Input: mice_metabolome/<legacy body-weight workbook>, food-intake worksheet.
# Output: mice_metabolome/results_food_intake_four_group_analysis/.

analysis_id <- "s3_food_intake"
figure_label <- "Supplementary Table 3: food intake"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
