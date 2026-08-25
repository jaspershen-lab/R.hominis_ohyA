#!/usr/bin/env Rscript

# Supplementary Figure 7d: metabolome PERMANOVA effect sizes by sample type.
# Input: mice_metabolome/Sample_data.xlsx.
# Effects: diet, 10-HSA, and diet-by-10-HSA interaction; 9,999 permutations.
# Output: mice_metabolome/results_level1_permanova/.

analysis_id <- "s7d_metabolome_permanova"
figure_label <- "Supplementary Figure 7d: metabolome PERMANOVA effect sizes"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
