#!/usr/bin/env Rscript

# Supplementary Figure 7e-f: plasma and fecal level-1 metabolome PCA.
# Input: mice_metabolome/Sample_data.xlsx.
# Fecal analysis uses one endpoint profile per mouse from the third collection.
# Output: mice_metabolome/results_level1_pca_custom_rep3/.

analysis_id <- "s7ef_plasma_feces_pca"
figure_label <- "Supplementary Figure 7e-f: plasma and fecal metabolome PCA"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
