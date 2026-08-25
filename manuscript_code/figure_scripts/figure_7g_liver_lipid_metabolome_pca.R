#!/usr/bin/env Rscript

# Figure 7g: PCA of liver lipid-related level-1 metabolites.
# Input: mice_metabolome/Sample_data.xlsx.
# Features: fatty acids, acylcarnitines, and phosphatidylcholines.
# Output: mice_metabolome/results_liver_pca_fa_acylcarnitine_pc/.

analysis_id <- "f7g_metabolome_pca"
figure_label <- "Figure 7g: liver lipid-related metabolome PCA"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
