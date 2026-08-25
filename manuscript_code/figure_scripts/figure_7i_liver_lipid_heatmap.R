#!/usr/bin/env Rscript

# Figure 7i: heatmap of significant liver lipid-related metabolites.
# Dependencies: Figure 7h differential-metabolite table.
# Input: mice_metabolome/Sample_data.xlsx and Figure 7h outputs.
# Output: mice_metabolome/results_liver_sig_lipid_heatmaps/.

analysis_id <- "f7i_lipid_heatmap"
figure_label <- "Figure 7i: liver lipid heatmap"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
