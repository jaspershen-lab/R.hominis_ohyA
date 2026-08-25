#!/usr/bin/env Rscript

# Figure 7j: four-group comparison of prespecified liver lipid pools.
# Dependencies: Figure 7i significant-lipid table.
# Output: mice_metabolome/results_liver_diff_lipid_pools_four_group_comparison/.

analysis_id <- "f7j_lipid_pools"
figure_label <- "Figure 7j: four liver lipid pools"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
