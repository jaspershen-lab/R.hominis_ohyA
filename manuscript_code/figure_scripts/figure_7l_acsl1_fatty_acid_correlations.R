#!/usr/bin/env Rscript

# Figure 7l: Acsl1 correlations with four hepatic fatty acids.
# Input: liver metabolomics, liver FPKM matrix, and RNA-seq metadata.
# Method: partial Spearman correlations controlling the four treatment groups.
# Output: mice_metabolome/results_Scd1_Acsl1_raw_FA_scatter_partial_stats_26clean/.

analysis_id <- "f7l_acsl1_fatty_acids"
figure_label <- "Figure 7l: Acsl1 versus hepatic fatty acids"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
