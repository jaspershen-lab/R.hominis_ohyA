#!/usr/bin/env Rscript

# Supplementary Figure 7c: Week 8 top-50 genus heatmap.
# Input: corrected top-1,000 bacterial count table and sample metadata.
# Design: 10 individual mice per group at Week 8.
# Output: mice_metagenomic/outputs/W8_top50_genus_heatmap/.

analysis_id <- "s7c_genus_heatmap"
figure_label <- "Supplementary Figure 7c: Week 8 top-50 genus heatmap"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
