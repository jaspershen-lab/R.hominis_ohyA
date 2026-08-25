#!/usr/bin/env Rscript

# Supplementary Figure 7a: longitudinal Shannon diversity.
# Input: metagenomic taxonomy counts and metadata for 120 samples.
# Method: rarefied top-1,000 bacterial species; mouse-aware longitudinal models.
# Output: mice_metagenomic/outputs/alpha_diversity/.

analysis_id <- "s7a_shannon"
figure_label <- "Supplementary Figure 7a: Shannon diversity"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
