#!/usr/bin/env Rscript

# Supplementary Figure 7b: Bray-Curtis PCoA.
# Dependencies: Supplementary Figure 7a filtered and rarefied matrix.
# Method: Lingoes-corrected PCoA on Bray-Curtis distances.
# Output: mice_metagenomic/outputs/alpha_diversity/bray_curtis_PCoA.png.

analysis_id <- "s7b_bray_pcoa"
figure_label <- "Supplementary Figure 7b: Bray-Curtis PCoA"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
