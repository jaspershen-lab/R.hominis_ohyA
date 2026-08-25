#!/usr/bin/env Rscript

# Figure 7k: treatment-adjusted liver gene-metabolite network.
# Dependencies: Figure 7i significant-lipid table.
# Method: partial Spearman correlations controlling the four treatment groups;
#         26 matched contamination-filtered mice.
# Output: mice_metabolome/results_seven_genes_liver_metabolite_correlation_26clean/.

analysis_id <- "f7k_gene_metabolite_network"
figure_label <- "Figure 7k: gene-metabolite partial-correlation network"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
