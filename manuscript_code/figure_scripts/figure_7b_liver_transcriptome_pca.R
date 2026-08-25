#!/usr/bin/env Rscript

# Figure 7b: liver-transcriptome PCA.
# Input: liver FPKM matrix and sample metadata.
# Method: 26 contamination-filtered samples; FPKM >= 1 in at least 8 samples;
#         top 5,000 variable genes; centered and unscaled PCA.
# Output: mice_liver_RNA-Seq/results/PCA_excluding_potential_contamination_*/.

analysis_id <- "f7b_rna_pca"
figure_label <- "Figure 7b: liver transcriptome PCA"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
