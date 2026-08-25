#!/usr/bin/env Rscript

# Figure 7c: liver RNA-seq differential-expression volcano plot.
# Contrast: HFD-10-HSA versus HFD-Con, 6 versus 6 mice.
# Method: limma-trend on log2(FPKM + 1); FDR < 0.05 and |log2FC| >= 0.5.
# Output: mice_liver_RNA-Seq/results/HFD10_vs_HFD_DEG_*/.

analysis_id <- "f7c_rna_deg"
figure_label <- "Figure 7c: liver RNA differential expression"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
