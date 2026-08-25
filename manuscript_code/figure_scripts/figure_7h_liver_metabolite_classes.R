#!/usr/bin/env Rscript

# Figure 7h: chemical-class distribution of differential liver metabolites.
# Input: mice_metabolome/Sample_data.xlsx.
# Selection: nominal P < 0.05 for HFD-10-HSA versus HFD-Con.
# Note: the complete enrichment step queries KEGG REST annotations.
# Output: mice_metabolome/results_liver_volcano_class_pdf_updated/.

analysis_id <- "f7h_metabolite_class"
figure_label <- "Figure 7h: liver differential-metabolite classes"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
