#!/usr/bin/env Rscript

# Figure 7e-f: Western-blot membranes and densitometry.
# External input: WB_results/ beside the Mice_omics project directory.
# Optional override: set WB_RESULTS_DIR to the verified membrane-image directory.
# Output: mice_liver_RNA-Seq/results/WB_results_verified_analysis/.

figure_label <- "Figure 7e-f: Western blot"
command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
project_root <- normalizePath(file.path(script_directory, "..", ".."), mustWork = TRUE)
analysis_script <- file.path(project_root, "mice_liver_RNA-Seq", "make_wb_results_verified.R")
work_directory <- file.path(project_root, "mice_liver_RNA-Seq")

cat("Running ", figure_label, "\n", sep = "")
old_working_directory <- setwd(work_directory)
on.exit(setwd(old_working_directory), add = TRUE)
status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(analysis_script))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
