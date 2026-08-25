#!/usr/bin/env Rscript

# Figure 7d: KEGG-pathway, gene, and four-group expression heatmap.
# Dependencies: Figure 7c differential expression and KEGG intermediate tables.
# Input: liver FPKM matrix, metadata, and annotation-derived KEGG results.
# Output: mice_liver_RNA-Seq/results/HFD10_upregulated_KEGG_gene_network_heatmap_26clean/.

analysis_id <- "f7d_rna_kegg_heatmap"
figure_label <- "Figure 7d: KEGG-gene-expression heatmap"

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument[[1L]])))
runner <- normalizePath(file.path(script_directory, "..", "run_manuscript_analyses.R"), mustWork = TRUE)

cat("Running ", figure_label, "\n", sep = "")
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(runner), "--analysis", analysis_id))
if (!identical(status, 0L)) stop(figure_label, " failed with exit status ", status)
