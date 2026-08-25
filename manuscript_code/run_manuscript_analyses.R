#!/usr/bin/env Rscript

# Unified entry point for the mouse analyses used in the manuscript.
# This runner does not install packages, download inputs, or modify raw workbooks.

command_arguments <- commandArgs(trailingOnly = FALSE)
script_argument <- grep("^--file=", command_arguments, value = TRUE)
script_directory <- if (length(script_argument) == 1L) {
  dirname(normalizePath(sub("^--file=", "", script_argument)))
} else {
  normalizePath(getwd())
}
project_root <- normalizePath(file.path(script_directory, ".."), mustWork = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")

step <- function(script, workdir, args = character()) {
  list(script = script, workdir = workdir, args = args)
}

catalog <- list(
  s3_food_intake = list(
    label = "Supplementary Table 3: food intake",
    status = "ready",
    depends = character(),
    inputs = c("mice_metabolome/\u4f53\u91cd\u6570\u636e\u7edf\u8ba1.xlsx"),
    steps = list(step(
      "mice_metabolome/analyze_food_intake_four_groups.R",
      "mice_metabolome"
    ))
  ),
  f7b_rna_pca = list(
    label = "Figure 7b: liver transcriptome PCA",
    status = "ready",
    depends = character(),
    inputs = c(
      "mice_liver_RNA-Seq/All_gene_fpkm.xlsx",
      "mice_liver_RNA-Seq/Metadata.xlsx"
    ),
    steps = list(step(
      "mice_liver_RNA-Seq/run_pca.R",
      "mice_liver_RNA-Seq",
      c(
        "--exclude-potential-contamination",
        "--fpkm1-in-8-top5000",
        "--centroid-labels-pairwise-permanova"
      )
    ))
  ),
  f7c_rna_deg = list(
    label = "Figure 7c: HFD+10-HSA vs HFD differential expression",
    status = "ready",
    depends = character(),
    inputs = c(
      "mice_liver_RNA-Seq/All_gene_fpkm.xlsx",
      "mice_liver_RNA-Seq/Metadata.xlsx",
      "mice_liver_RNA-Seq/All_Database_annotation.xls"
    ),
    steps = list(step(
      "mice_liver_RNA-Seq/run_hfd10_vs_hfd_deg_enrichment_pca.R",
      "mice_liver_RNA-Seq"
    ))
  ),
  f7d_rna_kegg_heatmap = list(
    label = "Figure 7d: KEGG-gene-expression network heatmap",
    status = "ready",
    depends = c("f7c_rna_deg"),
    inputs = c(
      "mice_liver_RNA-Seq/All_gene_fpkm.xlsx",
      "mice_liver_RNA-Seq/Metadata.xlsx"
    ),
    steps = list(
      step(
        "mice_liver_RNA-Seq/run_hfd10_up_metabolic_top10_kegg_bubble.R",
        "mice_liver_RNA-Seq"
      ),
      step(
        "mice_liver_RNA-Seq/run_hfd10_up_metabolic_top10_spaced_sankey_bubble.R",
        "mice_liver_RNA-Seq"
      ),
      step(
        "mice_liver_RNA-Seq/scripts/plot_KEGG_gene_network_heatmap_26clean.R",
        "mice_liver_RNA-Seq"
      )
    )
  ),
  f7g_metabolome_pca = list(
    label = "Figure 7g: liver lipid-related metabolome PCA",
    status = "ready",
    depends = character(),
    inputs = c("mice_metabolome/Sample_data.xlsx"),
    steps = list(step(
      "mice_metabolome/plot_liver_pca_fa_acylcarnitine_pc.R",
      "mice_metabolome"
    ))
  ),
  f7h_metabolite_class = list(
    label = "Figure 7h: liver differential-metabolite classes",
    status = "ready",
    depends = character(),
    inputs = c("mice_metabolome/Sample_data.xlsx"),
    steps = list(
      step(
        "mice_metabolome/enrichment_liver_hfd_hsa_vs_hfd_p_lt_0.05.R",
        "mice_metabolome"
      ),
      step(
        "mice_metabolome/plot_liver_class_enrichment_count_pvalue_pdf.R",
        "mice_metabolome"
      )
    )
  ),
  f7i_lipid_heatmap = list(
    label = "Figure 7i: liver lipid heatmap",
    status = "ready",
    depends = c("f7h_metabolite_class"),
    inputs = c("mice_metabolome/Sample_data.xlsx"),
    steps = list(step(
      "mice_metabolome/plot_liver_sig_lipid_heatmaps.R",
      "mice_metabolome"
    ))
  ),
  f7j_lipid_pools = list(
    label = "Figure 7j: four liver lipid pools",
    status = "ready",
    depends = c("f7i_lipid_heatmap"),
    inputs = character(),
    steps = list(step(
      "mice_metabolome/compare_liver_diff_lipid_pools_four_groups.R",
      "mice_metabolome"
    ))
  ),
  f7k_gene_metabolite_network = list(
    label = "Figure 7k: group-adjusted gene-metabolite network",
    status = "ready",
    depends = c("f7i_lipid_heatmap"),
    inputs = c(
      "mice_metabolome/Sample_data.xlsx",
      "mice_liver_RNA-Seq/All_gene_fpkm.xlsx",
      "mice_liver_RNA-Seq/Metadata.xlsx"
    ),
    steps = list(
      step(
        "mice_metabolome/plot_seven_genes_liver_metabolite_correlation_heatmap_26clean.R",
        "mice_metabolome"
      ),
      step(
        "mice_metabolome/plot_partial_correlation_circular_network_26clean.R",
        "mice_metabolome"
      )
    )
  ),
  f7l_acsl1_fatty_acids = list(
    label = "Figure 7l: Acsl1 versus four hepatic fatty acids",
    status = "ready",
    depends = character(),
    inputs = c(
      "mice_metabolome/Sample_data.xlsx",
      "mice_liver_RNA-Seq/All_gene_fpkm.xlsx",
      "mice_liver_RNA-Seq/Metadata.xlsx"
    ),
    steps = list(step(
      "mice_metabolome/plot_Scd1_Acsl1_raw_FA_scatter_partial_stats_26clean.R",
      "mice_metabolome"
    ))
  ),
  s7a_shannon = list(
    label = "Supplementary Figure 7a: Shannon diversity",
    status = "ready",
    depends = character(),
    inputs = c(
      "mice_metagenomic/taxonomy.xlsx",
      "mice_metagenomic/Metadata.xlsx"
    ),
    steps = list(
      step(
        "mice_metagenomic/.codex_work/alpha_analysis/run_alpha_analysis.R",
        "mice_metagenomic/.codex_work/alpha_analysis"
      ),
      step(
        "mice_metagenomic/.codex_work/alpha_analysis/replot_custom_boxplots.R",
        "mice_metagenomic/.codex_work/alpha_analysis"
      )
    )
  ),
  s7b_bray_pcoa = list(
    label = "Supplementary Figure 7b: Bray-Curtis PCoA",
    status = "ready",
    depends = c("s7a_shannon"),
    inputs = character(),
    steps = list(step(
      "mice_metagenomic/.codex_work/alpha_analysis/plot_bray_pcoa_nmds.R",
      "mice_metagenomic/.codex_work/alpha_analysis"
    ))
  ),
  s7c_genus_heatmap = list(
    label = "Supplementary Figure 7c: W8 top-50 genus heatmap",
    status = "ready",
    depends = character(),
    inputs = c(
      "mice_metagenomic/outputs/reanalysis_corrected_metadata/filtered_bacterial_top1000_counts.csv",
      "mice_metagenomic/outputs/reanalysis_corrected_metadata/alpha_diversity_by_sample.csv"
    ),
    steps = list(step(
      "mice_metagenomic/.codex_work/w8_genus_heatmap/run_w8_top50_genus_heatmap.R",
      "mice_metagenomic"
    ))
  ),
  s7d_metabolome_permanova = list(
    label = "Supplementary Figure 7d: metabolome PERMANOVA effect sizes",
    status = "ready",
    depends = character(),
    inputs = c("mice_metabolome/Sample_data.xlsx"),
    steps = list(step(
      "mice_metabolome/permanova_level1_by_sample_type.R",
      "mice_metabolome"
    ))
  ),
  s7ef_plasma_feces_pca = list(
    label = "Supplementary Figure 7e-f: plasma and fecal metabolome PCA",
    status = "ready",
    depends = character(),
    inputs = c("mice_metabolome/Sample_data.xlsx"),
    steps = list(step(
      "mice_metabolome/pca_level1_by_sample_type_custom_rep3.R",
      "mice_metabolome"
    ))
  )
)

usage <- function() {
  cat(
    "Usage:\n",
    "  Rscript manuscript_code/run_manuscript_analyses.R --list\n",
    "  Rscript manuscript_code/run_manuscript_analyses.R --check\n",
    "  Rscript manuscript_code/run_manuscript_analyses.R --analysis <id[,id...]>\n",
    "  Rscript manuscript_code/run_manuscript_analyses.R --all\n",
    sep = ""
  )
}

list_catalog <- function() {
  rows <- do.call(rbind, lapply(names(catalog), function(id) {
    item <- catalog[[id]]
    data.frame(
      analysis_id = id,
      status = item$status,
      label = item$label,
      stringsAsFactors = FALSE
    )
  }))
  print(rows, row.names = FALSE, right = FALSE)
}

check_catalog <- function() {
  missing_count <- 0L
  for (id in names(catalog)) {
    item <- catalog[[id]]
    cat(sprintf("\n[%s] %s\n", id, item$label))
    for (input in item$inputs) {
      path <- file.path(project_root, input)
      exists <- file.exists(path)
      cat(sprintf("  %s input  %s\n", if (exists) "OK" else "MISSING", input))
      if (!exists) missing_count <- missing_count + 1L
    }
    for (analysis_step in item$steps) {
      path <- file.path(project_root, analysis_step$script)
      exists <- file.exists(path)
      cat(sprintf("  %s script %s\n", if (exists) "OK" else "MISSING", analysis_step$script))
      if (!exists) missing_count <- missing_count + 1L
    }
  }
  cat(sprintf("\nPreflight complete: %d missing required path(s).\n", missing_count))
  invisible(missing_count)
}

completed <- character()
run_analysis <- function(id) {
  if (id %in% completed) return(invisible(NULL))
  if (!id %in% names(catalog)) stop("Unknown analysis ID: ", id)
  item <- catalog[[id]]
  if (!identical(item$status, "ready")) {
    stop("Analysis is not marked ready: ", id, " (", item$status, ")")
  }
  for (dependency in item$depends) run_analysis(dependency)

  cat(sprintf("\n==> %s: %s\n", id, item$label))
  for (analysis_step in item$steps) {
    script_path <- normalizePath(
      file.path(project_root, analysis_step$script),
      mustWork = TRUE
    )
    workdir_path <- normalizePath(
      file.path(project_root, analysis_step$workdir),
      mustWork = TRUE
    )
    old_workdir <- setwd(workdir_path)
    on.exit(setwd(old_workdir), add = TRUE)
    cat("    Rscript ", analysis_step$script, " ",
        paste(analysis_step$args, collapse = " "), "\n", sep = "")
    exit_status <- system2(rscript, c(script_path, analysis_step$args))
    setwd(old_workdir)
    if (!identical(exit_status, 0L)) {
      stop("Analysis step failed with exit status ", exit_status, ": ",
           analysis_step$script)
    }
  }
  completed <<- c(completed, id)
  invisible(NULL)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) {
  usage()
  quit(status = 0L)
}

if (identical(args[1], "--list")) {
  list_catalog()
} else if (identical(args[1], "--check")) {
  missing_count <- check_catalog()
  quit(status = if (missing_count == 0L) 0L else 1L)
} else if (identical(args[1], "--all")) {
  for (id in names(catalog)) run_analysis(id)
} else if (identical(args[1], "--analysis")) {
  if (length(args) < 2L) stop("--analysis requires one or more comma-separated IDs")
  requested <- unique(trimws(strsplit(args[2], ",", fixed = TRUE)[[1]]))
  for (id in requested) run_analysis(id)
} else {
  usage()
  stop("Unknown argument: ", args[1])
}
