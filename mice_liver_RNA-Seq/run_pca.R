#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(ggrepel)
})

expression_file <- "All_gene_fpkm.xlsx"
metadata_file <- "Metadata.xlsx"
font_cache_dir <- file.path(".codex_work", "fontconfig-cache")

args <- commandArgs(trailingOnly = TRUE)
allowed_args <- c(
  "--exclude-potential-contamination",
  "--all-genes",
  "--fpkm1-in-8-top5000",
  "--centroid-labels-pairwise-permanova"
)
unknown_args <- setdiff(args, allowed_args)
if (length(unknown_args) > 0) {
  stop("Unknown argument(s): ", paste(unknown_args, collapse = ", "))
}

potential_contamination <- c(
  "WF005", "WF007", "WF009", "WF012", "WF018", "WF020",
  "WF032", "WF034", "WF035", "WF036", "WF041", "WF042",
  "WF044", "WF047"
)
exclude_potential_contamination <-
  "--exclude-potential-contamination" %in% args
use_all_genes <- "--all-genes" %in% args
use_fpkm1_in_8_top5000 <- "--fpkm1-in-8-top5000" %in% args
use_centroid_labels_pairwise_permanova <-
  "--centroid-labels-pairwise-permanova" %in% args
if (use_all_genes && use_fpkm1_in_8_top5000) {
  stop("--all-genes and --fpkm1-in-8-top5000 cannot be used together.")
}
if (use_centroid_labels_pairwise_permanova &&
    !requireNamespace("vegan", quietly = TRUE)) {
  stop("Package 'vegan' is required for pairwise PERMANOVA.")
}
excluded_samples <- if (exclude_potential_contamination) {
  potential_contamination
} else {
  character(0)
}
analysis_suffix <- paste(
  c(
    if (exclude_potential_contamination) "excluding_potential_contamination",
    if (use_all_genes) "all_genes",
    if (use_fpkm1_in_8_top5000) "fpkm1_in_8_top5000",
    if (use_centroid_labels_pairwise_permanova) {
      "centroid_labels_pairwise_permanova"
    }
  ),
  collapse = "_"
)
output_dir <- if (nzchar(analysis_suffix)) {
  file.path("results", paste0("PCA_", analysis_suffix))
} else {
  file.path("results", "PCA")
}
plot_file_stem <- paste0(
  "liver_PCA_PC1_PC2",
  if (nzchar(analysis_suffix)) paste0("_", analysis_suffix) else ""
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = normalizePath(font_cache_dir))

message("Reading expression matrix...")
expression_df <- read_excel(expression_file, sheet = "All_gene_fpkm")
metadata <- read_excel(metadata_file, sheet = "Sheet1")

required_metadata <- c("sample", "Week", "Treatment")
missing_metadata <- setdiff(required_metadata, colnames(metadata))
if (length(missing_metadata) > 0) {
  stop("Metadata is missing columns: ", paste(missing_metadata, collapse = ", "))
}
if (anyDuplicated(metadata$sample)) {
  stop("Metadata contains duplicated sample IDs.")
}

all_sample_columns <- setdiff(colnames(expression_df), c("#ID", "Symbol"))
missing_in_expression <- setdiff(metadata$sample, all_sample_columns)
missing_in_metadata <- setdiff(all_sample_columns, metadata$sample)
if (length(missing_in_expression) > 0 || length(missing_in_metadata) > 0) {
  stop(
    "Sample mismatch. Missing in expression: ",
    paste(missing_in_expression, collapse = ", "),
    "; missing in metadata: ",
    paste(missing_in_metadata, collapse = ", ")
  )
}
if (!all(excluded_samples %in% all_sample_columns)) {
  stop(
    "Excluded sample IDs missing from expression matrix: ",
    paste(setdiff(excluded_samples, all_sample_columns), collapse = ", ")
  )
}

sample_columns <- setdiff(all_sample_columns, excluded_samples)
metadata <- metadata[match(sample_columns, metadata$sample), , drop = FALSE]
fpkm <- as.matrix(expression_df[, sample_columns])
storage.mode(fpkm) <- "double"

if (any(!is.finite(fpkm))) {
  stop("Expression matrix contains missing or non-finite values.")
}
if (any(fpkm < 0)) {
  stop("Expression matrix contains negative FPKM values.")
}

if (use_all_genes) {
  # Use every quantified gene. Constant genes are retained because they have
  # zero contribution after centering and do not affect an unscaled PCA.
  selected_expression <- log2(fpkm + 1)
  genes_used <- nrow(selected_expression)
  minimum_samples <- NA_integer_
  genes_passing_filters <- genes_used
} else {
  # Retain expressed genes, then use the 5,000 most variable
  # log2(FPKM + 1) genes for an overview PCA.
  minimum_samples <- if (use_fpkm1_in_8_top5000) {
    8L
  } else {
    ceiling(ncol(fpkm) * 0.20)
  }
  keep_expressed <- rowSums(fpkm >= 1) >= minimum_samples
  expressed_gene_indices <- which(keep_expressed)
  log_expression <- log2(fpkm[keep_expressed, , drop = FALSE] + 1)
  gene_variance <- apply(log_expression, 1, var)
  keep_variable <- is.finite(gene_variance) & gene_variance > 0
  variable_gene_indices <- expressed_gene_indices[which(keep_variable)]
  log_expression <- log_expression[keep_variable, , drop = FALSE]
  gene_variance <- gene_variance[keep_variable]
  genes_passing_filters <- nrow(log_expression)

  genes_used <- min(5000L, nrow(log_expression))
  top_indices <- order(gene_variance, decreasing = TRUE)[seq_len(genes_used)]
  selected_gene_indices <- variable_gene_indices[top_indices]
  selected_expression <- log_expression[top_indices, , drop = FALSE]
  selected_gene_table <- data.frame(
    gene_id = expression_df[["#ID"]][selected_gene_indices],
    symbol = expression_df[["Symbol"]][selected_gene_indices],
    samples_with_fpkm_ge_1 = rowSums(fpkm >= 1)[selected_gene_indices],
    variance_log2_fpkm_plus_1 = gene_variance[top_indices],
    stringsAsFactors = FALSE
  )
}
pca_input <- t(selected_expression)

pca <- prcomp(pca_input, center = TRUE, scale. = FALSE)
variance_explained <- 100 * (pca$sdev^2 / sum(pca$sdev^2))

scores <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC3 = pca$x[, 3],
  stringsAsFactors = FALSE
)
scores <- merge(scores, metadata, by = "sample", sort = FALSE)
scores <- scores[match(sample_columns, scores$sample), , drop = FALSE]

treatment_order <- c("ND", "ND+10-HSA", "HFD", "HFD+10-HSA")
scores$Treatment <- factor(scores$Treatment, levels = treatment_order)
plot_group_labels <- c(
  "ND" = "ND-Con",
  "ND+10-HSA" = "ND-10-HSA",
  "HFD" = "HFD-Con",
  "HFD+10-HSA" = "HFD-10-HSA"
)
scores$PlotGroup <- factor(
  unname(plot_group_labels[as.character(scores$Treatment)]),
  levels = unname(plot_group_labels[treatment_order])
)

group_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)

pairwise_permanova <- NULL
permanova_annotation <- NULL
if (use_centroid_labels_pairwise_permanova) {
  run_pairwise_permanova <- function(group_a, group_b, seed) {
    keep <- as.character(scores$PlotGroup) %in% c(group_a, group_b)
    pair_scores <- scores[keep, , drop = FALSE]
    pair_samples <- pair_scores$sample
    pair_input <- t(
      selected_expression[, pair_samples, drop = FALSE]
    )
    pair_distance <- dist(pair_input, method = "euclidean")
    pair_design <- data.frame(
      group = droplevels(pair_scores$PlotGroup),
      row.names = pair_samples
    )

    set.seed(seed)
    adonis_result <- vegan::adonis2(
      pair_distance ~ group,
      data = pair_design,
      permutations = 9999
    )

    dispersion <- vegan::betadisper(pair_distance, pair_design$group)
    set.seed(seed)
    dispersion_test <- vegan::permutest(dispersion, permutations = 9999)

    data.frame(
      comparison = paste(group_a, "vs", group_b),
      group_1 = group_a,
      group_2 = group_b,
      n_group_1 = sum(pair_design$group == group_a),
      n_group_2 = sum(pair_design$group == group_b),
      distance = "Euclidean on 5,000-gene log2(FPKM + 1) matrix",
      permutations = 9999L,
      pseudo_F = adonis_result$F[1],
      R2 = adonis_result$R2[1],
      p_value = adonis_result$`Pr(>F)`[1],
      permdisp_F = dispersion_test$tab$F[1],
      permdisp_p_value = dispersion_test$tab$`Pr(>F)`[1],
      stringsAsFactors = FALSE
    )
  }

  pairwise_permanova <- rbind(
    run_pairwise_permanova("HFD-Con", "ND-Con", 20260727),
    run_pairwise_permanova("HFD-Con", "HFD-10-HSA", 20260728)
  )

  format_p <- function(p_value) {
    if (p_value < 0.001) {
      "< 0.001"
    } else {
      sprintf("= %.3f", p_value)
    }
  }
  permanova_annotation <- paste(
    "Pairwise PERMANOVA (9,999 permutations)",
    sprintf(
      "HFD-Con vs ND-Con: P %s, R² = %.3f",
      format_p(pairwise_permanova$p_value[1]),
      pairwise_permanova$R2[1]
    ),
    sprintf(
      "HFD-Con vs HFD-10-HSA: P %s, R² = %.3f",
      format_p(pairwise_permanova$p_value[2]),
      pairwise_permanova$R2[2]
    ),
    sep = "\n"
  )
}

p <- ggplot(scores, aes(x = PC1, y = PC2, color = PlotGroup)) +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey80") +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey80")

if (use_centroid_labels_pairwise_permanova) {
  centroids <- aggregate(
    cbind(PC1, PC2) ~ PlotGroup,
    data = scores,
    FUN = mean
  )
  centroids$PlotGroup <- factor(
    centroids$PlotGroup,
    levels = levels(scores$PlotGroup)
  )
  centroid_match <- match(scores$PlotGroup, centroids$PlotGroup)
  scores$centroid_PC1 <- centroids$PC1[centroid_match]
  scores$centroid_PC2 <- centroids$PC2[centroid_match]

  p <- p +
    geom_segment(
      data = scores,
      aes(xend = centroid_PC1, yend = centroid_PC2),
      linewidth = 0.45,
      alpha = 0.42,
      show.legend = FALSE
    ) +
    geom_point(size = 3.2, shape = 16, alpha = 0.92) +
    geom_label(
      data = centroids,
      aes(label = PlotGroup),
      fill = "white",
      label.size = 0.35,
      fontface = "bold",
      size = 3.5,
      show.legend = FALSE
    ) +
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = permanova_annotation,
      hjust = 1.04,
      vjust = 1.12,
      size = 3.15,
      lineheight = 1.15,
      label.size = 0.3,
      fill = "white"
    )
} else {
  p <- p +
    geom_point(size = 3.2, shape = 16, alpha = 0.9) +
    geom_text_repel(
      aes(label = sample),
      size = 2.7,
      max.overlaps = Inf,
      box.padding = 0.25,
      point.padding = 0.2,
      min.segment.length = 0,
      segment.color = "grey70",
      segment.size = 0.25,
      show.legend = FALSE,
      seed = 20260727
    )
}

p <- p +
  scale_color_manual(values = group_colors, drop = FALSE) +
  labs(
    title = paste0(
      "Liver transcriptome PCA",
      if (exclude_potential_contamination) " — contamination-filtered" else ""
    ),
    subtitle = sprintf(
      "%d samples; log2(FPKM + 1); %s",
      nrow(scores),
      if (use_all_genes) {
        paste0("all ", format(genes_used, big.mark = ","), " quantified genes")
      } else if (use_fpkm1_in_8_top5000) {
        paste0(
          "FPKM >= 1 in at least 8 samples; top ",
          format(genes_used, big.mark = ","),
          " variable genes"
        )
      } else {
        paste0("top ", format(genes_used, big.mark = ","), " variable genes")
      }
    ),
    x = sprintf("PC1 (%.1f%%)", variance_explained[1]),
    y = sprintf("PC2 (%.1f%%)", variance_explained[2]),
    color = if (use_centroid_labels_pairwise_permanova) NULL else "Group"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey35"),
    axis.title = element_text(face = "bold"),
    legend.position = if (use_centroid_labels_pairwise_permanova) {
      "none"
    } else {
      "right"
    },
    legend.title = element_text(face = "bold"),
    plot.margin = margin(10, 18, 10, 10)
  )

ggsave(
  filename = file.path(output_dir, paste0(plot_file_stem, ".png")),
  plot = p,
  width = 9,
  height = 7,
  dpi = 320,
  bg = "white"
)
ggsave(
  filename = file.path(output_dir, paste0(plot_file_stem, ".pdf")),
  plot = p,
  width = 9,
  height = 7,
  device = cairo_pdf
)

variance_table <- data.frame(
  PC = paste0("PC", seq_along(variance_explained)),
  variance_percent = variance_explained,
  cumulative_percent = cumsum(variance_explained)
)

write.csv(
  scores,
  file.path(output_dir, "PCA_sample_scores.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  variance_table,
  file.path(output_dir, "PCA_variance_explained.csv"),
  row.names = FALSE,
  quote = TRUE
)
if (!use_all_genes) {
  write.csv(
    selected_gene_table,
    file.path(output_dir, "PCA_selected_genes.csv"),
    row.names = FALSE,
    quote = TRUE
  )
}
if (use_centroid_labels_pairwise_permanova) {
  write.csv(
    pairwise_permanova,
    file.path(output_dir, "PCA_pairwise_PERMANOVA.csv"),
    row.names = FALSE,
    quote = TRUE
  )
}

summary_lines <- c(
  sprintf("Samples: %d", ncol(fpkm)),
  sprintf("Excluded samples: %d", length(excluded_samples)),
  if (length(excluded_samples) > 0) {
    paste("Excluded sample IDs:", paste(excluded_samples, collapse = ", "))
  } else {
    "Excluded sample IDs: none"
  },
  sprintf("Input genes: %d", nrow(fpkm)),
  if (use_all_genes) {
    "Expression filter: none"
  } else if (use_fpkm1_in_8_top5000) {
    sprintf(
      "Expression filter: FPKM >= 1 in at least %d samples",
      minimum_samples
    )
  } else {
    sprintf(
      "Expression filter: FPKM >= 1 in at least %d samples (20%%)",
      minimum_samples
    )
  },
  if (use_all_genes) {
    sprintf("Genes retained before PCA: %d (no gene filtering)", genes_passing_filters)
  } else {
    sprintf(
      "Genes passing expression and non-zero variance filters: %d",
      genes_passing_filters
    )
  },
  if (use_all_genes) {
    sprintf("Genes used for PCA: all %d quantified genes", genes_used)
  } else {
    sprintf("Genes used for PCA: %d most variable genes", genes_used)
  },
  "Transformation: log2(FPKM + 1)",
  "PCA: genes centered; genes not variance-scaled",
  sprintf("PC1 variance explained: %.3f%%", variance_explained[1]),
  sprintf("PC2 variance explained: %.3f%%", variance_explained[2]),
  sprintf("PC3 variance explained: %.3f%%", variance_explained[3]),
  if (use_centroid_labels_pairwise_permanova) {
    "Pairwise significance test: PERMANOVA on Euclidean distances from the full selected 5,000-gene log2(FPKM + 1) matrix; 9,999 permutations"
  },
  if (use_centroid_labels_pairwise_permanova) {
    sprintf(
      "HFD-Con vs ND-Con: pseudo-F = %.6f, R2 = %.6f, P = %.6f, PERMDISP P = %.6f",
      pairwise_permanova$pseudo_F[1],
      pairwise_permanova$R2[1],
      pairwise_permanova$p_value[1],
      pairwise_permanova$permdisp_p_value[1]
    )
  },
  if (use_centroid_labels_pairwise_permanova) {
    sprintf(
      "HFD-Con vs HFD-10-HSA: pseudo-F = %.6f, R2 = %.6f, P = %.6f, PERMDISP P = %.6f",
      pairwise_permanova$pseudo_F[2],
      pairwise_permanova$R2[2],
      pairwise_permanova$p_value[2],
      pairwise_permanova$permdisp_p_value[2]
    )
  }
)
writeLines(summary_lines, file.path(output_dir, "PCA_method_summary.txt"))
message(paste(summary_lines, collapse = "\n"))
