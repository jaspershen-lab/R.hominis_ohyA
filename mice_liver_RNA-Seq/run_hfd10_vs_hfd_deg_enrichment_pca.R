#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readxl)
  library(limma)
  library(ggplot2)
  library(ggrepel)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(GO.db)
})

expression_file <- "All_gene_fpkm.xlsx"
metadata_file <- "Metadata.xlsx"
annotation_file <- "All_Database_annotation.xls"
output_dir <- file.path(
  "results",
  "HFD10_vs_HFD_DEG_FDR0.05_absLog2FC0.5_enrichment_PCA4groups"
)
font_cache_dir <- file.path(".codex_work", "fontconfig-cache")

excluded_samples <- c(
  "WF005", "WF007", "WF009", "WF012", "WF018", "WF020",
  "WF032", "WF034", "WF035", "WF036", "WF041", "WF042",
  "WF044", "WF047"
)

comparison_treatments <- c("HFD", "HFD+10-HSA")
minimum_fpkm <- 1
minimum_expressed_samples <- 3L
fdr_cutoff <- 0.05
absolute_log2fc_cutoff <- 0.5

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = normalizePath(font_cache_dir))

message("Reading expression data and metadata...")
expression_df <- read_excel(expression_file, sheet = "All_gene_fpkm")
metadata <- read_excel(metadata_file, sheet = "Sheet1")

required_metadata <- c("sample", "Week", "Treatment")
if (!all(required_metadata %in% colnames(metadata))) {
  stop("Metadata is missing one or more required columns.")
}

all_expression_samples <- setdiff(
  colnames(expression_df),
  c("#ID", "Symbol")
)
all_retained_sample_columns <- setdiff(
  all_expression_samples,
  excluded_samples
)
metadata_all_retained <- metadata[
  metadata$sample %in% all_retained_sample_columns,
  ,
  drop = FALSE
]
metadata_all_retained <- metadata_all_retained[
  match(all_retained_sample_columns, metadata_all_retained$sample),
  ,
  drop = FALSE
]
if (nrow(metadata_all_retained) != 26 ||
    any(is.na(metadata_all_retained$sample))) {
  stop("Expected 26 retained samples with complete metadata.")
}

metadata <- metadata[
  !metadata$sample %in% excluded_samples &
    metadata$Treatment %in% comparison_treatments,
  ,
  drop = FALSE
]
metadata <- metadata[
  order(match(metadata$Treatment, comparison_treatments), metadata$sample),
  ,
  drop = FALSE
]

if (!identical(sort(unique(metadata$Week)), "W8")) {
  stop("The comparison samples are not all from Week W8.")
}
if (!identical(
  as.integer(table(factor(metadata$Treatment, levels = comparison_treatments))),
  c(6L, 6L)
)) {
  stop("Expected 6 retained samples in each comparison group.")
}

sample_columns <- metadata$sample
if (!all(sample_columns %in% colnames(expression_df))) {
  stop("One or more comparison samples are absent from the expression matrix.")
}

fpkm <- as.matrix(expression_df[, sample_columns])
storage.mode(fpkm) <- "double"
if (any(!is.finite(fpkm)) || any(fpkm < 0)) {
  stop("The FPKM matrix contains invalid values.")
}

gene_ids <- expression_df[["#ID"]]
gene_symbols <- expression_df[["Symbol"]]
if (anyDuplicated(gene_ids)) {
  stop("Expression matrix contains duplicated gene IDs.")
}

keep_expressed <- rowSums(fpkm >= minimum_fpkm) >= minimum_expressed_samples
filtered_fpkm <- fpkm[keep_expressed, , drop = FALSE]
filtered_gene_ids <- gene_ids[keep_expressed]
filtered_symbols <- gene_symbols[keep_expressed]
log_expression <- log2(filtered_fpkm + 1)
rownames(log_expression) <- filtered_gene_ids

message("Running limma differential-expression analysis...")
group <- factor(
  ifelse(metadata$Treatment == "HFD", "HFD", "HFD10"),
  levels = c("HFD", "HFD10")
)
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
contrast_matrix <- makeContrasts(HFD10 - HFD, levels = design)

fit <- lmFit(log_expression, design)
fit <- contrasts.fit(fit, contrast_matrix)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)

deg_table <- topTable(
  fit,
  number = Inf,
  sort.by = "P",
  adjust.method = "BH"
)
deg_table$gene_id <- rownames(deg_table)
deg_table$symbol <- filtered_symbols[
  match(deg_table$gene_id, filtered_gene_ids)
]
deg_table$mean_FPKM_HFD <- rowMeans(
  filtered_fpkm[, group == "HFD", drop = FALSE]
)[match(deg_table$gene_id, filtered_gene_ids)]
deg_table$mean_FPKM_HFD10 <- rowMeans(
  filtered_fpkm[, group == "HFD10", drop = FALSE]
)[match(deg_table$gene_id, filtered_gene_ids)]
deg_table$fdr_significant <- deg_table$adj.P.Val < fdr_cutoff
deg_table$large_effect_significant <-
  deg_table$fdr_significant &
  abs(deg_table$logFC) >= absolute_log2fc_cutoff
deg_table$direction <- "Not significant"
deg_table$direction[
  deg_table$fdr_significant & deg_table$logFC > 0
] <- "Up in HFD-10-HSA"
deg_table$direction[
  deg_table$fdr_significant & deg_table$logFC < 0
] <- "Down in HFD-10-HSA"
deg_table$volcano_class <- "Not significant"
deg_table$volcano_class[
  deg_table$large_effect_significant & deg_table$logFC > 0
] <- "Up in HFD-10-HSA"
deg_table$volcano_class[
  deg_table$large_effect_significant & deg_table$logFC < 0
] <- "Down in HFD-10-HSA"

output_columns <- c(
  "gene_id", "symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val",
  "B", "mean_FPKM_HFD", "mean_FPKM_HFD10", "fdr_significant",
  "large_effect_significant", "direction"
)
deg_table <- deg_table[, output_columns]

fdr_deg_table <- deg_table[deg_table$fdr_significant, , drop = FALSE]
strict_deg_table <- deg_table[
  deg_table$large_effect_significant,
  ,
  drop = FALSE
]

write.csv(
  deg_table,
  file.path(output_dir, "HFD10_vs_HFD_all_tested_genes_limma.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  fdr_deg_table,
  file.path(output_dir, "HFD10_vs_HFD_DEGs_FDR0.05.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  strict_deg_table,
  file.path(output_dir, "HFD10_vs_HFD_DEGs_FDR0.05_absLog2FC0.5.csv"),
  row.names = FALSE,
  quote = TRUE
)

target_pathway_names <- c(
  "ko00591" = "Linoleic acid metabolism",
  "ko03320" = "PPAR signaling pathway",
  "ko00071" = "Fatty acid degradation"
)
volcano_kegg_pathways <- read_excel(
  annotation_file,
  sheet = "Kegg.pathway",
  .name_repair = "minimal"
)
target_pathway_rows <- volcano_kegg_pathways[
  volcano_kegg_pathways$pathway_id %in% names(target_pathway_names),
  ,
  drop = FALSE
]
target_pathway_long <- do.call(
  rbind,
  lapply(seq_len(nrow(target_pathway_rows)), function(i) {
    pathway_id <- target_pathway_rows$pathway_id[i]
    data.frame(
      pathway_id = pathway_id,
      pathway = unname(target_pathway_names[pathway_id]),
      gene_id = trimws(unlist(strsplit(
        as.character(target_pathway_rows$Gene_id[i]),
        ";",
        fixed = TRUE
      ))),
      stringsAsFactors = FALSE
    )
  })
)
target_pathway_up_degs <- merge(
  target_pathway_long,
  strict_deg_table[
    strict_deg_table$logFC > 0,
    c("gene_id", "symbol", "logFC", "adj.P.Val"),
    drop = FALSE
  ],
  by = "gene_id",
  sort = FALSE
)
target_pathway_up_degs <- target_pathway_up_degs[
  order(target_pathway_up_degs$adj.P.Val, target_pathway_up_degs$symbol),
  ,
  drop = FALSE
]
write.csv(
  target_pathway_up_degs,
  file.path(
    output_dir,
    "HFD10_upregulated_linoleic_PPAR_fatty_acid_degradation_genes.csv"
  ),
  row.names = FALSE,
  quote = TRUE
)

volcano_data <- deg_table
volcano_data$minus_log10_fdr <- -log10(
  pmax(volcano_data$adj.P.Val, .Machine$double.xmin)
)
volcano_data$volcano_class <- "non-sig"
volcano_data$volcano_class[
  volcano_data$large_effect_significant & volcano_data$logFC > 0
] <- "up"
volcano_data$volcano_class[
  volcano_data$large_effect_significant & volcano_data$logFC < 0
] <- "down"
volcano_data$volcano_class <- factor(
  volcano_data$volcano_class,
  levels = c("down", "non-sig", "up")
)

label_data <- unique(
  target_pathway_up_degs[
    ,
    c("gene_id", "symbol", "logFC", "adj.P.Val"),
    drop = FALSE
  ]
)
label_data$minus_log10_fdr <- -log10(
  pmax(label_data$adj.P.Val, .Machine$double.xmin)
)
label_data$plot_label <- ifelse(
  is.na(label_data$symbol) | label_data$symbol == "",
  label_data$gene_id,
  label_data$symbol
)

volcano_colors <- c(
  "down" = "#8EC5DA",
  "non-sig" = "#D9D9D9",
  "up" = "#C95F61"
)
volcano_y_max <- max(volcano_data$minus_log10_fdr, na.rm = TRUE)
direction_y <- volcano_y_max * 1.14
direction_left_x <- min(volcano_data$logFC, na.rm = TRUE) * 0.72
direction_right_x <- max(volcano_data$logFC, na.rm = TRUE) * 0.72

volcano_plot <- ggplot(
  volcano_data,
  aes(
    x = logFC,
    y = minus_log10_fdr,
    color = volcano_class,
    size = minus_log10_fdr
  )
) +
  geom_vline(
    xintercept = c(-absolute_log2fc_cutoff, absolute_log2fc_cutoff),
    color = "grey65",
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = -log10(fdr_cutoff),
    color = "grey65",
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_point(alpha = 0.78) +
  geom_point(
    data = label_data,
    aes(
      x = logFC,
      y = minus_log10_fdr,
      size = minus_log10_fdr
    ),
    inherit.aes = FALSE,
    shape = 21,
    fill = "#C95F61",
    color = "#7F1D1D",
    stroke = 0.4,
    show.legend = FALSE
  ) +
  geom_text_repel(
    data = label_data,
    aes(
      x = logFC,
      y = minus_log10_fdr,
      label = plot_label
    ),
    inherit.aes = FALSE,
    color = "grey20",
    size = 2.65,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.color = "grey55",
    segment.size = 0.3,
    force = 1.6,
    ylim = c(0, volcano_y_max * 1.03),
    show.legend = FALSE,
    seed = 20260727
  ) +
  annotate(
    "text",
    x = direction_left_x,
    y = direction_y,
    label = "\u2190 Enriched in HFD",
    color = "#5FA9C5",
    fontface = "bold",
    size = 4
  ) +
  annotate(
    "text",
    x = direction_right_x,
    y = direction_y,
    label = "Enriched in HFD-10-HSA \u2192",
    color = "#B94F52",
    fontface = "bold",
    size = 4
  ) +
  scale_color_manual(values = volcano_colors, drop = FALSE) +
  scale_size_continuous(
    name = "-log10(FDR)",
    range = c(1.2, 5.8)
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.02, 0.18))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = "HFD-10-HSA vs HFD differential expression",
    subtitle = sprintf(
      "FDR < %.2f and |log2FC| >= %.1f; labeled genes belong to linoleic acid metabolism, PPAR signaling, or fatty acid degradation",
      fdr_cutoff,
      absolute_log2fc_cutoff
    ),
    x = "log2 fold change (HFD-10-HSA / HFD)",
    y = "-log10(FDR)",
    color = "Trend"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey35"),
    axis.title = element_text(face = "bold"),
    legend.position = "right",
    panel.border = element_rect(
      color = "grey30",
      fill = NA,
      linewidth = 0.6
    ),
    plot.margin = margin(20, 18, 10, 10)
  ) +
  guides(
    size = guide_legend(order = 1),
    color = guide_legend(
      order = 2,
      override.aes = list(size = 3.2, alpha = 1)
    )
  )

ggsave(
  file.path(output_dir, "HFD10_vs_HFD_volcano.png"),
  volcano_plot,
  width = 9,
  height = 7,
  dpi = 320,
  bg = "white"
)
ggsave(
  file.path(output_dir, "HFD10_vs_HFD_volcano.pdf"),
  volcano_plot,
  width = 9,
  height = 7,
  device = cairo_pdf
)

message("Building local GO and KEGG pathway mappings...")
go_wide <- read_excel(
  annotation_file,
  sheet = "GO.list",
  .name_repair = "minimal"
)
go_values <- as.matrix(go_wide[, 3:ncol(go_wide), drop = FALSE])
go_term2gene <- data.frame(
  term = as.vector(go_values),
  gene = rep(go_wide[[1]], times = ncol(go_values)),
  stringsAsFactors = FALSE
)
go_term2gene <- go_term2gene[
  !is.na(go_term2gene$term) &
    grepl("^GO:[0-9]{7}$", go_term2gene$term) &
    !is.na(go_term2gene$gene),
  ,
  drop = FALSE
]
go_term2gene <- unique(go_term2gene)

go_info <- suppressMessages(
  AnnotationDbi::select(
    GO.db,
    keys = unique(go_term2gene$term),
    columns = c("TERM", "ONTOLOGY"),
    keytype = "GOID"
  )
)
go_info <- go_info[
  !is.na(go_info$TERM) & !is.na(go_info$ONTOLOGY),
  ,
  drop = FALSE
]
go_info <- unique(go_info)
go_term2name <- unique(data.frame(
  term = go_info$GOID,
  name = go_info$TERM,
  stringsAsFactors = FALSE
))

kegg_pathways <- read_excel(
  annotation_file,
  sheet = "Kegg.pathway",
  .name_repair = "minimal"
)
kegg_gene_lists <- strsplit(
  as.character(kegg_pathways[["Gene_id"]]),
  ";",
  fixed = TRUE
)
kegg_term2gene <- data.frame(
  term = rep(kegg_pathways[["pathway_id"]], lengths(kegg_gene_lists)),
  gene = trimws(unlist(kegg_gene_lists)),
  stringsAsFactors = FALSE
)
kegg_term2gene <- unique(kegg_term2gene[
  !is.na(kegg_term2gene$term) &
    !is.na(kegg_term2gene$gene) &
    kegg_term2gene$gene != "",
  ,
  drop = FALSE
])
kegg_term2name <- unique(data.frame(
  term = kegg_pathways[["pathway_id"]],
  name = kegg_pathways[["#pathway"]],
  stringsAsFactors = FALSE
))

run_local_enrichment <- function(
  genes,
  universe,
  term2gene,
  term2name,
  gene_set_name
) {
  enrichment <- enricher(
    gene = unique(genes),
    universe = unique(universe),
    TERM2GENE = term2gene,
    TERM2NAME = term2name,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 5,
    maxGSSize = 5000
  )
  if (is.null(enrichment)) {
    return(data.frame())
  }
  result <- as.data.frame(enrichment)
  if (nrow(result) == 0) {
    return(result)
  }
  result$gene_set <- gene_set_name
  result
}

gene_sets <- list(
  All_threshold_DEGs = strict_deg_table$gene_id,
  Up_in_HFD10 = strict_deg_table$gene_id[strict_deg_table$logFC > 0],
  Down_in_HFD10 = strict_deg_table$gene_id[strict_deg_table$logFC < 0]
)
tested_gene_universe <- deg_table$gene_id

go_results_list <- lapply(names(gene_sets), function(gene_set_name) {
  run_local_enrichment(
    gene_sets[[gene_set_name]],
    tested_gene_universe,
    go_term2gene,
    go_term2name,
    gene_set_name
  )
})
go_results <- do.call(rbind, go_results_list)
if (is.null(go_results)) {
  go_results <- data.frame()
}
if (nrow(go_results) > 0) {
  go_results$ONTOLOGY <- go_info$ONTOLOGY[
    match(go_results$ID, go_info$GOID)
  ]
}

kegg_results_list <- lapply(names(gene_sets), function(gene_set_name) {
  run_local_enrichment(
    gene_sets[[gene_set_name]],
    tested_gene_universe,
    kegg_term2gene,
    kegg_term2name,
    gene_set_name
  )
})
kegg_results <- do.call(rbind, kegg_results_list)
if (is.null(kegg_results)) {
  kegg_results <- data.frame()
}

write.csv(
  go_results,
  file.path(output_dir, "GO_enrichment_all_gene_sets.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  kegg_results,
  file.path(output_dir, "KEGG_enrichment_all_gene_sets.csv"),
  row.names = FALSE,
  quote = TRUE
)

parse_ratio <- function(ratio_text) {
  parts <- strsplit(as.character(ratio_text), "/", fixed = TRUE)
  vapply(parts, function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
}

make_enrichment_plot <- function(
  enrichment_table,
  title,
  output_stem,
  maximum_terms = 15L
) {
  combined <- enrichment_table[
    enrichment_table$gene_set == "All_threshold_DEGs",
    ,
    drop = FALSE
  ]
  significant <- combined[
    !is.na(combined$p.adjust) & combined$p.adjust < fdr_cutoff,
    ,
    drop = FALSE
  ]
  if (nrow(significant) > 0) {
    plot_data <- head(
      significant[order(significant$p.adjust), , drop = FALSE],
      maximum_terms
    )
    plot_subtitle <- "Terms with enrichment FDR < 0.05"
  } else {
    plot_data <- head(
      combined[order(combined$p.adjust), , drop = FALSE],
      maximum_terms
    )
    plot_subtitle <- "No terms reached enrichment FDR < 0.05; top-ranked terms shown"
  }

  if (nrow(plot_data) == 0) {
    plot_object <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No annotated enrichment terms") +
      xlim(-1, 1) +
      ylim(-1, 1) +
      labs(title = title, subtitle = plot_subtitle) +
      theme_void(base_size = 11)
  } else {
    plot_data$GeneRatio_numeric <- parse_ratio(plot_data$GeneRatio)
    plot_data$minus_log10_fdr <- -log10(
      pmax(plot_data$p.adjust, .Machine$double.xmin)
    )
    plot_data$Description_wrapped <- vapply(
      plot_data$Description,
      function(x) paste(strwrap(x, width = 44), collapse = "\n"),
      character(1)
    )
    plot_data$Description_wrapped <- factor(
      plot_data$Description_wrapped,
      levels = rev(plot_data$Description_wrapped)
    )

    plot_object <- ggplot(
      plot_data,
      aes(
        x = GeneRatio_numeric,
        y = Description_wrapped,
        size = Count,
        color = minus_log10_fdr
      )
    ) +
      geom_point(alpha = 0.9) +
      scale_color_gradient(low = "#a6cfce", high = "#f1616a") +
      labs(
        title = title,
        subtitle = plot_subtitle,
        x = "Gene ratio",
        y = NULL,
        size = "Gene count",
        color = "-log10(FDR)"
      ) +
      theme_classic(base_size = 11) +
      theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(color = "grey35"),
        axis.title.x = element_text(face = "bold"),
        axis.text.y = element_text(size = 9)
      )
  }

  ggsave(
    file.path(output_dir, paste0(output_stem, ".png")),
    plot_object,
    width = 10,
    height = 7.5,
    dpi = 320,
    bg = "white"
  )
  ggsave(
    file.path(output_dir, paste0(output_stem, ".pdf")),
    plot_object,
    width = 10,
    height = 7.5,
    device = cairo_pdf
  )
}

make_enrichment_plot(
  go_results,
  "GO enrichment — HFD-10-HSA vs HFD",
  "GO_enrichment_dotplot",
  maximum_terms = 12L
)
make_enrichment_plot(
  kegg_results,
  "KEGG pathway enrichment — HFD-10-HSA vs HFD",
  "KEGG_enrichment_dotplot",
  maximum_terms = 15L
)

message("Running four-group PCA with all FDR-significant genes...")
if (nrow(fdr_deg_table) < 2) {
  stop("Fewer than two FDR-significant genes are available for PCA.")
}

all_retained_fpkm <- as.matrix(
  expression_df[, all_retained_sample_columns]
)
storage.mode(all_retained_fpkm) <- "double"
if (any(!is.finite(all_retained_fpkm)) || any(all_retained_fpkm < 0)) {
  stop("The retained-sample FPKM matrix contains invalid values.")
}
rownames(all_retained_fpkm) <- gene_ids
all_retained_log_expression <- log2(all_retained_fpkm + 1)

deg_pca_expression <- all_retained_log_expression[
  fdr_deg_table$gene_id,
  ,
  drop = FALSE
]
deg_pca <- prcomp(
  t(deg_pca_expression),
  center = TRUE,
  scale. = FALSE
)
deg_pca_variance <- 100 * deg_pca$sdev^2 / sum(deg_pca$sdev^2)

pca_scores <- data.frame(
  sample = rownames(deg_pca$x),
  PC1 = deg_pca$x[, 1],
  PC2 = deg_pca$x[, 2],
  PC3 = deg_pca$x[, 3],
  stringsAsFactors = FALSE
)
pca_scores <- merge(
  pca_scores,
  metadata_all_retained,
  by = "sample",
  sort = FALSE
)
pca_scores <- pca_scores[
  match(all_retained_sample_columns, pca_scores$sample),
  ,
  drop = FALSE
]
pca_scores$PlotGroup <- factor(
  unname(c(
    "ND" = "ND-Con",
    "ND+10-HSA" = "ND-10-HSA",
    "HFD" = "HFD-Con",
    "HFD+10-HSA" = "HFD-10-HSA"
  )[pca_scores$Treatment]),
  levels = c("ND-Con", "ND-10-HSA", "HFD-Con", "HFD-10-HSA")
)
if (any(is.na(pca_scores$PlotGroup))) {
  stop("One or more retained samples could not be assigned to a PCA group.")
}

pca_centroids <- aggregate(
  cbind(PC1, PC2) ~ PlotGroup,
  data = pca_scores,
  FUN = mean
)
pca_centroids$PlotGroup <- factor(
  pca_centroids$PlotGroup,
  levels = levels(pca_scores$PlotGroup)
)
centroid_match <- match(pca_scores$PlotGroup, pca_centroids$PlotGroup)
pca_scores$centroid_PC1 <- pca_centroids$PC1[centroid_match]
pca_scores$centroid_PC2 <- pca_centroids$PC2[centroid_match]

pca_colors <- c(
  "ND-Con" = "#65bab7",
  "ND-10-HSA" = "#a6cfce",
  "HFD-Con" = "#f1616a",
  "HFD-10-HSA" = "#f4a1b0"
)

deg_pca_plot <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2, color = PlotGroup)
) +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey80") +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey80") +
  geom_segment(
    aes(xend = centroid_PC1, yend = centroid_PC2),
    linewidth = 0.45,
    alpha = 0.42,
    show.legend = FALSE
  ) +
  geom_point(size = 3.4, shape = 16, alpha = 0.92) +
  geom_label(
    data = pca_centroids,
    aes(label = PlotGroup),
    fill = "white",
    label.size = 0.35,
    fontface = "bold",
    size = 3.5,
    show.legend = FALSE
  ) +
  scale_color_manual(values = pca_colors, drop = FALSE) +
  labs(
    title = "Four-group PCA using HFD-10-HSA vs HFD differential genes",
    subtitle = sprintf(
      "26 samples; all %d genes with differential-expression FDR < 0.05",
      nrow(fdr_deg_table)
    ),
    x = sprintf("PC1 (%.1f%%)", deg_pca_variance[1]),
    y = sprintf("PC2 (%.1f%%)", deg_pca_variance[2])
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "grey35"),
    axis.title = element_text(face = "bold"),
    legend.position = "none",
    plot.margin = margin(10, 18, 10, 10)
  )

ggsave(
  file.path(output_dir, "DEG_PCA_PC1_PC2.png"),
  deg_pca_plot,
  width = 9,
  height = 7,
  dpi = 320,
  bg = "white"
)
ggsave(
  file.path(output_dir, "DEG_PCA_PC1_PC2.pdf"),
  deg_pca_plot,
  width = 9,
  height = 7,
  device = cairo_pdf
)

pca_variance_table <- data.frame(
  PC = paste0("PC", seq_along(deg_pca_variance)),
  variance_percent = deg_pca_variance,
  cumulative_percent = cumsum(deg_pca_variance)
)
write.csv(
  pca_scores,
  file.path(output_dir, "DEG_PCA_sample_scores.csv"),
  row.names = FALSE,
  quote = TRUE
)
write.csv(
  pca_variance_table,
  file.path(output_dir, "DEG_PCA_variance_explained.csv"),
  row.names = FALSE,
  quote = TRUE
)

strict_up <- sum(
  strict_deg_table$logFC > 0,
  na.rm = TRUE
)
strict_down <- sum(
  strict_deg_table$logFC < 0,
  na.rm = TRUE
)
fdr_up <- sum(
  fdr_deg_table$logFC > 0,
  na.rm = TRUE
)
fdr_down <- sum(
  fdr_deg_table$logFC < 0,
  na.rm = TRUE
)
go_significant <- if (nrow(go_results) > 0) {
  sum(
    go_results$gene_set == "All_threshold_DEGs" &
      go_results$p.adjust < fdr_cutoff,
    na.rm = TRUE
  )
} else {
  0L
}
kegg_significant <- if (nrow(kegg_results) > 0) {
  sum(
    kegg_results$gene_set == "All_threshold_DEGs" &
      kegg_results$p.adjust < fdr_cutoff,
    na.rm = TRUE
  )
} else {
  0L
}

summary_lines <- c(
  "Comparison: HFD-10-HSA minus HFD",
  "Positive log2FC: higher expression in HFD-10-HSA",
  sprintf("Samples: %d HFD and %d HFD-10-HSA", sum(group == "HFD"), sum(group == "HFD10")),
  sprintf("Excluded potential-contamination samples: %s", paste(excluded_samples, collapse = ", ")),
  "Explicitly retained samples: WF033, WF046",
  "Input abundance type: FPKM (raw counts were not present in the workspace)",
  "Differential-expression method: limma-trend with robust empirical Bayes on log2(FPKM + 1)",
  sprintf(
    "Expression filter: FPKM >= %.1f in at least %d of 12 comparison samples",
    minimum_fpkm,
    minimum_expressed_samples
  ),
  sprintf("Genes tested: %d", nrow(deg_table)),
  sprintf(
    "FDR-significant genes (FDR < %.2f): %d (%d up, %d down)",
    fdr_cutoff,
    nrow(fdr_deg_table),
    fdr_up,
    fdr_down
  ),
  sprintf(
    "Large-effect significant genes (FDR < %.2f and |log2FC| >= %.1f): %d (%d up, %d down)",
    fdr_cutoff,
    absolute_log2fc_cutoff,
    nrow(strict_deg_table),
    strict_up,
    strict_down
  ),
  sprintf(
    "Enrichment input: genes with FDR < %.2f and |log2FC| >= %.1f; background: all genes tested by limma",
    fdr_cutoff,
    absolute_log2fc_cutoff
  ),
  "Enrichment method: one-sided hypergeometric over-representation analysis with BH-adjusted enrichment P values",
  sprintf("Significant GO terms (enrichment FDR < 0.05): %d", go_significant),
  sprintf("Significant KEGG pathways (enrichment FDR < 0.05): %d", kegg_significant),
  sprintf(
    "DEG PCA samples: 26 retained samples across ND-Con, ND-10-HSA, HFD-Con, and HFD-10-HSA"
  ),
  sprintf(
    "DEG PCA genes: all %d genes with differential-expression FDR < %.2f",
    nrow(fdr_deg_table),
    fdr_cutoff
  ),
  sprintf("DEG PCA PC1 variance explained: %.3f%%", deg_pca_variance[1]),
  sprintf("DEG PCA PC2 variance explained: %.3f%%", deg_pca_variance[2]),
  "Caution: DEG PCA uses genes selected from the HFD-10-HSA versus HFD comparison; separation of those groups is descriptive and not an independent significance test."
)
writeLines(
  summary_lines,
  file.path(output_dir, "analysis_method_summary.txt")
)
message(paste(summary_lines, collapse = "\n"))
