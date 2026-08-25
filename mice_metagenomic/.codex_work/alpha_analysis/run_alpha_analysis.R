suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(lmerTest)
  library(emmeans)
  library(geepack)
  library(car)
})

set.seed(20260716)
options(contrasts = c("contr.sum", "contr.poly"))

root <- normalizePath(file.path(getwd(), "../.."), mustWork = TRUE)
out_dir <- Sys.getenv(
  "OUT_DIR",
  unset = file.path(root, "outputs", "alpha_diversity")
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

taxonomy_path <- file.path(root, "taxonomy.xlsx")
metadata_path <- file.path(root, "Metadata.xlsx")

taxonomy <- as.data.frame(read_excel(taxonomy_path))
metadata <- as.data.frame(read_excel(metadata_path))

tax_cols <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
sample_cols <- setdiff(names(taxonomy), tax_cols)

stopifnot(all(c("sample", "Week", "Treatment") %in% names(metadata)))
stopifnot(setequal(sample_cols, metadata$sample))
stopifnot(!anyDuplicated(metadata$sample))

metadata <- metadata %>%
  mutate(
    sample = as.character(sample),
    Week = factor(Week, levels = c("W1", "W4", "W8")),
    Treatment = factor(
      Treatment,
      levels = c("ND", "ND+10-HSA", "HFD", "HFD+10-HSA")
    ),
    Subject = sub("^W[0-9]+", "", sample)
  ) %>%
  arrange(Week, Treatment, Subject)

stopifnot(all(table(metadata$Subject) == 3))
stopifnot(all(tapply(as.character(metadata$Treatment), metadata$Subject,
                     function(x) length(unique(x))) == 1))

count_matrix_all <- as.matrix(taxonomy[, sample_cols])
storage.mode(count_matrix_all) <- "numeric"
count_matrix_all[is.na(count_matrix_all)] <- 0

bacterial_kingdoms <- c(
  "k__Pseudomonadati",
  "k__Bacillati",
  "k__Fusobacteriati",
  "k__Thermotogati"
)

kingdom_summary <- taxonomy %>%
  mutate(
    Total_Reads = rowSums(count_matrix_all),
    Domain_Class = case_when(
      kingdom %in% bacterial_kingdoms ~ "Bacteria",
      kingdom %in% c(
        "k__Methanobacteriati", "k__Thermoproteati",
        "k__Nanobdellati", "k__Promethearchaeati"
      ) ~ "Archaea",
      kingdom %in% c(
        "k__Heunggongvirae", "k__Bamfordvirae", "k__Orthornavirae",
        "k__Shotokuvirae", "k__Pararnavirae", "k__Sangervirae",
        "k__Zilligvirae"
      ) ~ "Virus",
      kingdom %in% c("k__Fungi", "k__Metazoa") ~ "Eukaryota",
      TRUE ~ "Unassigned/Unclassified"
    )
  ) %>%
  group_by(Domain_Class, kingdom) %>%
  summarise(Taxa_Rows = n(), Total_Reads = sum(Total_Reads), .groups = "drop") %>%
  mutate(Percent_of_All_Reads = 100 * Total_Reads / sum(Total_Reads)) %>%
  arrange(desc(Total_Reads))

bacterial_mask <- taxonomy$kingdom %in% bacterial_kingdoms
bacterial_tax <- taxonomy[bacterial_mask, tax_cols, drop = FALSE]
bacterial_counts <- count_matrix_all[bacterial_mask, , drop = FALSE]
rownames(bacterial_counts) <- seq_len(nrow(bacterial_counts))

prevalence_n <- rowSums(bacterial_counts > 0)
total_counts <- rowSums(bacterial_counts)
prevalence_min_n <- ceiling(0.10 * length(sample_cols))
prevalence_keep <- prevalence_n >= prevalence_min_n & total_counts > 0

eligible_tax <- bacterial_tax[prevalence_keep, , drop = FALSE]
eligible_counts <- bacterial_counts[prevalence_keep, , drop = FALSE]
eligible_prevalence <- prevalence_n[prevalence_keep]
eligible_totals <- total_counts[prevalence_keep]

rank_order <- order(
  eligible_totals,
  eligible_prevalence,
  decreasing = TRUE
)
target_n <- min(1000L, length(rank_order))
selected <- rank_order[seq_len(target_n)]

filtered_tax <- eligible_tax[selected, , drop = FALSE]
filtered_counts <- eligible_counts[selected, , drop = FALSE]
filtered_prevalence <- eligible_prevalence[selected]
filtered_totals <- eligible_totals[selected]

taxon_id <- apply(filtered_tax, 1, paste, collapse = "|")
stopifnot(!anyDuplicated(taxon_id))
rownames(filtered_counts) <- taxon_id

sample_order <- metadata$sample
filtered_counts <- filtered_counts[, sample_order, drop = FALSE]

sample_depth_before <- colSums(bacterial_counts[, sample_order, drop = FALSE])
sample_depth_filtered <- colSums(filtered_counts)
rarefaction_depth <- min(sample_depth_filtered)

rarefied_samples_by_taxa <- rrarefy(
  t(filtered_counts),
  sample = rarefaction_depth
)

observed <- specnumber(rarefied_samples_by_taxa)
shannon <- diversity(rarefied_samples_by_taxa, index = "shannon")
simpson <- diversity(rarefied_samples_by_taxa, index = "simpson")
estimated <- estimateR(rarefied_samples_by_taxa)
chao1 <- as.numeric(estimated["S.chao1", ])

alpha <- metadata %>%
  mutate(
    Bacterial_Reads_Before_Rare_Filter = as.numeric(sample_depth_before[sample]),
    Reads_After_1000_Taxa_Filter = as.numeric(sample_depth_filtered[sample]),
    Retained_Bacterial_Reads_pct =
      100 * Reads_After_1000_Taxa_Filter / Bacterial_Reads_Before_Rare_Filter,
    Rarefaction_Depth = rarefaction_depth,
    Observed = as.numeric(observed[sample]),
    Chao1 = as.numeric(chao1[match(sample, rownames(rarefied_samples_by_taxa))]),
    Shannon = as.numeric(shannon[sample]),
    Simpson = as.numeric(simpson[sample])
  )

metric_levels <- c("Observed", "Chao1", "Shannon", "Simpson")
alpha_long <- alpha %>%
  select(sample, Subject, Week, Treatment, all_of(metric_levels)) %>%
  pivot_longer(
    cols = all_of(metric_levels),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  mutate(Metric = factor(Metric, levels = metric_levels))

group_summary <- alpha_long %>%
  group_by(Metric, Week, Treatment) %>%
  summarise(
    N = n(),
    Mean = mean(Value),
    SD = sd(Value),
    SE = SD / sqrt(N),
    CI95_Low = Mean - qt(0.975, df = N - 1) * SE,
    CI95_High = Mean + qt(0.975, df = N - 1) * SE,
    Median = median(Value),
    Q1 = quantile(Value, 0.25),
    Q3 = quantile(Value, 0.75),
    .groups = "drop"
  )

fit_results <- list()
pair_treatment <- list()
pair_week <- list()

for (metric in metric_levels) {
  dat <- alpha %>%
    select(Subject, Week, Treatment, all_of(metric)) %>%
    rename(Value = all_of(metric))

  fit <- lmer(
    Value ~ Treatment * Week + (1 | Subject),
    data = dat,
    REML = FALSE
  )

  a <- as.data.frame(anova(fit, type = 3, ddf = "Satterthwaite"))
  a$Effect <- rownames(a)
  rownames(a) <- NULL
  fit_results[[metric]] <- data.frame(
    Metric = metric,
    Effect = a$Effect,
    NumDF = a$NumDF,
    DenDF = a$DenDF,
    F_value = a$`F value`,
    P_value = a$`Pr(>F)`,
    Singular_Fit = isSingular(fit, tol = 1e-5),
    stringsAsFactors = FALSE
  )

  em_treatment <- emmeans(fit, ~ Treatment | Week)
  pt <- as.data.frame(pairs(em_treatment, adjust = "BH"))
  pair_treatment[[metric]] <- data.frame(
    Metric = metric,
    Week = pt$Week,
    Contrast = pt$contrast,
    Estimate = pt$estimate,
    SE = pt$SE,
    df = pt$df,
    t_ratio = pt$t.ratio,
    P_adjust_BH = pt$p.value,
    stringsAsFactors = FALSE
  )

  em_week <- emmeans(fit, ~ Week | Treatment)
  pw <- as.data.frame(pairs(em_week, adjust = "BH"))
  pair_week[[metric]] <- data.frame(
    Metric = metric,
    Treatment = pw$Treatment,
    Contrast = pw$contrast,
    Estimate = pw$estimate,
    SE = pw$SE,
    df = pw$df,
    t_ratio = pw$t.ratio,
    P_adjust_BH = pw$p.value,
    stringsAsFactors = FALSE
  )
}

lmm_type3 <- bind_rows(fit_results) %>%
  group_by(Effect) %>%
  mutate(P_FDR_across_metrics = p.adjust(P_value, method = "BH")) %>%
  ungroup()

lmm_pairwise_treatment_by_week <- bind_rows(pair_treatment)
lmm_pairwise_week_by_treatment <- bind_rows(pair_week)

gee_results <- list()
gee_pair_treatment <- list()
gee_pair_week <- list()

for (metric in metric_levels) {
  dat <- alpha %>%
    select(Subject, Week, Treatment, all_of(metric)) %>%
    rename(Value = all_of(metric)) %>%
    mutate(Subject_ID = as.integer(factor(Subject))) %>%
    arrange(Subject_ID, Week)

  fit <- geeglm(
    Value ~ Treatment * Week,
    id = Subject_ID,
    data = dat,
    family = gaussian,
    corstr = "exchangeable",
    std.err = "san.se"
  )

  a <- as.data.frame(Anova(fit, type = 3, test = "Wald"))
  a$Effect <- rownames(a)
  rownames(a) <- NULL
  a <- a[a$Effect != "(Intercept)", , drop = FALSE]
  gee_results[[metric]] <- data.frame(
    Metric = metric,
    Effect = a$Effect,
    DF = a$Df,
    Wald_ChiSquare = a$Chisq,
    P_value = a$`Pr(>Chisq)`,
    Working_Correlation = as.numeric(fit$geese$alpha),
    stringsAsFactors = FALSE
  )

  em_treatment <- emmeans(fit, ~ Treatment | Week)
  pt <- as.data.frame(pairs(em_treatment, adjust = "BH"))
  gee_pair_treatment[[metric]] <- data.frame(
    Metric = metric,
    Week = pt$Week,
    Contrast = pt$contrast,
    Estimate = pt$estimate,
    Robust_SE = pt$SE,
    df = pt$df,
    t_ratio = pt$t.ratio,
    P_adjust_BH = pt$p.value,
    stringsAsFactors = FALSE
  )

  em_week <- emmeans(fit, ~ Week | Treatment)
  pw <- as.data.frame(pairs(em_week, adjust = "BH"))
  gee_pair_week[[metric]] <- data.frame(
    Metric = metric,
    Treatment = pw$Treatment,
    Contrast = pw$contrast,
    Estimate = pw$estimate,
    Robust_SE = pw$SE,
    df = pw$df,
    t_ratio = pw$t.ratio,
    P_adjust_BH = pw$p.value,
    stringsAsFactors = FALSE
  )
}

gee_type3 <- bind_rows(gee_results) %>%
  group_by(Effect) %>%
  mutate(P_FDR_across_metrics = p.adjust(P_value, method = "BH")) %>%
  ungroup()

pairwise_treatment_by_week <- bind_rows(gee_pair_treatment)
pairwise_week_by_treatment <- bind_rows(gee_pair_week)

filtering_qc <- data.frame(
  Step = c(
    "All taxonomy rows",
    "Confirmed bacterial kingdom rows",
    paste0("Bacterial rows present in at least ", prevalence_min_n,
           " of ", length(sample_cols), " samples (10%)"),
    "Top taxa retained by total abundance",
    "Rarefaction depth per sample"
  ),
  Taxa_or_Reads = c(
    nrow(taxonomy),
    nrow(bacterial_tax),
    sum(prevalence_keep),
    nrow(filtered_tax),
    rarefaction_depth
  ),
  Unit = c("taxa rows", "taxa rows", "taxa rows", "taxa rows", "reads/sample"),
  stringsAsFactors = FALSE
)

filtered_output <- cbind(
  Taxon_ID = taxon_id,
  filtered_tax,
  Rank_by_Total_Abundance = seq_len(nrow(filtered_tax)),
  Prevalence_N = filtered_prevalence,
  Prevalence_pct = 100 * filtered_prevalence / length(sample_cols),
  Total_Count = filtered_totals,
  as.data.frame(filtered_counts, check.names = FALSE)
)

sample_depths <- alpha %>%
  select(
    sample, Subject, Week, Treatment,
    Bacterial_Reads_Before_Rare_Filter,
    Reads_After_1000_Taxa_Filter,
    Retained_Bacterial_Reads_pct,
    Rarefaction_Depth
  )

write.csv(
  filtered_output,
  file.path(out_dir, "filtered_bacterial_top1000_counts.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(alpha, file.path(out_dir, "alpha_diversity_by_sample.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(group_summary, file.path(out_dir, "alpha_group_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(lmm_type3, file.path(out_dir, "lmm_type3_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(gee_type3, file.path(out_dir, "gee_type3_results.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(
  lmm_pairwise_treatment_by_week,
  file.path(out_dir, "lmm_pairwise_treatment_by_week.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(
  lmm_pairwise_week_by_treatment,
  file.path(out_dir, "lmm_pairwise_week_by_treatment.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(
  pairwise_treatment_by_week,
  file.path(out_dir, "pairwise_treatment_by_week.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(
  pairwise_week_by_treatment,
  file.path(out_dir, "pairwise_week_by_treatment.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)
write.csv(filtering_qc, file.path(out_dir, "filtering_qc.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(kingdom_summary, file.path(out_dir, "kingdom_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(sample_depths, file.path(out_dir, "sample_depths.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

palette <- c(
  "ND" = "#65bab7",
  "ND+10-HSA" = "#a6cfce",
  "HFD" = "#f1616a",
  "HFD+10-HSA" = "#f4a1b0"
)
plot_group_labels <- c(
  "ND" = "ND-Con",
  "ND+10-HSA" = "ND-10-HSA",
  "HFD" = "HFD-Con",
  "HFD+10-HSA" = "HFD-10-HSA"
)

metric_labels <- c(
  Observed = "Observed species",
  Chao1 = "Chao1 richness",
  Shannon = "Shannon index",
  Simpson = "Simpson index (1-D)"
)

p_box <- ggplot(
  alpha_long,
  aes(x = Week, y = Value, fill = Treatment, color = Treatment)
) +
  geom_boxplot(
    position = position_dodge(width = 0.78),
    width = 0.62,
    outlier.shape = NA,
    alpha = 0.32,
    linewidth = 0.45
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.11,
      dodge.width = 0.78,
      seed = 20260716
    ),
    size = 1.35,
    alpha = 0.78
  ) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(metric_labels)
  ) +
  scale_fill_manual(values = palette, labels = plot_group_labels) +
  scale_color_manual(values = palette, labels = plot_group_labels) +
  labs(
    title = "Alpha diversity across treatment groups and time points",
    subtitle = paste0(
      "Top 1,000 prevalent bacterial species; rarefied to ",
      format(rarefaction_depth, big.mark = ","), " reads/sample"
    ),
    x = "Time point",
    y = NULL,
    fill = "Treatment",
    color = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "#4B5563", size = 10),
    strip.background = element_rect(fill = "#F3F4F6", color = "#D1D5DB"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal"
  )

ggsave(
  file.path(out_dir, "alpha_diversity_boxplots.png"),
  p_box,
  width = 11.5,
  height = 8,
  dpi = 300,
  bg = "white"
)

p_trend <- ggplot(
  group_summary,
  aes(
    x = Week,
    y = Mean,
    group = Treatment,
    color = Treatment,
    fill = Treatment
  )
) +
  geom_ribbon(
    aes(ymin = CI95_Low, ymax = CI95_High),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.3) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(metric_labels)
  ) +
  scale_color_manual(values = palette, labels = plot_group_labels) +
  scale_fill_manual(values = palette, labels = plot_group_labels) +
  labs(
    title = "Alpha diversity trajectories",
    subtitle = "Points are group means; ribbons are 95% confidence intervals",
    x = "Time point",
    y = NULL,
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(color = "#4B5563", size = 10),
    strip.background = element_rect(fill = "#F3F4F6", color = "#D1D5DB"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

ggsave(
  file.path(out_dir, "alpha_diversity_trajectories.png"),
  p_trend,
  width = 11.5,
  height = 8,
  dpi = 300,
  bg = "white"
)

analysis_notes <- c(
  "Analysis parameters",
  paste0("Samples: ", nrow(metadata), "; subjects: ", n_distinct(metadata$Subject)),
  paste0("Groups: ", paste(levels(metadata$Treatment), collapse = ", ")),
  paste0("Time points: ", paste(levels(metadata$Week), collapse = ", ")),
  paste0("Confirmed bacterial kingdoms: ",
         paste(sub("^k__", "", bacterial_kingdoms), collapse = ", ")),
  paste0("Prevalence filter: present (>0) in at least ", prevalence_min_n,
         " of ", length(sample_cols), " samples (10%)"),
  paste0("Retained taxa: ", nrow(filtered_tax),
         " ranked by total read abundance after prevalence filtering"),
  paste0("Rarefaction depth: ", rarefaction_depth, " reads/sample"),
  "Alpha metrics: Observed species, Chao1, Shannon, Simpson (1-D)",
  "Primary overall statistics: Gaussian GEE with robust sandwich SE, exchangeable within-mouse correlation, Treatment × Week",
  "Primary pairwise statistics: GEE estimated marginal mean contrasts with Benjamini-Hochberg adjustment",
  "Sensitivity statistics: linear mixed-effects model, Treatment × Week fixed effects, Subject random intercept",
  "Random seed: 20260716"
)
writeLines(analysis_notes, file.path(out_dir, "analysis_notes.txt"))

cat("Analysis complete\n")
cat("Retained taxa:", nrow(filtered_tax), "\n")
cat("Rarefaction depth:", rarefaction_depth, "\n")
cat("Output:", out_dir, "\n")
