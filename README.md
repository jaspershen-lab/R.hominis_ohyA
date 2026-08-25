# R. hominis ohyA mouse multi-omics analysis

This repository contains the R code used to reproduce the mouse multi-omics analyses associated with the manuscript. Raw data and generated results are intentionally excluded from the repository at this stage.

## Repository layout

- `manuscript_code/figure_scripts/`: one executable R entry point per manuscript panel.
- `manuscript_code/run_manuscript_analyses.R`: dependency-aware analysis runner.
- `mice_liver_RNA-Seq/`: liver transcriptome and Western-blot analysis code.
- `mice_metabolome/`: liver, plasma, and fecal metabolome analysis code.
- `mice_metagenomic/`: longitudinal fecal metagenome analysis code.

The panel-to-script mapping is available in [`manuscript_code/figure_scripts/figure_script_manifest.tsv`](manuscript_code/figure_scripts/figure_script_manifest.tsv).

## Run an individual panel

Each panel entry point can be run from any working directory. Dependencies are executed automatically.

```bash
Rscript manuscript_code/figure_scripts/figure_7b_liver_transcriptome_pca.R
Rscript manuscript_code/figure_scripts/figure_7h_liver_metabolite_classes.R
Rscript manuscript_code/figure_scripts/supplementary_figure_7c_w8_genus_heatmap.R
```

To inspect the expected inputs without running analyses:

```bash
Rscript manuscript_code/run_manuscript_analyses.R --check
```

## Data not included

The scripts expect the following files in their corresponding directories. These files are not committed:

- `mice_liver_RNA-Seq/All_gene_fpkm.xlsx`
- `mice_liver_RNA-Seq/Metadata.xlsx`
- `mice_liver_RNA-Seq/All_Database_annotation.xls`
- `mice_metabolome/Sample_data.xlsx`
- the legacy mouse body-weight and food-intake workbook in `mice_metabolome/`
- `mice_metagenomic/taxonomy.xlsx`
- `mice_metagenomic/Metadata.xlsx`
- corrected/derived metagenomic count and metadata tables under `mice_metagenomic/outputs/`
- verified Western-blot membrane images under an external `WB_results/` directory

The Western-blot input directory can be overridden with `WB_RESULTS_DIR`.

## Main R dependencies

The analyses use CRAN and Bioconductor packages including `ape`, `car`, `circlize`, `clusterProfiler`, `ComplexHeatmap`, `dplyr`, `emmeans`, `geepack`, `ggforce`, `ggnewscale`, `ggplot2`, `ggpubr`, `ggrepel`, `limma`, `lmerTest`, `nlme`, `patchwork`, `readr`, `readxl`, `tidyr`, and `vegan`.

## Scope

The repository includes mouse analyses used for Figure 7, Supplementary Figure 7, and Supplementary Table 3. Figure 6 panels without traceable per-mouse raw tables or final analysis code are not reconstructed from manuscript images.
