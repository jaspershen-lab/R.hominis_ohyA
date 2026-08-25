# Figure-specific R entry points

This directory provides one executable R script for each reproducible manuscript panel. Each entry point documents its inputs, method, dependencies, and primary output directory. The underlying analysis implementation remains in the corresponding omics directory so that there is only one maintained version of each statistical workflow.

Combined panels Figure 7e-f and Supplementary Figure 7e-f each use one entry script. Figure 7a is a sampling overview rather than a statistical output. Figure 6 panels without traceable per-mouse input tables are not reconstructed.

See [`figure_script_manifest.tsv`](figure_script_manifest.tsv) for the complete mapping.
