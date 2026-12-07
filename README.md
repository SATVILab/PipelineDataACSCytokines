# PipelineDataACSCytokines

`PipelineDataACSCytokines` provides the shared R functions for gating, summarising, and FlowSOM-clustering cytokine-positive T cells (including COMPASS, HLA-DR, and multi-marker cytokine combinations) from per-lineage ACS CyTOF FCS files.

It is used by both branches (`primary` and `flowsom`) of [`DataTidyACSCyTOFCytokinesTCells`](https://github.com/SATVILab/DataTidyACSCyTOFCytokinesTCells) within the [`CompACSCyTOFTCells`](https://github.com/SATVILab/CompACSCyTOFTCells) research compendium.

## Functional modules

| Module | Key exported functions | Purpose |
|---|---|---|
| **Gating & preprocessing** | `create_gatingset()`, `preprocess_cytokine_data()`, `label_cytokines()`, `get_faust_cyt_pos()` | Load lineage FCS files into `flowWorkspace::GatingSet` objects, apply cytokine positivity gates, and label multi-cytokine combinations. |
| **FlowSOM clustering & summaries** | `load_fs_for_flowsom()`, `fit_flowsom()`, `get_expr_flowsom()`, `get_fs_cluster_freq()`, `get_post_probs()`, `save_list()` | Prepare expression matrices, fit FlowSOM models on cytokine-positive T cells, extract cluster frequencies and posterior probabilities, and persist structured outputs. |
| **Diagnostic & summary plots** | `plot_flowsom()`, `plot_dim_red()`, `plot_freq()`, `plot_marker_density_by_cluster()` | Visualise FlowSOM cluster maps, dimensionality reductions (t-SNE/UMAP), per-cluster marker densities, and cytokine frequencies. |
| **Path helpers** | `get_dir_fcs_cyt()`, `get_dir_flowsom_cyt()` | Resolve standardized FCS and FlowSOM output directories. |

## Installation

Install from GitHub:

```r
# install.packages("remotes")
remotes::install_github("SATVILab/PipelineDataACSCytokines@primary")
```

Within the [`CompACSCyTOFTCells`](https://github.com/SATVILab/CompACSCyTOFTCells) compendium, this package is restored automatically via `renv::restore()` (or pre-installed in the shared container `ghcr.io/satvilab/compacscytoftcells:latest`).

## License & citation

Licensed under the MIT License (see [LICENSE.md](LICENSE.md)). See [CITATION.cff](CITATION.cff) for citation metadata.
