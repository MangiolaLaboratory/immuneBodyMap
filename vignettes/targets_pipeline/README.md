# Gene-expression modelling on HPC

This directory contains the R `targets` workflow for fitting per-gene `brms`
models within immune cell types. [Figure 1B](../reports/Fig1_umap.qmd)
uses adjusted expression estimates. [Figure 4](../reports/Fig4.qmd) uses
age contrasts and gene-expression predictions. The [B-lineage analysis](../reports/Fig4_supplementary.qmd)
also requires the complete set of tested genes.

## Inputs and configuration

- Download `pseudobulk_se.h5ad` from [Zenodo 15798373](https://doi.org/10.5281/zenodo.15798373).
  See [file checksums](../manifests/README.md).
- Review the [covariate code](functions/edit_covariates.R) and the
  [disease grouping table](../data/source_tables/README.md).
- Plan for HPC storage and memory. Per-gene fits and the complete `_targets/`
  stores are generated on the compute system and are outside the Zenodo sccomp deposit.

Set paths for your cluster using [the example configuration](../config/paths.example.env).
From the repository root, a typical configuration is

```bash
export IMMUNE_HEALTHY_BODY_MAP_ROOT="$PWD"
export PSEUDOBULK_H5AD=/path/to/pseudobulk_se.h5ad
export NEW_CELL_TYPE_ROOT=/path/to/model_stores
export TARGETS_USE_CREW=true
export TARGETS_SLURM_ACCOUNT=your_cluster_account
```

[batch_run.R](batch_run.R) is the driver. It uses [dynamic_tar_script.R](dynamic_tar_script.R)
and [functions/](functions/) to prepare one workflow per cell type.
Each store is located at `NEW_CELL_TYPE_ROOT/V1_<cell_type>/_targets/`,
with the cell type converted to a valid R name by `make.names()`.

## Target names

| Target | Role |
| --- | --- |
| `pseudobulk_sample` | Prepare sample metadata, counts and scaling |
| `feature_df` and `estimates_chunk` | Split features and fit per-gene models |
| `hypothesis_age_monotonic_and_adjust_tissue` | Calculate age contrasts and tissue-adjusted expression |
| `adjust_age` | Calculate age-adjusted expression |
| `hypothesis_sex_differ_at_decades` | Test sex differences by decade |

The current driver defaults to `TARGETS_MAKE_NAMES=adjust_age` and assumes
an existing store when it uses shortcut mode. Running that target alone does
not build every result needed for Figures 1 and 4. Check the available targets,
covariate paths and cluster configuration before submitting jobs.
See the [analysis guide](../README.md) for report prerequisites.
