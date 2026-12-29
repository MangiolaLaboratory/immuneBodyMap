# Running the immune ageing analyses

[Project overview](../README.md) · [Report index](reports/README.md) · [Data and checksums](manifests/README.md)

The Quarto source files in [reports/](reports/) correspond to the revised manuscript.
Start with the report for the figure of interest. Each report lists the R packages it loads.

## Choose the inputs for your figure

| Report | Requirements |
| --- | --- |
| [Figure 1B](reports/Fig1_umap.qmd) | Harmonised pseudobulk, covariate definitions and the tissue- and age-adjusted expression estimates from per-cell-type `targets` stores |
| [Figure 2](reports/Fig2.qmd) and [S7–S8](reports/Fig2_supplementary.qmd) | Both revised L3 sccomp models, with cellNexus metadata for donor analyses |
| [Figure 4](reports/Fig4.qmd) | Both L3 models, donor metadata, gene-expression fits and predictions, and BootstrapCell assays and metadata |
| [Figure 4 supplementary](reports/Fig4_supplementary.qmd) | Interaction L3 model, donor metadata, B-lineage gene tests, gene annotations, MSigDB and clock inputs |
| [Figure 5](reports/Fig5.qmd) and [S21](reports/Fig5_supplementary.qmd) | Both revised L3 models and cellNexus metadata |
| [Lung age](reports/plasma_niche_lung_age.qmd) and [large intestine sex](reports/plasma_niche_intestine_sex.qmd) | Subtype pseudobulks, cell coordinates and scores, communication inputs and the [reference enrichment table](data/intermediate/README.md) |
| [Plasma niche QC](reports/plasma_niche_pseudobulk_qc.qmd) | cellNexus metadata and single-cell counts, Seurat and Harmony |

## Configure the project

Install R and the Quarto CLI with knitr support. For composition reports, install
`sccomp` and `cellNexus` along with the packages listed in the report.
Run the following in a shell at the repository root.

```bash
export IMMUNE_HEALTHY_BODY_MAP_ROOT="$PWD"
export IMMUNE_HEALTHY_BODY_MAP_DATA="$PWD/vignettes/data"
export SCCOMP_ESTIMATES_DIR="$IMMUNE_HEALTHY_BODY_MAP_DATA/zenodo_release/sccomp_estimates"
```

Download both RDS files from [Zenodo 25674020](https://doi.org/10.5281/zenodo.25674020)
into `SCCOMP_ESTIMATES_DIR`. Check the filenames and MD5 values against the
[input inventory](manifests/README.md). Use a separate directory for each model release.

For expression analyses, set `PSEUDOBULK_H5AD` to the file from
[Zenodo 15798373](https://doi.org/10.5281/zenodo.15798373).
Set `NEW_CELL_TYPE_ROOT` to the parent directory of the cell-type model stores.
`BRMS_MODEL_ROOT` can override this location for the reports.
See [example environment settings](config/paths.example.env) and
[path resolution](R/paths.R). Keep machine-specific configuration in a local
environment file and load it before launching R.

## Render an individual report

With the relevant inputs and packages available, run a report from the repository root.

```bash
quarto render vignettes/reports/Fig2.qmd
```

Quarto writes HTML alongside the source by default. Reports that export figure
PDFs use `reports/figure_pdf/`. Local results and downloads live under the
configured data root in `figure_ready/`, `intermediate/`, `processed/` and
`zenodo_release/`. Git ignores local outputs and downloads. The repository
includes one [reference enrichment table](data/intermediate/README.md) under
`intermediate/` for the plasma niche figures.

## Gene models and clock inputs

The [HPC pipeline](targets_pipeline/README.md) contains the per-gene `brms`
fitting code used for Figures 1 and 4. Full model stores are generated on HPC.
The two sccomp downloads cover the composition analyses only.

Figure 4 also uses prepared gene predictions, including a separate stomach
analysis, and BootstrapCell expression assays with donor and observation
metadata. These inputs are outside the current Zenodo model deposit.
The complete workflow for Figures 1 and 4 has not been verified from an
empty working directory. Supplementary workbooks and saved plots are excluded
from the revised report inputs.

## Plasma niche QC

[The QC workflow](reports/plasma_niche_pseudobulk_qc.qmd) retrieves single cells,
checks dataset and sample coverage, integrates cells with Seurat and Harmony,
and generates six compartment-level pseudobulk objects across two tissue groups.
It writes the integrated Seurat object, pseudobulks and QC summaries under
`data/processed/plasma_niche/` by default. Use `PLASMA_NICHE_OUTPUT_DIR` to
choose a different destination. This report covers sample preparation and QC.

## Plasma niche figures

The lung report compares ages 50 and over with ages under 50. The large
intestine report compares males and females aged 40 to 80. Both use profiles
for annotated cell subtypes. The six QC pseudobulks cover broader compartments
and cannot replace these inputs.

The Zenodo deposit is pending. If you have the [13 input files](manifests/plasma_niche_inputs.csv),
check their MD5 values and place them in `vignettes/data/zenodo_release/plasma_niche/`
or set `PLASMA_NICHE_DATA` to their directory. From the repository root, run

```bash
Rscript vignettes/scripts/render_reports.R --mode plasma-niche
```

This mode runs only the two plasma niche figures. The default `figures` mode
and its `reduced` alias run the seven Figure 1, 2, 4 and 5 reports.
Render the QC report separately.

Both reports compute differential expression, enrichment, pathway scores and
cell communication. For the UMAP panels they read saved coordinates and UCell
scores. The code that generates them from cell counts is shown with execution
disabled. See the [enrichment settings](data/intermediate/README.md) for the
choice between original and recomputed values. PDFs and tables are written
under `processed/plasma_niche_figures/` in the configured data directory.
