# A multi-tissue immune map across 5,045 single-cell donors reveals body-wide asynchronous immune ageing

This repository accompanies the revised manuscript submitted to *Nature Aging*.
We use single-cell data to study how immune cell composition and gene expression
change with age across tissues, and how these trajectories differ by sex.

**[Browse the figure reports](vignettes/reports/README.md)** · [Set up the analyses](vignettes/README.md) · [Find data and models](vignettes/manifests/README.md)

## Figures

| Figure | Analysis | Related reports |
| --- | --- | --- |
| [1B](vignettes/reports/Fig1_umap.qmd) | Tissue and age patterns in immune cell expression | [Gene modelling on HPC](vignettes/targets_pipeline/README.md) |
| [2](vignettes/reports/Fig2.qmd) | Ageing trajectories of immune cell composition across tissues | [S7–S8](vignettes/reports/Fig2_supplementary.qmd) |
| [4](vignettes/reports/Fig4.qmd) | Composition and expression trajectories, age-associated genes and blood-trained ageing clocks | [B-lineage enrichment and S18–S20](vignettes/reports/Fig4_supplementary.qmd) |
| [5](vignettes/reports/Fig5.qmd) | Sex differences in immune ageing | [S21](vignettes/reports/Fig5_supplementary.qmd) |

The [lung age](vignettes/reports/plasma_niche_lung_age.qmd) and
[large intestine sex](vignettes/reports/plasma_niche_intestine_sex.qmd)
reports analyse the plasma cell niche. Their [13 input files](vignettes/manifests/plasma_niche_inputs.csv)
are awaiting a Zenodo deposit.
The [plasma niche QC report](vignettes/reports/plasma_niche_pseudobulk_qc.qmd)
prepares pseudobulk profiles for plasma, stromal and epithelial cells in the
respiratory system and large intestine.

## Interactive body map

The [Shiny application](app/)
shows modelled immune cell proportions by tissue, sex, decade of life and ethnicity.
Run `shiny::runApp("app")` from the repository root.
The optional [VizModules](https://cran.r-project.org/package=VizModules) tabs
show composition, variation among samples, ageing trends and a tissue heatmap.
Use `immune_map_app(extra_tabs = FALSE)` in `app/app.r` to display just the
[body maps](https://github.com/jespermaag/gganatogram), data table and About page.

## Data and computing

- [Revised sccomp models](https://doi.org/10.5281/zenodo.25674020) include two L3 fits for body-wide and tissue-specific estimates.
- [Harmonised pseudobulk](https://doi.org/10.5281/zenodo.15798373) provides `pseudobulk_se.h5ad` for expression analyses.
- The reports use public cellNexus metadata and, for plasma niche QC, single-cell counts.

Full per-gene `brms` fitting requires high-performance computing (HPC).
The [analysis guide](vignettes/README.md) explains which reports require additional
model stores or prepared inputs. A fresh checkout alone cannot render every figure.

## Earlier submission

The [pre-revision code snapshot](https://github.com/MangiolaLaboratory/immuneBodyMap/tree/f1ffa11b5a156dcdf1f48c9f46bf86b91bb40094)
preserves the earlier reports and the supporting files tracked at that commit.
The [earlier sccomp deposit](https://doi.org/10.5281/zenodo.21389127) contains L3 and L0 fits.
Keep those files separate from the revised models because one L3 filename is shared.

## Citation and licence

When citing an analysis, identify the manuscript, the Git commit and the
Zenodo records used. See the [repository licence](LICENSE.md).
