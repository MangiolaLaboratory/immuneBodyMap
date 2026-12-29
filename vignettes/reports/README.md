# Figure reports

[Analysis setup](../README.md) · [Data and models](../manifests/README.md) · [Project overview](../../README.md)

## Main figures

| Figure | Quarto report | Analysis |
| --- | --- | --- |
| 1B | [Fig1_umap.qmd](Fig1_umap.qmd) | Tissue and age UMAPs of adjusted pseudobulk expression |
| 2 | [Fig2.qmd](Fig2.qmd) | Body-wide and tissue-specific changes in immune composition |
| 4 | [Fig4.qmd](Fig4.qmd) | Ageing trajectories, shared genes and blood-trained ageing clocks |
| 5 | [Fig5.qmd](Fig5.qmd) | Sex differences across age decades and age-by-sex interactions |

## Supplementary figures

| Figure | Quarto report | Analysis |
| --- | --- | --- |
| S7–S8 | [Fig2_supplementary.qmd](Fig2_supplementary.qmd) | Body-wide and respiratory trajectories across cell types |
| Figure 4C expansion and S18–S20 | [Fig4_supplementary.qmd](Fig4_supplementary.qmd) | B-lineage gene overlap, over-representation analysis and clock performance |
| S21 | [Fig5_supplementary.qmd](Fig5_supplementary.qmd) | Significant tissue and cell-type trajectories from Figure 5D and 5F |

## Plasma niche figures and QC

| Report | Comparison |
| --- | --- |
| [Lung](plasma_niche_lung_age.qmd) | Age 50 and over versus under 50 |
| [Large intestine](plasma_niche_intestine_sex.qmd) | Males versus females aged 40 to 80 |

The figures require [13 files](../manifests/plasma_niche_inputs.csv) awaiting
Zenodo deposit. See the [run instructions](../README.md#plasma-niche-figures)
and [enrichment settings](../data/intermediate/README.md).

[plasma_niche_pseudobulk_qc.qmd](plasma_niche_pseudobulk_qc.qmd) covers
single-cell integration and pseudobulk quality control for the respiratory
system and large intestine.

[Report-specific R functions](R/) support the figure reports. Project-wide
[path helpers](../R/paths.R) locate the data and model files.
