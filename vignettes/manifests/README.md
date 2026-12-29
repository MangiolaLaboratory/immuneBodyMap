# Data and model inventory

[Analysis setup](../README.md) · [Reports](../reports/README.md)

## Revised sccomp models

Download both L3 models from [Zenodo 25674020](https://doi.org/10.5281/zenodo.25674020).
Set `SCCOMP_ESTIMATES_DIR` to the folder containing both files.
The deposit also includes `model_manifest.tsv`.

| Use | File | MD5 |
| --- | --- | --- |
| Body-wide random effects | `estimates_age_decade___L3___disease_FALSE___immune_only_TRUE.rds` | `fc7f2828eee539de8094502d840dc7ac` |
| Tissue-specific interactions | `estimates_age_decade_interaction___L3___disease_FALSE___immune_only_TRUE.rds` | `e3fe43e4deaa381483cb31d4eabbe17e` |

The [earlier L3 and L0 release](https://doi.org/10.5281/zenodo.21389127)
belongs with the [pre-revision reports](https://github.com/MangiolaLaboratory/immuneBodyMap/tree/f1ffa11b5a156dcdf1f48c9f46bf86b91bb40094/vignettes/reports).
The L3 random-effect filename also occurs in that release with different contents.
Check the MD5 before using a previously downloaded file.

## Expression and reference data

| Resource | Source | Configuration |
| --- | --- | --- |
| Harmonised pseudobulk | [Zenodo 15798373](https://doi.org/10.5281/zenodo.15798373), `pseudobulk_se.h5ad`, MD5 `88c71c0fd1d6ce2fe15eccdd7b36110f` | `PSEUDOBULK_H5AD` |
| Donor identifiers and ages | Public cellNexus metadata for `hca_2024` and `hca_2025` | [Donor mapping](../reports/R/representation_masking.R) |
| Single-cell data for plasma niche QC | cellNexus metadata and count matrices | `CELLNEXUS_CACHE_DIR` |
| Disease grouping | [Reference CSV](../data/source_tables/disease_data_grouped_further.csv) | [Table notes](../data/source_tables/README.md) |
| Gene-expression fits | [HPC targets pipeline](../targets_pipeline/README.md) | `NEW_CELL_TYPE_ROOT` or `BRMS_MODEL_ROOT` |
| Clock features | [scImmuAging candidate genes](https://github.com/CiiM-Bioinformatics-group/scImmuAging/blob/112f8fab10c72aec6e7a7d83762a40117a1e6e24/data/all_model_inputfeatures.RDS) | Reference for BootstrapCell preparation |
| B-lineage gene sets | MSigDB 2026.1.Hs collections C2 and C5, with human gene annotations | `msigdbr` and `org.Hs.eg.db` |

The [analysis guide](../README.md) describes the prepared inputs still needed
for Figure 4. Model stores, clock assays and predictions are local analysis products.

## Plasma niche figures

[Input files and MD5 checksums](plasma_niche_inputs.csv) cover seven lung
files and six large intestine files (180 MB total). The Zenodo deposit is
pending. Set `PLASMA_NICHE_DATA` to the directory containing those files.
The [export script](../scripts/export_plasma_niche_inputs.R) prepares them
from the authors’ source analyses. The [reference enrichment results](../data/intermediate/README.md)
are included separately in this repository.

## Machine-readable inventories

- [Dataset manifest](dataset_manifest.csv) lists sources and their roles.
- [Large files](external_large_files.csv) lists versions, sizes and local settings.
- [Figure data map](figure_data_map.csv) connects each analysis to its report.
