# Plasma niche enrichment results

[published_enrichment.csv.gz](plasma_niche/published_enrichment.csv.gz) contains
the normalised enrichment scores (`NES`) and adjusted p-values (`p.adjust`)
used for the [lung](../../reports/plasma_niche_lung_age.qmd) and
[large intestine](../../reports/plasma_niche_intestine_sex.qmd) figures.
Each row identifies the analysis, gene set database, cell subtype and pathway.

The original run did not fix a random seed. Small differences between runs
can change which pathways pass the 0.05 false discovery rate threshold.
Both reports run gene set enrichment analysis with a fixed seed. The
`enrichment` parameter in each report controls which values appear in the figure.

- `published` (default) uses the original table and compares it with the new run.
- `recomputed` uses the results from the new run for the figure.

With the default data directory, the reports find this table in the repository.
If you set `IMMUNE_HEALTHY_BODY_MAP_DATA` to another directory, make this file
available under `intermediate/plasma_niche/` there for the default mode.
The [13 analysis inputs](../../manifests/plasma_niche_inputs.csv) are distributed
separately. See the [setup instructions](../../README.md#plasma-niche-figures).

Git tracks only this README and the reference table in this directory.
Other intermediate results stay local.
