# Rebuild Fig4 gene-expression ageing predictions

## Core script

```bash
export IMMUNE_HEALTHY_BODY_MAP_ROOT=/path/to/immuneHealthyBodyMap
export NEW_CELL_TYPE_ROOT=/path/to/NEW_CELL_TYPE   # local targets stores
export NEW_PRED_DIR=$IMMUNE_HEALTHY_BODY_MAP_ROOT/vignettes/data/intermediate/fig4
# optional: export FIG4_PRED_WORKERS=8

Rscript vignettes/scripts/rebuild_fig4_gene_predictions.R
```

Produces:

- `pred_fixed.rds`
- `pred_total.rds`

from the local `new_gene_hyp_df.rds` table and per-gene brms fits in `NEW_CELL_TYPE`.
This helper requires those inputs to be prepared in advance.

## Healthy covariate grid

```bash
FIG4_PRED_HEALTHY_META=TRUE Rscript vignettes/scripts/rebuild_fig4_gene_predictions.R
```

Predicts only on the decade × sex × ethnicity (× tissue) combinations observed
in healthy samples and writes:

- `pred_fixed_healthy_meta.rds`
- `pred_total_healthy_meta.rds`

[Figure 4](../reports/Fig4.qmd) uses these predictions for the gene-expression
distances. The [HPC pipeline](../targets_pipeline/README.md) contains the model fitting code.
Prediction draws use `FIG4_PRED_SEED` (default 42). Historical predictions
predate this setting, so individual draws can differ.

## Tissue extensions (stomach / missing)

These remain analysis-archive scripts (still require HPC inputs):

| Output | Historical script under `AGE_CLOCK_ARCHIVE` |
|--------|-----------------------------------------------|
| `pred_total_stomach.rds` | `TAR_stomach/stomach_pseudobulk_data.R` |
| `pred_total_missing.rds` | `TAR_missing_tissue/missing_tissue_data.R` |

Set `NEW_PRED_DIR` to the directory containing the prepared predictions.
Figure 4 restricts stomach predictions to decades with healthy samples, using
cellNexus metadata. The separate stomach modelling step is outside this helper.

See the [input inventory](../manifests/README.md) for the expression and
composition data sources.
