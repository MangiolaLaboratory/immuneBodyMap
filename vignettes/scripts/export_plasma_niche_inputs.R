#!/usr/bin/env Rscript
# Build the minimal Zenodo deposit behind the two plasma niche figures:
#   reports/plasma_niche_lung_age.qmd
#   reports/plasma_niche_intestine_sex.qmd
#
# Author-only step. It reads the working analysis repository and is not needed
# to reproduce the figures once the deposit is downloaded.
#
#   PLASMA_NICHE_SOURCE=<analysis repository> \
#     Rscript vignettes/scripts/export_plasma_niche_inputs.R <part> [<part> ...]
#
# Parts: lung_plasma lung_epithelial intestine_plasma intestine_epithelial
#        lung_communication intestine_communication published_enrichment checksums
#
# The deposit goes to PLASMA_NICHE_DATA. The counts of single cells are not part of
# it: they go to data/processed/plasma_niche_cell_counts/, where the code in the
# section "From cell counts to the maps" of each report turns them into the
# *_cells.rds files of the deposit. Run that before `checksums`.
#
# The two communication parts also need the cellNexus parquet files:
#   CELLNEXUS_COMMUNICATION  cellNexus_lr_signaling_pathway_strength.parquet
#   CELLNEXUS_METADATA       cellNexus cell metadata, hca2024_v2.3.2.parquet

suppressPackageStartupMessages({
  library(dplyr)
  library(SingleCellExperiment)
  library(HDF5Array)
})

source_root <- Sys.getenv("PLASMA_NICHE_SOURCE")
if (!dir.exists(source_root)) stop("Set PLASMA_NICHE_SOURCE to the analysis repository.")
out_dir <- Sys.getenv(
  "PLASMA_NICHE_DATA",
  unset = file.path("vignettes", "data", "zenodo_release", "plasma_niche")
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(name) file.path(out_dir, name)
counts_dir <- file.path("vignettes", "data", "processed", "plasma_niche_cell_counts")
dir.create(counts_dir, recursive = TRUE, showWarnings = FALSE)
lung <- function(...) file.path(source_root, "lung_plasma_depletion_mechanism", ...)
intestine <- function(...) file.path(source_root, "intestine_plasma_depletion_mechanism", ...)

write_table <- function(x, name) {
  readr::write_csv(x, out(name))
  message(name, ": ", nrow(x), " rows")
}

# One column per subtype x sample. Only the covariates of the models are kept.
save_pseudobulk <- function(counts, meta, name) {
  meta <- meta |>
    transmute(
      sample_id = as.character(sample_id),
      subtype = as.character(subtype),
      n_cells = as.integer(n_cells),
      age_years = as.numeric(age_years),
      sex = as.character(sex),
      dataset_id = as.character(dataset_id),
      assay = as.character(assay),
      dataset_assay = paste(dataset_id, assay, sep = "___"),
      prop_plasma_counted = as.numeric(prop_plasma_counted)
    )
  profile <- paste(meta$subtype, meta$sample_id, sep = "___")
  stopifnot(!anyDuplicated(profile))
  counts <- as(as.matrix(counts), "CsparseMatrix")
  colnames(counts) <- profile
  se <- SummarizedExperiment(
    assays = list(counts = counts),
    colData = DataFrame(meta, row.names = profile)
  )
  saveRDS(se, out(name))
  message(name, ": ", nrow(se), " genes x ", ncol(se), " profiles")
}

# Counts of the cells drawn on the UMAPs, as a sparse 10x-style HDF5 matrix.
# All genes are kept because UCell ranks every gene within a cell.
save_cells <- function(sce, cells, stem) {
  stopifnot(!anyDuplicated(cells$cell), all(cells$cell %in% colnames(sce)))
  cells <- cells[order(match(cells$cell, colnames(sce))), ]
  counts <- assay(sce, "counts")[, match(cells$cell, colnames(sce))]
  colnames(counts) <- cells$cell
  rownames(counts) <- rownames(sce)
  file <- file.path(counts_dir, paste0(stem, "_cell_counts.h5"))
  unlink(file)
  setAutoBlockSize(1.5e9)
  writeTENxMatrix(counts, file, group = "matrix", level = 6)
  readr::write_csv(cells, file.path(counts_dir, paste0(stem, "_cell_metadata.csv.gz")))
  message(stem, ": ", nrow(cells), " cells")
}

keep_large_samples <- function(sample_id, n, min_cells = 10L) {
  total <- tapply(n, as.character(sample_id), sum)
  as.character(sample_id) %in% names(total)[total >= min_cells]
}

# ---- Lung ------------------------------------------------------------------

export_lung <- function(compartment) {
  report <- if (compartment == "plasma") "plasma_reintegrated" else compartment
  pb <- loadHDF5SummarizedExperiment(
    lung("cohort_2024_2025", "report", report, "pb_lung_cluster_sample_annotated_h5")
  )
  save_pseudobulk(
    assay(pb, "counts"), as.data.frame(colData(pb)),
    paste0("lung_", compartment, "_pseudobulk.rds")
  )

  sce <- loadHDF5SummarizedExperiment(lung(
    "cohort_2024_2025", "reintegrated", compartment,
    if (compartment == "plasma") "sce_lung_reintegrated_plasma_h5" else "sce_lung_epithelial_h5"
  ))
  umap <- reducedDim(sce, "UMAP")
  sample <- as.data.frame(colData(pb)) |>
    distinct(sample_id, age_years, sex, prop_plasma_counted)
  stopifnot(!anyDuplicated(sample$sample_id))
  cells <- tibble(
    cell = colnames(sce),
    sample_id = as.character(sce$sample_id),
    subtype = as.character(sce$subtype),
    UMAP_1 = umap[, 1],
    UMAP_2 = umap[, 2]
  ) |>
    filter(keep_large_samples(sample_id, rep(1L, n()))) |>
    inner_join(sample, by = "sample_id")
  if (compartment == "epithelial") {
    # The published maps draw a random subset of 150,000 epithelial cells.
    drawn <- names(readRDS(lung(".cache_epi_module_scores.rds"))$value$pathway[[1]])
    cells <- filter(cells, cell %in% drawn)
  }
  save_cells(sce, cells, paste0("lung_", compartment))
}

# ---- Large intestine, ages 40 to 80 ------------------------------------------

intestine_samples <- function() {
  readRDS(intestine("cohort_2024_2025", "large_intestine_samples.rds")) |>
    as.data.frame() |>
    mutate(sample_id = as.character(sample_id), sex = tolower(as.character(sex))) |>
    group_by(sample_id) |>
    arrange(dplyr::desc(n_cells)) |>
    summarise(
      assay = dplyr::first(as.character(assay)),
      sex_sample = dplyr::first(sex[!is.na(sex) & nzchar(sex)]),
      prop_plasma_counted = sum(n_plasma) / pmax(sum(n_cells), 1),
      .groups = "drop"
    )
}

export_intestine <- function(compartment) {
  samples <- intestine_samples()
  source_dir <- function(...) intestine("cohort_2024_2025", "reintegrated", compartment, ...)

  pb <- loadHDF5SummarizedExperiment(source_dir("pb_cluster_sample_h5"))
  meta <- as.data.frame(colData(pb)) |>
    mutate(column = seq_len(n()), sample_id = as.character(sample_id)) |>
    filter(keep_large_samples(sample_id, ncells), ncells >= 10) |>
    select(-any_of(c("prop_plasma_counted", "assay"))) |>
    left_join(samples, by = "sample_id") |>
    mutate(
      n_cells = ncells,
      sex = tolower(as.character(sex)),
      sex = if_else(is.na(sex) | !nzchar(sex), sex_sample, sex),
      dataset_id = make.names(dataset_id),
      assay = make.names(assay)
    ) |>
    filter(
      age_years >= 40, age_years <= 80, !is.na(sex),
      !subtype %in% "B_plasmablast", !grepl("^lowcomplexity", subtype)
    )
  save_pseudobulk(
    assay(pb, "counts")[, meta$column], meta,
    paste0("intestine_", compartment, "_pseudobulk.rds")
  )

  if (compartment == "plasma") {
    sce <- loadHDF5SummarizedExperiment(source_dir("sce_plasma_reintegrated_h5"))
    cells <- tibble(
      cell = colnames(sce),
      observation_joinid = as.character(sce$observation_joinid)
    ) |>
      inner_join(
        readRDS(source_dir("mature_subcluster_coldata.rds")) |>
          as.data.frame() |>
          transmute(
            observation_joinid = as.character(observation_joinid),
            sample_id = as.character(sample_id),
            subtype = as.character(subcluster),
            UMAP_1 = UMAP1, UMAP_2 = UMAP2,
            age_years = age_days / 365.25
          ),
        by = "observation_joinid"
      ) |>
      select(-observation_joinid) |>
      # A low-complexity cluster and a single-sample IgM cluster are not drawn.
      filter(!subtype %in% c("lowcomplexity_K3", "IgM_K7")) |>
      distinct(cell, .keep_all = TRUE)
  } else {
    sce <- loadHDF5SummarizedExperiment(source_dir("sce_large_intestine_epithelial_h5"))
    umap <- reducedDim(sce, "UMAP")
    cells <- tibble(
      cell = colnames(sce),
      sample_id = as.character(sce$sample_id),
      subtype = as.character(sce$subtype),
      UMAP_1 = umap[, 1], UMAP_2 = umap[, 2],
      age_years = as.numeric(sce$age_years)
    )
  }
  cells <- cells |>
    filter(is.finite(UMAP_1), age_years >= 40, age_years <= 80) |>
    left_join(select(samples, sample_id, sex = sex_sample, prop_plasma_counted), by = "sample_id")
  save_cells(sce, cells, paste0("intestine_", compartment))
}

# ---- Cell-cell communication -------------------------------------------------

non_immune_types <- c(
  "endocrine", "endothelial", "epithelial", "fat", "glial", "muscle",
  "myoepithelial", "neuron", "pericyte", "pneumocyte", "progenitor",
  "renal", "secretory", "stromal", "reproductive", "mesothelial", "lens",
  "sensory", "epidermal", "cartilage", "liver", "bone"
)
coarse_types <- c(
  "immune", "blood", "t", "erythrocyte", "other", "cytotoxic", "b",
  "monocytic", "dc", "t cd8", "t cd4", "Unknown"
)

# Per-sample CellChat strengths of the study samples, between the listed
# epithelial types, fibroblasts ("stromal") and the fine-grained immune types.
communication_strengths <- function(sample_ids, epithelial_types) {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  DBI::dbExecute(con, "SET memory_limit = '6GB'")
  DBI::dbExecute(con, "SET threads = 4")
  drop <- setdiff(c(non_immune_types, coarse_types), c(epithelial_types, "stromal"))
  duckdb::duckdb_register(con, "study", data.frame(sample_id = sample_ids))
  duckdb::duckdb_register(con, "dropped", data.frame(cell_type = drop))
  DBI::dbExecute(con, sprintf(
    "CREATE TEMP TABLE lr AS SELECT * FROM read_parquet('%s')
     WHERE sample_id IN (SELECT sample_id FROM study)
       AND source NOT IN (SELECT cell_type FROM dropped)
       AND target NOT IN (SELECT cell_type FROM dropped)",
    Sys.getenv("CELLNEXUS_COMMUNICATION")
  ))
  list(
    axes = DBI::dbGetQuery(con, "
      SELECT sample_id, source, target, pathway_name, max(pathway_prob) AS pathway_prob
      FROM lr GROUP BY ALL HAVING max(pathway_prob) > 0
      ORDER BY source, target, pathway_name, sample_id"),
    pairs = DBI::dbGetQuery(con, "
      SELECT DISTINCT sample_id, source, target
      FROM lr WHERE interaction_weight > 0
      ORDER BY source, target, sample_id")
  )
}

metadata_query <- function(sample_ids, select) {
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  duckdb::duckdb_register(con, "study", data.frame(sample_id = sample_ids))
  DBI::dbGetQuery(con, sprintf(
    select, sprintf("read_parquet('%s')", Sys.getenv("CELLNEXUS_METADATA"))
  ))
}

export_lung_communication <- function() {
  # Fibroblast profiles only add samples here; no fibroblast counts are needed.
  samples <- lapply(c("epithelial", "fibroblast", "plasma_reintegrated"), function(report) {
    loadHDF5SummarizedExperiment(
      lung("cohort_2024_2025", "report", report, "pb_lung_cluster_sample_annotated_h5")
    ) |>
      colData() |>
      as.data.frame() |>
      transmute(
        sample_id = as.character(sample_id), age_years, prop_plasma_counted,
        dataset_id = as.character(dataset_id), dataset_assay = as.character(dataset_assay)
      )
  }) |>
    bind_rows() |>
    distinct()
  stopifnot(!anyDuplicated(samples$sample_id))
  # Cells that are not empty droplets, dead cells or doublets.
  n_cells <- metadata_query(samples$sample_id, "
    SELECT sample_id, count(*)::INTEGER AS n_cells FROM %s
    WHERE sample_id IN (SELECT sample_id FROM study)
      AND NOT empty_droplet AND alive AND \"scDblFinder.class\" <> 'doublet'
    GROUP BY sample_id")
  samples <- samples |>
    inner_join(n_cells, by = "sample_id") |>
    filter(n_cells >= 10, is.finite(age_years), is.finite(prop_plasma_counted))
  strength <- communication_strengths(
    samples$sample_id, c("epithelial", "pneumocyte", "secretory")
  )
  write_table(
    filter(samples, sample_id %in% strength$pairs$sample_id),
    "lung_communication_samples.csv.gz"
  )
  write_table(
    filter(strength$axes, source == "plasma" | target == "plasma"),
    "lung_communication_plasma_axes.csv.gz"
  )
  write_table(strength$pairs, "lung_communication_pairs.csv.gz")
}

export_intestine_communication <- function() {
  design <- readRDS(intestine("prediction_age_decade.rds")) |>
    filter(tissue_groups == "large intestine") |>
    distinct(
      sample_id, sex,
      ethnicity = as.character(ethnicity_groups_imputed),
      assay = as.character(assay_groups___altered),
      dataset_id = as.character(dataset_id___altered)
    ) |>
    mutate(sample_id = as.character(sample_id))
  age <- metadata_query(design$sample_id, "
    SELECT DISTINCT sample_id, age_days FROM %s
    WHERE sample_id IN (SELECT sample_id FROM study)")
  stopifnot(!anyDuplicated(design$sample_id), !anyDuplicated(age$sample_id))
  samples <- design |>
    inner_join(age, by = "sample_id") |>
    filter(age_days > 365) |>
    mutate(age_years = age_days / 365, age_days = NULL)
  strength <- communication_strengths(
    samples$sample_id, c("epithelial", "secretory", "progenitor")
  )
  write_table(samples, "intestine_communication_samples.csv.gz")
  # Every axis is kept: the false discovery rate is computed across all of them.
  write_table(strength$axes, "intestine_communication_axes.csv.gz")
}

# The enrichment behind the published figures. GSEA p-values are Monte Carlo
# estimates and the published run was not seeded, so a new run can move a pathway
# across FDR 0.05. This small table is versioned with the code, not deposited.
export_published_enrichment <- function() {
  report <- list(
    lung_plasma_age = lung("cohort_2024_2025/report/plasma_reintegrated/mp_gsea_all_age50.rds"),
    lung_epithelial_age = lung("cohort_2024_2025/report/epithelial/gsea_all_databases_age50.rds"),
    intestine_plasma_sex = intestine("cohort_2024_2025/report/plasma/mp_gsea_all.rds"),
    intestine_epithelial_sex = intestine("cohort_2024_2025/report/epithelial/gsea_all_databases.rds"),
    intestine_epithelial_plasma = intestine("cohort_2024_2025/report/epithelial/gsea_plasma_term.rds")
  )
  databases <- list(
    lung_plasma_age = c("Hallmark", "GO_BP"),
    intestine_plasma_sex = c("Hallmark", "GO_BP", "Immune")
  )
  table <- purrr::imap_dfr(report, function(path, analysis) {
    keep <- if (is.null(databases[[analysis]])) "Hallmark" else databases[[analysis]]
    purrr::imap_dfr(readRDS(path)[keep], function(subtypes, database) {
      purrr::imap_dfr(subtypes, function(result, subtype) {
        result$test[[1]] |>
          filter(!is.na(ID)) |>
          transmute(
            analysis = analysis, database = database, subtype = subtype,
            pathway_id = ID, NES, p.adjust
          )
      })
    })
  })
  dir <- file.path("vignettes", "data", "intermediate", "plasma_niche")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(table, file.path(dir, "published_enrichment.csv.gz"))
  message("published_enrichment.csv.gz: ", nrow(table), " rows")
}

export_checksums <- function() {
  files <- setdiff(list.files(out_dir), "MANIFEST.csv")
  manifest <- tibble(
    file = files,
    bytes = file.size(out(files)),
    md5 = unname(tools::md5sum(out(files)))
  )
  readr::write_csv(manifest, out("MANIFEST.csv"))
  print(mutate(manifest, megabytes = round(bytes / 1e6, 2)), n = Inf)
}

parts <- list(
  lung_plasma = function() export_lung("plasma"),
  lung_epithelial = function() export_lung("epithelial"),
  intestine_plasma = function() export_intestine("plasma"),
  intestine_epithelial = function() export_intestine("epithelial"),
  lung_communication = export_lung_communication,
  intestine_communication = export_intestine_communication,
  published_enrichment = export_published_enrichment,
  checksums = export_checksums
)
wanted <- commandArgs(trailingOnly = TRUE)
if (!length(wanted) || !all(wanted %in% names(parts))) {
  stop("Choose from: ", paste(names(parts), collapse = " "))
}
for (part in wanted) parts[[part]]()
