# Analysis helpers shared by the two plasma niche figure reports:
#   reports/plasma_niche_lung_age.qmd
#   reports/plasma_niche_intestine_sex.qmd
#
# Model, for each cell subtype, on pseudobulk profiles (one per sample):
#   expression ~ asin(sqrt(plasma proportion)) + <age or sex> + log cell count
#                + dataset-by-assay
# followed by gene-set enrichment on the signed z score of one coefficient, and
# UCell pathway scores with the other model terms removed.
#
# Source R/paths.R first. Inputs are described in manifests/plasma_niche_inputs.csv.

plasma_term <- "prop_plasma_arcsin_sqrt"

# ---- Inputs ------------------------------------------------------------------

plasma_niche_root <- function() {
  Sys.getenv(
    "PLASMA_NICHE_DATA",
    unset = file.path(publication_data_root(), "zenodo_release", "plasma_niche")
  )
}

path_plasma_niche <- function(file) {
  path <- file.path(plasma_niche_root(), file)
  require_publication_file(
    path, "plasma niche deposit (see vignettes/manifests/plasma_niche_inputs.csv)",
    env_override = "PLASMA_NICHE_DATA"
  )
  path
}

# Covariates shared by the pseudobulk profiles and the single cells.
add_covariates <- function(data) {
  data |>
    dplyr::mutate(
      prop_plasma_arcsin_sqrt = asin(sqrt(.data$prop_plasma_counted)),
      sex = factor(.data$sex, levels = c("female", "male")),
      age_50 = as.numeric(.data$age_years >= 50),
      age_window = cut(
        .data$age_years, c(-Inf, 20, 50, Inf), right = FALSE,
        labels = c("child", "adult_20_49", "adult_50plus")
      ) |> stats::relevel("adult_20_49")
    )
}

# SummarizedExperiment of raw counts, one column per subtype and sample.
read_profiles <- function(file) {
  pb <- readRDS(path_plasma_niche(file))
  meta <- as.data.frame(SummarizedExperiment::colData(pb)) |>
    add_covariates() |>
    dplyr::mutate(
      log_cell_count = as.numeric(scale(log1p(.data$n_cells))),
      dataset_assay = factor(.data$dataset_assay),
      plasma_group = split_low_high(.data[[plasma_term]])
    )
  SummarizedExperiment::colData(pb) <- S4Vectors::DataFrame(meta)
  pb
}

# Low is below the median. With a median of zero, low is "no plasma counted".
split_low_high <- function(x) {
  cut <- stats::median(x)
  factor(ifelse(if (cut == 0) x <= cut else x < cut, "low", "high"), c("low", "high"))
}

# Cells drawn on the UMAPs: coordinates, donor covariates and one UCell score column
# per pathway shown. The other model covariates are those of the pseudobulk profile.
read_cells <- function(file, profiles) {
  readRDS(path_plasma_niche(file)) |>
    add_covariates() |>
    dplyr::left_join(
      as.data.frame(SummarizedExperiment::colData(profiles)) |>
        dplyr::select("sample_id", "subtype", "log_cell_count", "dataset_assay"),
      by = c("sample_id", "subtype")
    )
}

# ---- Differential expression ---------------------------------------------------

# edgeR robust likelihood-ratio test per subtype. Returns, for
# each subtype, one table per tested coefficient and the edgeR fit.
fit_subtypes <- function(profiles, term, contrasts, min_profiles, dispersion) {
  n <- sort(table(profiles$subtype), decreasing = TRUE)
  subtypes <- names(n)[n >= min_profiles]
  purrr::map(rlang::set_names(subtypes), function(subtype) {
    pb <- profiles[, profiles$subtype == subtype]
    pb$dataset_assay <- droplevels(pb$dataset_assay)
    pb <- tidybulk::keep_abundant(
      pb,
      factor_of_interest = !!rlang::sym(term),
      minimum_proportion = 0.7, minimum_count_per_million = 10
    )
    formula <- stats::reformulate(c(
      plasma_term, term, "log_cell_count",
      if (nlevels(pb$dataset_assay) > 1) "dataset_assay"
    ))
    design <- stats::model.matrix(formula, as.data.frame(SummarizedExperiment::colData(pb)))
    stopifnot("The model is not full rank" = qr(design)$rank == ncol(design))
    message(subtype, ": ", ncol(pb), " profiles, ", nrow(pb), " genes")
    results <- purrr::map(rlang::set_names(contrasts), function(contrast) {
      tidybulk::test_differential_expression(
        pb, formula,
        contrasts = contrast,
        method = "edger_robust_likelihood_ratio",
        scaling_method = "TMMwsp",
        dispersion_trend = dispersion
      )
    })
    list(
      tables = purrr::imap(results, function(result, contrast) {
        rows <- as.data.frame(SummarizedExperiment::rowData(result))
        tibble::tibble(
          ensembl = rownames(result),
          logFC = rows[[paste0("logFC___", contrast)]],
          PValue = rows[[paste0("PValue___", contrast)]],
          FDR = rows[[paste0("FDR___", contrast)]]
        )
      }),
      fit = S4Vectors::metadata(results[[1]])$tidybulk$edger_robust_likelihood_ratio_fit
    )
  })
}

# ---- Gene-set enrichment ---------------------------------------------------------

map_genes <- function(keys, from, to) {
  unname(suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = keys, keytype = from, column = to, multiVals = "first"
  )))
}

read_gene_sets <- function(databases = c("Hallmark", "GO_BP", "Immune")) {
  source <- list(
    Hallmark = list(collection = "H"),
    GO_BP = list(collection = "C5", subcollection = "GO:BP"),
    Immune = list(collection = "C7")
  )
  purrr::map(source[databases], function(args) {
    do.call(msigdbr::msigdbr, c(list(species = "Homo sapiens"), args)) |>
      dplyr::distinct(.data$gs_name, .data$ncbi_gene)
  })
}

# Signed z score of one coefficient, one value per Entrez gene.
rank_genes <- function(table) {
  ranked <- table |>
    dplyr::mutate(
      z = sign(.data$logFC) * stats::qnorm(pmax(.data$PValue, 1e-300) / 2, lower.tail = FALSE),
      entrez = map_genes(.data$ensembl, "ENSEMBL", "ENTREZID")
    ) |>
    dplyr::filter(!is.na(.data$entrez), is.finite(.data$z)) |>
    dplyr::slice_max(abs(.data$z), n = 1, with_ties = FALSE, by = "entrez") |>
    dplyr::arrange(.data$entrez)
  sort(rlang::set_names(ranked$z, ranked$entrez), decreasing = TRUE)
}

# Weighted GSEA. Returns results[[database]][[subtype]], each a gseaResult. The
# p-values are Monte Carlo estimates and GSEA() ignores its own `seed` argument
# in clusterProfiler 4.20, so the generator is seeded before every test.
run_gsea <- function(models, contrast, gene_sets, workers = 1L, seed = 1L) {
  ranks <- purrr::map(models, function(model) rank_genes(model$tables[[contrast]]))
  jobs <- tidyr::expand_grid(database = names(gene_sets), subtype = names(ranks))
  fits <- BiocParallel::bpmapply(
    function(database, subtype) {
      set.seed(seed)
      clusterProfiler::GSEA(
        ranks[[subtype]],
        TERM2GENE = gene_sets[[database]],
        exponent = 1, minGSSize = 10, maxGSSize = 500,
        pvalueCutoff = 1, pAdjustMethod = "BH", verbose = FALSE
      )
    },
    jobs$database, jobs$subtype,
    SIMPLIFY = FALSE, USE.NAMES = FALSE,
    BPPARAM = BiocParallel::MulticoreParam(workers)
  )
  purrr::map(rlang::set_names(names(gene_sets)), function(database) {
    here <- jobs$database == database
    rlang::set_names(fits[here], jobs$subtype[here])
  })
}

gsea_table <- function(gsea) {
  purrr::imap_dfr(gsea, function(subtypes, database) {
    purrr::imap_dfr(subtypes, function(fit, subtype) {
      as.data.frame(fit) |>
        dplyr::filter(!is.na(.data$ID)) |>
        dplyr::transmute(
          database = database, subtype = subtype, pathway_id = .data$ID,
          .data$NES, .data$p.adjust
        ) |>
        tibble::as_tibble()
    })
  })
}

# NES and false discovery rate used in a figure. "published" takes the enrichment
# behind the published figure from the repository; "recomputed" takes `gsea`.
enrichment_calls <- function(gsea, analysis, source = c("published", "recomputed")) {
  source <- match.arg(source)
  if (source == "recomputed") return(gsea_table(gsea))
  readr::read_csv(
    path_intermediate("plasma_niche", "published_enrichment.csv.gz"), show_col_types = FALSE
  ) |>
    dplyr::filter(.data$analysis == .env$analysis) |>
    dplyr::select(-"analysis")
}

# Agreement of the calls in use with the enrichment computed in this session.
compare_enrichment <- function(calls, gsea) {
  dplyr::inner_join(
    calls, gsea_table(gsea),
    by = c("database", "subtype", "pathway_id"), suffix = c("", "_recomputed")
  ) |>
    dplyr::summarise(
      pathways = dplyr::n(),
      NES_correlation = stats::cor(.data$NES, .data$NES_recomputed),
      significant = sum(.data$p.adjust < 0.05),
      significant_recomputed = sum(.data$p.adjust_recomputed < 0.05),
      significant_in_both = sum(.data$p.adjust < 0.05 & .data$p.adjust_recomputed < 0.05),
      .by = c("database", "subtype")
    )
}

# ---- UCell pathway scores -----------------------------------------------------------

# Genes of a set that were tested in the subtype, as Ensembl identifiers.
pathway_genes <- function(gsea, database, subtype, pathway_id) {
  fit <- gsea[[database]][[subtype]]
  entrez <- intersect(as.character(fit@geneSets[[pathway_id]]), names(fit@geneList))
  genes <- unique(map_genes(entrez, "ENTREZID", "ENSEMBL"))
  genes[!is.na(genes)]
}

ucell_scores <- function(expression, sets) {
  sets <- purrr::map(sets, intersect, y = rownames(expression))
  scores <- UCell::ScoreSignatures_UCell(
    expression, features = sets, name = "",
    maxRank = min(1500L, nrow(expression) - 1L),
    BPPARAM = BiocParallel::SerialParam()
  )
  colnames(scores) <- names(sets)
  scores
}

# Remove every model term except `keep` from the rows of `y`.
remove_other_terms <- function(y, data, term, keep) {
  design <- stats::model.matrix(stats::reformulate(keep), data)
  other <- setdiff(c(term, plasma_term, "log_cell_count"), keep)
  covariates <- stats::model.matrix(stats::reformulate(other), data)[, -1, drop = FALSE]
  batch <- droplevels(factor(data$dataset_assay))
  limma::removeBatchEffect(
    y,
    batch = if (nlevels(batch) > 1) batch,
    covariates = covariates, design = design
  )
}

# Log counts per million of each subtype with the other terms removed: once
# keeping age or sex (`group`), once keeping plasma (`plasma`).
adjust_profiles <- function(profiles, term) {
  purrr::map(rlang::set_names(unique(profiles$subtype)), function(subtype) {
    pb <- profiles[, profiles$subtype == subtype]
    data <- as.data.frame(SummarizedExperiment::colData(pb))
    lcpm <- edgeR::cpm(as.matrix(SummarizedExperiment::assay(pb, "counts")), log = TRUE)
    list(
      group = remove_other_terms(lcpm, data, term, term),
      plasma = remove_other_terms(lcpm, data, term, plasma_term)
    )
  })
}

# `pathways`: database, subtype, pathway_id. One row per profile and pathway.
score_profiles <- function(profiles, adjusted, gsea, pathways) {
  meta <- as.data.frame(SummarizedExperiment::colData(profiles)) |>
    tibble::rownames_to_column("profile")
  purrr::pmap_dfr(
    dplyr::distinct(pathways, .data$database, .data$subtype, .data$pathway_id),
    function(database, subtype, pathway_id) {
      sets <- list(score = pathway_genes(gsea, database, subtype, pathway_id))
      expression <- adjusted[[subtype]]
      tibble::tibble(
        profile = colnames(expression$group),
        pathway_id = pathway_id,
        score_group = ucell_scores(expression$group, sets)[, 1],
        score_plasma = ucell_scores(expression$plasma, sets)[, 1]
      )
    }
  ) |>
    dplyr::left_join(meta, by = "profile")
}

# Genes behind the cell score of each pathway: the union of the genes tested in the
# subtypes shown.
module_gene_sets <- function(gsea, shown) {
  sets <- dplyr::summarise(
    shown,
    genes = list(unique(unlist(purrr::map(.data$subtype, function(s) {
      pathway_genes(gsea, .data$database[[1]], s, .data$pathway_id[[1]])
    })))),
    .by = c("database", "pathway_id")
  )
  rlang::set_names(sets$genes, sets$pathway_id)
}

# UCell scores of single cells, in blocks so that the counts stay on disk.
score_cells <- function(counts, sets, workers = 1L, block_size = 4000L) {
  index <- seq_len(ncol(counts))
  blocks <- parallel::mclapply(
    split(index, ceiling(index / block_size)),
    function(j) ucell_scores(methods::as(counts[, j], "dgCMatrix"), sets),
    mc.cores = workers, mc.preschedule = FALSE
  )
  failed <- purrr::keep(blocks, inherits, "try-error")
  if (length(failed)) stop("Cell scoring failed: ", failed[[1]])
  do.call(rbind, blocks)
}

# Per-cell scores with the other model terms removed within each subtype. Cells
# whose profile was too small to be modelled get NA and are drawn in grey.
adjust_cell_scores <- function(score, meta, subtypes, term, keep) {
  out <- rep(NA_real_, length(score))
  for (subtype in subtypes) {
    i <- which(meta$subtype == subtype & !is.na(meta$dataset_assay))
    out[i] <- remove_other_terms(matrix(score[i], 1), meta[i, ], term, keep)
  }
  out
}

# ---- Cell-cell communication ------------------------------------------------------------

# Fit `fit_axis` to every communication axis (sender, receiver, pathway) that
# satisfies `testable`. Strengths are log10 CellChat pathway probabilities.
fit_communication <- function(strength, samples, testable, fit_axis) {
  strength |>
    dplyr::inner_join(samples, by = "sample_id") |>
    dplyr::mutate(log_strength = log10(.data$pathway_prob)) |>
    tidyr::nest(.by = c("source", "target", "pathway_name")) |>
    dplyr::filter(purrr::map_lgl(.data$data, testable)) |>
    dplyr::mutate(result = purrr::map(.data$data, fit_axis), data = NULL) |>
    tidyr::unnest("result") |>
    dplyr::filter(is.finite(.data$estimate), is.finite(.data$p_value))
}
