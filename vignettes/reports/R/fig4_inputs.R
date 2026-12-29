# Figure 4 gene-distance inputs.
# Uploaded inputs are fitted sccomp and brms models. Derived tables are cached
# locally and rebuilt when the cache is absent.

path_brms_model_root <- function() {
  env <- Sys.getenv("BRMS_MODEL_ROOT", unset = Sys.getenv("NEW_CELL_TYPE_ROOT", unset = ""))
  if (nzchar(env) && dir.exists(env)) {
    return(normalizePath(env, winslash = "/", mustWork = TRUE))
  }
  NULL
}

path_fig4_cache <- function(...) {
  file.path(path_intermediate("fig4_major_revision"), ...)
}

read_cached_or_rebuild <- function(cache_path, rebuild_fun, description) {
  if (file.exists(cache_path)) {
    message("Loading cached ", description)
    return(readRDS(cache_path))
  }
  message("Cache missing for ", description, "; rebuilding from fitted models.")
  value <- rebuild_fun()
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(value, cache_path)
  value
}

load_gene_hypothesis_table <- function() {
  cache_path <- path_fig4_cache("new_gene_hyp_df.rds")
  public_cache <- path_intermediate("fig4", "new_gene_hyp_df.rds")
  if (file.exists(cache_path)) return(readRDS(cache_path))
  if (file.exists(public_cache)) return(readRDS(public_cache))
  root <- path_brms_model_root()
  if (is.null(root)) {
    stop(
      "Missing gene-hypothesis table. Set BRMS_MODEL_ROOT to the fitted brms ",
      "gene-model directory, or place a local cache at ", cache_path, ".",
      call. = FALSE
    )
  }
  if (!requireNamespace("targets", quietly = TRUE)) {
    stop("Package targets is required to rebuild gene hypotheses from brms fits.", call. = FALSE)
  }
  cell_types <- c(
    "plasma", "nk", "cd4 naive", "cd8 naive", "cd4 th1/th17 em", "cd4 th17 em",
    "mait", "tgd", "cd4 fh em", "cd4 th2 em", "cd8 tem", "cd4 tcm", "b memory",
    "b naive", "macrophage", "cd8 tcm", "treg", "monocytic", "cd4 th1 em",
    "cd16 mono", "cd14 mono", "cdc", "pdc", "granulocyte", "mast", "ilc", "nkt"
  )
  rows <- lapply(cell_types, function(ct) {
    store <- file.path(root, paste0("V1_", make.names(ct)), "_targets")
    if (!dir.exists(store)) return(NULL)
    meta <- tryCatch(targets::tar_meta(store = store), error = function(e) NULL)
    if (is.null(meta)) return(NULL)
    target_name <- meta |>
      dplyr::filter(grepl("hypothesis", name), type == "pattern" | is.na(error)) |>
      dplyr::pull(name) |>
      unique()
    target_name <- target_name[grepl("age", target_name)][1]
    if (is.na(target_name) || !nzchar(target_name)) return(NULL)
    value <- tryCatch(targets::tar_read_raw(target_name, store = store), error = function(e) NULL)
    if (is.null(value)) return(NULL)
    value |>
      dplyr::mutate(cell_type = ct)
  })
  hyp <- dplyr::bind_rows(rows)
  if (!nrow(hyp)) {
    stop("Could not extract gene hypotheses from the brms model store.", call. = FALSE)
  }
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(hyp, cache_path)
  hyp
}

pred_to_age_distance <- function(pred,
                                 scale = TRUE,
                                 center = TRUE,
                                 normalise_by_n_feature = TRUE,
                                 trans_fx = identity,
                                 .abundance) {
  se <- pred |>
    tidybulk::as_SummarizedExperiment(
      .sample = sample_id,
      .transcript = L3,
      .abundance = !!rlang::enquo(.abundance)
    ) |>
    dplyr::mutate(age_decade_continuous = as.integer(as.character(age_decade)))

  # assay() is features x samples. Transpose so each decade is a row before
  # the optional scale; log1p is element-wise.
  se_matrix <- se |> SummarizedExperiment::assay() |> t() |> trans_fx() |> as.matrix()
  se_matrix[is.na(se_matrix)] <- 0
  if (scale || center) se_matrix <- scale(se_matrix, center = center, scale = scale)

  dist_matrix <- as.matrix(stats::dist(se_matrix, method = "euclidean"))
  if (normalise_by_n_feature) dist_matrix <- dist_matrix / sqrt(ncol(se_matrix))

  se_sample <- se |> tidybulk::pivot_sample() |> dplyr::arrange(age_decade_continuous)
  samps <- se_sample$sample_id
  step_dists <- mapply(
    function(a, b) dist_matrix[b, a],
    utils::head(samps, -1),
    utils::tail(samps, -1)
  ) |> unname()

  se_sample |>
    dplyr::mutate(
      step_dist = c(0, step_dists),
      cum_dist = c(0, cumsum(step_dists)),
      min_age_decade = min(se$age_decade_continuous),
      max_age_decade = max(se$age_decade_continuous)
    ) |>
    dplyr::filter(step_dist != 0 & cum_dist != 0) |>
    dplyr::select(age_decade_continuous, step_dist, cum_dist, min_age_decade, max_age_decade)
}

distance_by_draw <- function(pred_draws, group_vars, ...) {
  pred_draws |>
    tidyr::nest(data = -tidyselect::all_of(group_vars)) |>
    dplyr::mutate(distance_df = purrr::map(data, pred_to_age_distance, ...)) |>
    dplyr::select(tidyselect::all_of(group_vars), distance_df) |>
    tidyr::unnest(distance_df) |>
    tibble::as_tibble() |>
    dplyr::select(
      tidyselect::all_of(group_vars),
      age_decade_continuous, step_dist, cum_dist, min_age_decade, max_age_decade
    )
}

as_gene_profile <- function(pred, decades) {
  pred |>
    dplyr::mutate(
      sample_id = paste0("my_sample_", age_decade),
      L3 = paste0(cell_type, "_", .feature),
      age_decade = factor(age_decade, levels = as.character(decades))
    )
}

filter_gene_tissues <- function(pred) {
  keep <- pred |>
    dplyr::distinct(tissue_groups, age_decade) |>
    dplyr::count(tissue_groups) |>
    dplyr::filter(n > 2, !stringr::str_detect(tissue_groups, "trachea|sensory|endocrine")) |>
    dplyr::pull(tissue_groups)
  dplyr::filter(pred, tissue_groups %in% keep)
}

gene_prediction_dir <- function() {
  env <- Sys.getenv("NEW_PRED_DIR", unset = "")
  if (nzchar(env)) return(env)
  path_fig4_cache("gene_predictions")
}

ensure_gene_predictions <- function(gene_hyp_df) {
  out_dir <- gene_prediction_dir()
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  needed <- c(
    fixed = file.path(out_dir, "pred_fixed_healthy_meta.rds"),
    total = file.path(out_dir, "pred_total_healthy_meta.rds"),
    stomach = file.path(out_dir, "pred_total_stomach.rds")
  )
  fallback <- c(
    fixed = path_intermediate("fig4", "pred_fixed_healthy_meta.rds"),
    total = path_intermediate("fig4", "pred_total_healthy_meta.rds"),
    stomach = path_intermediate("fig4", "pred_total_stomach.rds")
  )
  for (nm in names(needed)) {
    if (!file.exists(needed[[nm]]) && file.exists(fallback[[nm]])) {
      file.copy(fallback[[nm]], needed[[nm]], overwrite = FALSE)
    }
  }
  if (all(file.exists(needed))) return(needed)

  root <- path_brms_model_root()
  if (is.null(root)) {
    missing <- needed[!file.exists(needed)]
    stop(
      "Missing brms gene predictions:\n",
      paste(missing, collapse = "\n"),
      "\nSet BRMS_MODEL_ROOT to rebuild them from the fitted gene models.",
      call. = FALSE
    )
  }
  rebuild_gene_predictions_from_brms(gene_hyp_df, root, out_dir)
  if (!all(file.exists(needed[c("fixed", "total")]))) {
    stop("Failed to rebuild brms gene predictions.", call. = FALSE)
  }
  needed
}

get_brms_fit_object <- function(cell_type, gene_id, base_path) {
  ct_dirs <- basename(list.dirs(base_path, recursive = FALSE))
  ct_dirs <- ct_dirs[grepl("^V[0-9]_", ct_dirs)]
  ct_name <- sub("^V[0-9]_", "", ct_dirs)
  hit <- ct_dirs[ct_name == make.names(cell_type)]
  if (!length(hit)) stop("Cell type not found in brms store: ", cell_type, call. = FALSE)
  version_no <- max(as.integer(sub("^V([0-9]+)_.*", "\\1", hit)))
  targets_path <- file.path(base_path, paste0("V", version_no, "_", make.names(cell_type)), "_targets")
  mapping_table <- readr::read_delim(
    file.path(targets_path, "meta", "meta"),
    delim = "|",
    show_col_types = FALSE
  ) |>
    dplyr::filter(stringr::str_starts(name, "estimates_chunk"), type == "branch", is.na(error)) |>
    dplyr::mutate(gene = stringr::str_extract(warnings, "(?<=Gene:___)ENSG\\d+(?=___)"))
  target_name <- mapping_table$name[mapping_table$gene == gene_id]
  if (length(target_name) != 1L) {
    stop("Expected one brms fit for ", cell_type, " / ", gene_id, call. = FALSE)
  }
  qs2::qs_read(file.path(targets_path, "objects", target_name))
}

rebuild_gene_predictions_from_brms <- function(gene_hyp_df, root, out_dir) {
  if (!requireNamespace("brms", quietly = TRUE) || !requireNamespace("qs2", quietly = TRUE)) {
    stop("Packages brms and qs2 are required to rebuild gene predictions.", call. = FALSE)
  }
  prediction_grid <- function(data) dplyr::filter(data, disease_groups_altered == "Normal")
  n_workers <- as.integer(Sys.getenv("FIG4_PRED_WORKERS", unset = "4"))
  pred_seed <- as.integer(Sys.getenv("FIG4_PRED_SEED", unset = "42"))

  short_list_fixed <- gene_hyp_df |>
    dplyr::filter(component == "fixed") |>
    dplyr::group_by(cell_type, .feature) |>
    dplyr::summarise(n = dplyr::n(), max_abs_est = max(abs_est, na.rm = TRUE), .groups = "drop") |>
    dplyr::group_by(cell_type) |>
    dplyr::arrange(dplyr::desc(n), dplyr::desc(max_abs_est), .by_group = TRUE) |>
    dplyr::slice_head(n = 10) |>
    dplyr::ungroup()

  future::plan(future::multisession, workers = n_workers)
  set.seed(pred_seed)
  pred_fixed <- short_list_fixed |>
    furrr::future_pmap_dfr(function(cell_type, .feature, ...) {
      get_brms_fit_object(cell_type, .feature, root) |>
        dplyr::mutate(pred_df = purrr::map(brms_fit, function(fit) {
          newdf <- fit$data |>
            prediction_grid() |>
            dplyr::distinct(age_decade, sex, ethnicity_groups) |>
            dplyr::arrange(age_decade) |>
            dplyr::mutate(
              disease_groups_altered = "Normal",
              tissue_groups = NA,
              assay_groups_altered = NA,
              dataset_id_altered = NA,
              offset = 0
            )
          pred <- stats::predict(
            fit,
            newdata = newdf,
            summary = FALSE,
            re_formula = ~ age_decade * sex + ethnicity_groups,
            allow_new_levels = TRUE
          )
          SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = pred),
            colData = newdf
          ) |>
            tibble::as_tibble() |>
            dplyr::rename(draws = .feature) |>
            dplyr::group_by(age_decade, draws) |>
            dplyr::reframe(count_avg = mean(counts, na.rm = TRUE))
        })) |>
        dplyr::select(-brms_fit)
    }, .progress = TRUE, .options = furrr::furrr_options(seed = TRUE))
  saveRDS(pred_fixed, file.path(out_dir, "pred_fixed_healthy_meta.rds"))

  short_list_total <- gene_hyp_df |>
    dplyr::filter(component == "total") |>
    dplyr::group_by(tissue, cell_type, .feature) |>
    dplyr::summarise(n = dplyr::n(), max_abs_est = max(abs_est, na.rm = TRUE), .groups = "drop") |>
    dplyr::group_by(tissue, cell_type) |>
    dplyr::arrange(dplyr::desc(n), dplyr::desc(max_abs_est), .by_group = TRUE) |>
    dplyr::slice_head(n = 10) |>
    dplyr::ungroup()
  set.seed(pred_seed)
  pred_total <- short_list_total |>
    furrr::future_pmap_dfr(function(tissue, cell_type, .feature, ...) {
      get_brms_fit_object(cell_type, .feature, root) |>
        dplyr::mutate(pred_df = purrr::map(brms_fit, function(fit) {
          newdf <- fit$data |>
            prediction_grid() |>
            dplyr::distinct(age_decade, tissue_groups, sex, ethnicity_groups) |>
            dplyr::arrange(age_decade) |>
            dplyr::mutate(
              disease_groups_altered = "Normal",
              assay_groups_altered = NA,
              dataset_id_altered = NA,
              offset = 0
            )
          pred <- stats::predict(
            fit,
            newdata = newdf,
            summary = FALSE,
            re_formula = ~ age_decade * sex + ethnicity_groups +
              (age_decade * sex + ethnicity_groups | tissue_groups),
            allow_new_levels = FALSE
          )
          SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = pred),
            colData = newdf
          ) |>
            tibble::as_tibble() |>
            dplyr::rename(draws = .feature) |>
            dplyr::group_by(age_decade, tissue_groups, draws) |>
            dplyr::reframe(count_avg = mean(counts, na.rm = TRUE))
        })) |>
        dplyr::select(-brms_fit)
    }, .progress = TRUE, .options = furrr::furrr_options(seed = TRUE))
  saveRDS(pred_total, file.path(out_dir, "pred_total_healthy_meta.rds"))
  invisible(out_dir)
}

stomach_healthy_decades <- function() {
  read_cached_or_rebuild(
    path_fig4_cache("stomach_healthy_decades.rds"),
    function() {
      source(path_edit_covariates())
      get_publication_metadata() |>
        dplyr::filter(
          tissue %in% c("stomach", "body of stomach", "cardia of stomach"),
          empty_droplet == FALSE, alive == TRUE, scDblFinder.class != "doublet"
        ) |>
        edit_covariates() |>
        dplyr::filter(disease_groups == "Normal") |>
        dplyr::distinct(age_decade) |>
        dplyr::collect() |>
        dplyr::arrange(age_decade)
    },
    "stomach healthy decades"
  )
}

load_gene_distance_draws <- function(level = c("body", "tissue")) {
  level <- match.arg(level)
  cache_name <- if (level == "body") {
    "distance_draws_gene_body_log1p.rds"
  } else {
    "distance_draws_gene_tissue_log1p.rds"
  }
  cache_path <- path_fig4_cache(cache_name)
  if (file.exists(cache_path)) return(readRDS(cache_path))

  gene_hyp_df <- load_gene_hypothesis_table()
  pred_files <- ensure_gene_predictions(gene_hyp_df)
  if (level == "body") {
    short_list_fixed <- gene_hyp_df |>
      dplyr::filter(component == "fixed") |>
      dplyr::group_by(cell_type, .feature) |>
      dplyr::summarise(n = dplyr::n(), max_abs_est = max(abs_est, na.rm = TRUE), .groups = "drop") |>
      dplyr::group_by(cell_type) |>
      dplyr::arrange(dplyr::desc(n), dplyr::desc(max_abs_est), .by_group = TRUE) |>
      dplyr::slice_head(n = 10) |>
      dplyr::ungroup()
    pred_fixed <- readRDS(pred_files[["fixed"]])
    stopifnot(all(pred_fixed$.feature == short_list_fixed$.feature))
    draws <- pred_fixed |>
      dplyr::mutate(cell_type = short_list_fixed$cell_type) |>
      tidyr::unnest(pred_df) |>
      as_gene_profile(decades = 1:10) |>
      distance_by_draw(group_vars = "draws", trans_fx = log1p, .abundance = count_avg)
  } else {
    short_list_total <- gene_hyp_df |>
      dplyr::filter(component == "total") |>
      dplyr::group_by(tissue, cell_type, .feature) |>
      dplyr::summarise(n = dplyr::n(), max_abs_est = max(abs_est, na.rm = TRUE), .groups = "drop") |>
      dplyr::group_by(tissue, cell_type) |>
      dplyr::arrange(dplyr::desc(n), dplyr::desc(max_abs_est), .by_group = TRUE) |>
      dplyr::slice_head(n = 10) |>
      dplyr::ungroup()
    pred_total <- readRDS(pred_files[["total"]])
    stopifnot(all(pred_total$.feature == short_list_total$.feature))
    stomach_path <- pred_files[["stomach"]]
    pred_total_stomach <- if (file.exists(stomach_path)) {
      readRDS(stomach_path) |>
        dplyr::select(.feature, pred_df, cell_type) |>
        tidyr::unnest(pred_df) |>
        dplyr::semi_join(stomach_healthy_decades(), by = "age_decade")
    } else {
      NULL
    }
    tissue_draws <- pred_total |>
      dplyr::mutate(cell_type = short_list_total$cell_type) |>
      dplyr::select(-tidyselect::any_of("tar_group")) |>
      tidyr::unnest(pred_df) |>
      dplyr::mutate(age_decade = as.character(age_decade))
    if (!is.null(pred_total_stomach)) {
      tissue_draws <- dplyr::bind_rows(tissue_draws, pred_total_stomach)
    }
    draws <- tissue_draws |>
      dplyr::filter(age_decade %in% as.character(1:9)) |>
      dplyr::group_by(tissue_groups, cell_type, .feature, age_decade, draws) |>
      dplyr::summarise(count_avg = mean(count_avg, na.rm = TRUE), .groups = "drop") |>
      as_gene_profile(decades = 1:9) |>
      filter_gene_tissues() |>
      distance_by_draw(
        group_vars = c("tissue_groups", "draws"),
        trans_fx = log1p,
        .abundance = count_avg
      )
  }
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(draws, cache_path)
  draws
}
