# Design A BootstrapCell clock for Figure 4E/F and Supplementary Figures S18-S20.
# Reads frozen BootstrapCell assays. Derived tables are cached locally.

CLOCK_LINEAGES <- c("CD4T", "CD8T", "MONO", "NK", "B")
CLOCK_TRAIN_STUDIES <- c("OneK1K", "HC_9dbab10c")
CLOCK_N_REPEATS <- 50L
CLOCK_N_FOLDS <- 5L
CLOCK_AGE_MIN <- 20
CLOCK_AGE_MAX <- 90
CLOCK_BIN_WIDTH <- 5
CLOCK_MIN_CELLS <- 20L
CLOCK_GENE_DETECT_MIN <- 0.05
CLOCK_TIE_TOL <- 1e-10
CLOCK_LAMBDA <- exp(seq(log(1e4), log(1e-4), length.out = 60))
CLOCK_PRED_RANGE <- c(0, 100)
CLOCK_PANEL_F_MIN_TISSUES <- 6L
CLOCK_A0 <- 50
CLOCK_SEED_TXT <- "fig4-tissue-extension-repeated-20261005-v1"
CLOCK_SPLIT_SEED_TXT <- "fig4-fixed-study-splits-20261004-v1"
CLOCK_SPLIT_LABEL <- "A_preserve_large_external"
CLOCK_TISSUE_ORDER <- c(
  "blood", "bone marrow", "spleen", "lymphatic system", "respiratory system", "trachea",
  "nasal, oral, and pharyngeal regions", "oesophagus", "stomach", "small intestine",
  "large intestine", "digestive system (general)", "liver", "gallbladder", "pancreas",
  "renal system", "prostate", "female reproductive system", "breast", "adipose tissue",
  "integumentary system (skin)", "cardiovascular system", "endocrine system",
  "sensory-related structures", "cerebral lobes and cortical areas",
  "brainstem and cerebellar structures"
)

clock_cache_dir <- function(...) path_fig4_cache("clock", ...)

clock_age_bin <- function(age_years) CLOCK_BIN_WIDTH * floor(age_years / CLOCK_BIN_WIDTH)

clock_seed_from <- function(...) {
  vapply(paste(CLOCK_SEED_TXT, ..., sep = "|"), function(s) {
    strtoi(substr(digest::digest(s, algo = "xxhash32"), 1, 7), 16L)
  }, 1L, USE.NAMES = FALSE)
}

clock_priority_of <- function(keys, ...) {
  vapply(keys, function(k) {
    digest::digest(paste(CLOCK_SEED_TXT, ..., k, sep = "|"), algo = "xxhash64")
  }, "")
}

clock_split_rank <- function(...) {
  digest::digest(paste(CLOCK_SPLIT_SEED_TXT, CLOCK_SPLIT_LABEL, ..., sep = "|"),
                 algo = "sha256", serialize = FALSE)
}

clock_allocate_bin <- function(available, quota, lineage, bin) {
  counts <- setNames(integer(length(available)), names(available))
  study_rank <- vapply(names(available), function(s) clock_split_rank(lineage, bin, s), "")
  while (sum(counts) < quota) {
    open <- names(available)[counts < available]
    pick <- open[order(counts[open], study_rank[open], method = "radix")][1]
    counts[pick] <- counts[pick] + 1L
  }
  counts
}

load_clock_tables <- function() {
  pb_dir <- path_processed("fig4ef_pseudobulk_bootstrapcell")
  list(
    observations = utils::read.csv(file.path(pb_dir, "observations.csv"), stringsAsFactors = FALSE),
    blood_meta = utils::read.csv(file.path(pb_dir, "inputs", "blood_donor_metadata.csv"), stringsAsFactors = FALSE),
    pb_dir = pb_dir
  )
}

clock_training_quota <- function(blood_meta) {
  age_bins <- seq(CLOCK_AGE_MIN, CLOCK_AGE_MAX - CLOCK_BIN_WIDTH, by = CLOCK_BIN_WIDTH)
  eligible <- blood_meta |>
    dplyr::filter(
      age_label_type == "integer_year",
      age_years >= CLOCK_AGE_MIN, age_years < CLOCK_AGE_MAX,
      n_cells >= CLOCK_MIN_CELLS,
      study_group %in% CLOCK_TRAIN_STUDIES
    ) |>
    dplyr::mutate(bin = clock_age_bin(age_years))
  bin_counts <- eligible |>
    dplyr::count(lineage, bin, study_group, name = "eligible") |>
    tidyr::complete(
      lineage = CLOCK_LINEAGES, bin = age_bins, study_group = CLOCK_TRAIN_STUDIES,
      fill = list(eligible = 0L)
    )
  bin_counts |>
    dplyr::group_by(lineage) |>
    dplyr::mutate(quota = min(tapply(eligible, bin, sum))) |>
    dplyr::group_by(lineage, bin) |>
    dplyr::mutate(target = {
      available <- setNames(eligible, study_group)
      available <- available[available > 0]
      sel <- clock_allocate_bin(available, dplyr::first(quota), dplyr::first(lineage), dplyr::first(bin))
      dplyr::coalesce(sel[study_group], 0L)
    }) |>
    dplyr::ungroup()
}

clock_training_pool <- function(observations) {
  observations |>
    dplyr::filter(
      tissue == "blood",
      study_group %in% CLOCK_TRAIN_STUDIES,
      age_label == "integer_year",
      age_years >= CLOCK_AGE_MIN, age_years < CLOCK_AGE_MAX,
      n_meta_cells >= CLOCK_MIN_CELLS,
      representation == "validated"
    ) |>
    dplyr::transmute(study_group, donor_key, lineage, age_years, bin = clock_age_bin(age_years))
}

clock_assign_folds <- function(draw, seed) {
  draw |>
    dplyr::mutate(fold_priority = clock_priority_of(donor_key, "fold", seed)) |>
    dplyr::arrange(study_group, bin, fold_priority) |>
    dplyr::mutate(fold = (dplyr::row_number() - 1L) %% CLOCK_N_FOLDS + 1L) |>
    dplyr::select(-fold_priority)
}

clock_training_draws <- function(pool, quota) {
  seeds <- tibble::tibble(repeat_id = seq_len(CLOCK_N_REPEATS)) |>
    dplyr::mutate(
      seed_train = clock_seed_from("train", "A", repeat_id),
      seed_fold = clock_seed_from("fold", "A", repeat_id)
    )
  purrr::pmap_dfr(seeds, function(repeat_id, seed_train, seed_fold) {
    pool |>
      dplyr::mutate(priority = clock_priority_of(donor_key, "train", seed_train)) |>
      dplyr::inner_join(
        quota |> dplyr::select(study_group, lineage, bin, target),
        by = c("study_group", "lineage", "bin")
      ) |>
      dplyr::group_by(lineage, study_group, bin) |>
      dplyr::arrange(priority, .by_group = TRUE) |>
      dplyr::filter(dplyr::row_number() <= dplyr::first(target)) |>
      dplyr::ungroup() |>
      dplyr::group_by(lineage) |>
      dplyr::group_modify(function(d, k) clock_assign_folds(d, seed_fold)) |>
      dplyr::ungroup() |>
      dplyr::transmute(repeat_id, lineage, study_group, donor_key, age_years, bin, fold)
  })
}

clock_stratum <- function(health, representation, suspension, age_label) {
  dplyr::case_when(
    health != "normal" ~ "uncertain health",
    representation != "validated" | dplyr::coalesce(suspension, "cell") == "nucleus" ~ "exploratory input",
    age_label != "integer_year" ~ "exploratory age label",
    TRUE ~ "main"
  )
}

clock_roster <- function(observations) {
  observations |>
    dplyr::filter(
      !study_group %in% CLOCK_TRAIN_STUDIES,
      age_years >= CLOCK_AGE_MIN, age_years < CLOCK_AGE_MAX,
      tissue == "blood" | (!dplyr::coalesce(shared_with_training_pool, FALSE) & n_meta_cells >= CLOCK_MIN_CELLS)
    ) |>
    dplyr::mutate(
      row_id = obs_id,
      stratum = clock_stratum(health, representation, suspension, age_label),
      unit_ids = strsplit(unit_ids, ";", fixed = TRUE)
    )
}

clock_multiplicity <- function(roster) {
  donors <- roster |>
    dplyr::group_by(donor_key, study_group) |>
    dplyr::summarise(bin = clock_age_bin(min(age_years)), .groups = "drop") |>
    dplyr::mutate(stratum = paste(study_group, bin)) |>
    dplyr::arrange(donor_key)
  purrr::map_dfr(seq_len(CLOCK_N_REPEATS), function(r) {
    set.seed(clock_seed_from("testboot", "A", r))
    m <- integer(nrow(donors))
    for (s in split(seq_len(nrow(donors)), donors$stratum)) {
      m[s] <- tabulate(sample.int(length(s), length(s), replace = TRUE), length(s))
    }
    tibble::tibble(repeat_id = r, donor_key = donors$donor_key, multiplicity = m)
  })
}

load_lineage_bootstrapcell <- function(lineage, units, pb_dir) {
  pb <- HDF5Array::loadHDF5SummarizedExperiment(file.path(pb_dir, paste0("pseudobulk_", lineage)))
  pb <- pb[, colnames(pb) %in% units]
  U <- t(as.matrix(SummarizedExperiment::assay(pb, "logcp10k")))
  bc <- HDF5Array::loadHDF5SummarizedExperiment(file.path(pb_dir, paste0("bootstrapcell_", lineage)))
  bc <- bc[, bc$unit_id %in% units]
  list(
    lineage = lineage,
    pool_genes = rownames(pb),
    U = U,
    Mask = !is.na(U),
    PC = t(as.matrix(SummarizedExperiment::assay(bc, "logcp10k"))),
    pc_index = split(seq_len(ncol(bc)), factor(bc$unit_id, levels = unique(bc$unit_id)))
  )
}

clock_impute <- function(X, mu) {
  if (anyNA(X)) {
    ix <- which(is.na(X), arr.ind = TRUE)
    X[ix] <- mu[ix[, 2]]
  }
  X
}

clock_unit_average <- function(asm, unit_sets, cols) {
  t(vapply(unit_sets, function(u) colMeans(asm$U[u, cols, drop = FALSE]), numeric(length(cols))))
}

clock_feature_rows <- function(asm, unit_sets, cols) {
  idx <- lapply(unit_sets, function(u) unlist(asm$pc_index[u], use.names = FALSE))
  list(X = asm$PC[unlist(idx), cols, drop = FALSE], obs = rep(seq_along(unit_sets), lengths(idx)))
}

clock_fit_pool <- function(asm, train) {
  units <- unlist(train$unit_ids)
  measured <- colSums(!asm$Mask[units, , drop = FALSE]) == 0
  detected <- colMeans(clock_unit_average(asm, train$unit_ids, seq_len(ncol(asm$U))) > 0, na.rm = TRUE) >= CLOCK_GENE_DETECT_MIN
  cols <- which(measured & detected)
  f <- clock_feature_rows(asm, train$unit_ids, cols)
  y <- train$age_years[f$obs]
  w <- 1 / tabulate(f$obs)[f$obs]
  fit <- glmnet::glmnet(
    f$X, y, weights = w, alpha = 1, lambda = CLOCK_LAMBDA,
    standardize = FALSE, family = "gaussian"
  )
  list(fit = fit, cols = cols, mu = colSums(f$X * w) / sum(w))
}

clock_predict_rows <- function(model, asm, row_units, lambda_index = seq_along(CLOCK_LAMBDA)) {
  blocks <- split(seq_along(row_units), ceiling(seq_along(row_units) / 200L))
  do.call(rbind, lapply(blocks, function(b) {
    f <- clock_feature_rows(asm, row_units[b], model$cols)
    P <- as.matrix(stats::predict(model$fit, newx = clock_impute(f$X, model$mu), s = CLOCK_LAMBDA[lambda_index]))
    rows <- sort(unique(f$obs))
    out <- matrix(NA_real_, nrow = length(rows), ncol = ncol(P))
    for (j in seq_along(rows)) {
      out[j, ] <- apply(P[f$obs == rows[j], , drop = FALSE], 2, stats::median)
    }
    out
  }))
}

clock_fit_repeat <- function(asm, train, roster_l) {
  cv <- lapply(seq_len(CLOCK_N_FOLDS), function(k) {
    m <- clock_fit_pool(asm, train[train$fold != k, ])
    val <- train[train$fold == k, ]
    list(P = clock_predict_rows(m, asm, val$unit_ids), y = val$age_years)
  })
  P <- do.call(rbind, lapply(cv, `[[`, "P"))
  y <- unlist(lapply(cv, `[[`, "y"))
  mae <- colMeans(abs(P - y))
  idx <- min(which(mae <= min(mae) + CLOCK_TIE_TOL))
  final <- clock_fit_pool(asm, train)
  tibble::tibble(
    row_id = roster_l$row_id,
    pred = as.numeric(clock_predict_rows(final, asm, roster_l$unit_ids, idx)[, 1])
  )
}

fit_clock_lineage <- function(lineage, draws, roster, observations, pb_dir) {
  cache_path <- clock_cache_dir(paste0("fits_", lineage, ".rds"))
  if (file.exists(cache_path)) return(readRDS(cache_path))

  blood_obs <- observations |> dplyr::filter(tissue == "blood")
  train_units <- blood_obs |>
    dplyr::filter(lineage == !!lineage, representation == "validated") |>
    dplyr::transmute(donor_key, unit_ids = strsplit(unit_ids, ";", fixed = TRUE))
  train_all <- draws |>
    dplyr::filter(lineage == !!lineage) |>
    dplyr::left_join(train_units, by = "donor_key")
  roster_l <- roster |> dplyr::filter(lineage == !!lineage)
  units <- unique(c(unlist(train_all$unit_ids), unlist(roster_l$unit_ids)))
  asm <- load_lineage_bootstrapcell(lineage, units, pb_dir)
  message("Fitting ", lineage, " clock, ", CLOCK_N_REPEATS, " repeats")
  predictions <- dplyr::bind_rows(lapply(seq_len(CLOCK_N_REPEATS), function(r) {
    clock_fit_repeat(asm, train_all[train_all$repeat_id == r, ], roster_l) |>
      dplyr::mutate(repeat_id = r, lineage = lineage)
  }))
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(predictions, cache_path)
  predictions
}

clock_wmean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(w[ok] * x[ok]) / sum(w[ok])
}

clock_weighted_cor <- function(x, y, w) {
  ok <- is.finite(x) & is.finite(y) & is.finite(w) & w > 0
  if (sum(ok) < 3 || dplyr::n_distinct(x[ok]) < 2 || dplyr::n_distinct(y[ok]) < 2) return(NA_real_)
  x <- x[ok]; y <- y[ok]; w <- w[ok]
  mx <- clock_wmean(x, w); my <- clock_wmean(y, w)
  vx <- clock_wmean((x - mx)^2, w); vy <- clock_wmean((y - my)^2, w)
  if (!is.finite(vx) || !is.finite(vy) || vx <= 1e-16 || vy <= 1e-16) return(NA_real_)
  clock_wmean((x - mx) * (y - my), w) / sqrt(vx * vy)
}

clock_performance_one_group <- function(actual, predicted, weight, a0 = CLOCK_A0) {
  ok <- is.finite(actual) & is.finite(predicted) & is.finite(weight) & weight > 0
  n <- sum(ok)
  empty <- tibble::tibble(
    n_donors = n, a0 = a0, alpha = NA_real_, beta = NA_real_,
    residual_rms = NA_real_, pearson = NA_real_, MAE = NA_real_, RMSE = NA_real_, bias = NA_real_
  )
  if (n < 3 || dplyr::n_distinct(actual[ok]) < 2) return(empty)
  y <- predicted[ok] - a0
  x <- actual[ok] - a0
  w <- weight[ok]
  fit <- tryCatch(stats::lm(y ~ x, weights = w), error = function(e) NULL)
  if (is.null(fit)) return(empty)
  cf <- stats::coef(fit)
  alpha <- unname(cf[["(Intercept)"]])
  beta <- unname(cf[["x"]])
  fitted_pred <- a0 + alpha + beta * x
  resid <- predicted[ok] - fitted_pred
  tibble::tibble(
    n_donors = n, a0 = a0, alpha = alpha, beta = beta,
    residual_rms = sqrt(clock_wmean(resid^2, w)),
    pearson = clock_weighted_cor(actual[ok], predicted[ok], w),
    MAE = clock_wmean(abs(predicted[ok] - actual[ok]), w),
    RMSE = sqrt(clock_wmean((predicted[ok] - actual[ok])^2, w)),
    bias = clock_wmean(predicted[ok] - actual[ok], w)
  )
}

clock_repeat_performance <- function(eval_healthy, group_vars) {
  eval_healthy |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) |>
    dplyr::group_modify(function(dd, keys) {
      clock_performance_one_group(dd$age_years, dd$pred, dd$multiplicity)
    }) |>
    dplyr::ungroup()
}

clock_age_support_grid <- function(eval_healthy) {
  ranges <- eval_healthy |>
    dplyr::group_by(tissue) |>
    dplyr::summarise(age_min = min(age_years), age_max = max(age_years), .groups = "drop")
  blood <- ranges |> dplyr::filter(tissue == "blood")
  pairwise <- ranges |>
    dplyr::filter(tissue != "blood") |>
    dplyr::mutate(
      overlap_min = pmax(age_min, blood$age_min),
      overlap_max = pmin(age_max, blood$age_max),
      has_overlap = overlap_min <= overlap_max
    )
  overlap_ok <- pairwise |> dplyr::filter(has_overlap)
  if (nrow(overlap_ok)) {
    grid_min <- max(blood$age_min, min(overlap_ok$overlap_min))
    grid_max <- min(blood$age_max, max(overlap_ok$overlap_max))
  } else {
    grid_min <- blood$age_min
    grid_max <- blood$age_max
  }
  q <- stats::quantile(eval_healthy$age_years, c(0.1, 0.9), names = FALSE, type = 7)
  grid_min <- max(grid_min, floor(q[1]))
  grid_max <- min(grid_max, ceiling(q[2]))
  if (!is.finite(grid_min) || !is.finite(grid_max) || grid_min > grid_max) {
    grid_min <- blood$age_min
    grid_max <- blood$age_max
  }
  seq(ceiling(grid_min), floor(grid_max), by = 1)
}

clock_band_summary <- function(eval_healthy) {
  age_grid <- clock_age_support_grid(eval_healthy)
  fits <- eval_healthy |>
    dplyr::group_by(repeat_id, tissue) |>
    dplyr::group_modify(function(dd, keys) {
      ok <- is.finite(dd$age_years) & is.finite(dd$pred) & is.finite(dd$multiplicity) & dd$multiplicity > 0
      if (sum(ok) < 2 || dplyr::n_distinct(dd$age_years[ok]) < 2) {
        return(tibble::tibble(intercept = NA_real_, slope = NA_real_))
      }
      fit <- stats::lm(pred ~ age_years, data = dd[ok, ], weights = dd$multiplicity[ok])
      tibble::tibble(intercept = unname(stats::coef(fit)[1]), slope = unname(stats::coef(fit)[2]))
    }) |>
    dplyr::ungroup() |>
    dplyr::filter(is.finite(intercept), is.finite(slope))
  tidyr::expand_grid(fits, age_years = age_grid) |>
    dplyr::mutate(fitted = intercept + slope * age_years) |>
    dplyr::group_by(tissue, age_years) |>
    dplyr::summarise(
      band_width_iqr = unname(stats::quantile(fitted, 0.75, names = FALSE, type = 7) -
                                stats::quantile(fitted, 0.25, names = FALSE, type = 7)),
      .groups = "drop"
    ) |>
    dplyr::group_by(tissue) |>
    dplyr::summarise(mean_band_width_iqr = mean(band_width_iqr), .groups = "drop")
}

assemble_clock_results <- function() {
  tables <- load_clock_tables()
  observations <- tables$observations
  quota <- clock_training_quota(tables$blood_meta)
  pool <- clock_training_pool(observations)
  draws <- clock_training_draws(pool, quota)
  roster <- clock_roster(observations)
  multiplicity <- clock_multiplicity(roster)

  predictions <- dplyr::bind_rows(lapply(CLOCK_LINEAGES, function(lineage) {
    fit_clock_lineage(lineage, draws, roster, observations, tables$pb_dir)
  })) |>
    dplyr::mutate(
      pred_uncapped = pred,
      pred = pmin(pmax(pred, CLOCK_PRED_RANGE[1]), CLOCK_PRED_RANGE[2])
    )

  eval_rows <- predictions |>
    dplyr::inner_join(
      roster |> dplyr::select(row_id, lineage, donor_key, study_group, tissue, age_years, stratum),
      by = c("row_id", "lineage")
    ) |>
    dplyr::left_join(multiplicity, by = c("repeat_id", "donor_key"))
  eval_healthy <- eval_rows |> dplyr::filter(stratum != "uncertain health")

  panel_E <- eval_healthy |>
    dplyr::group_by(row_id, lineage, tissue, donor_key, study_group, age_years, stratum) |>
    dplyr::summarise(
      pred = stats::median(pred),
      pred_uncapped = stats::median(pred_uncapped),
      n_repeats = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(repeat_id = NA_integer_, multiplicity = 1, aggregation = "median_ensemble")

  panel_F <- eval_healthy |>
    dplyr::filter(dplyr::n_distinct(tissue) >= CLOCK_PANEL_F_MIN_TISSUES, .by = donor_key) |>
    dplyr::summarise(pred = stats::median(pred), .by = c(donor_key, tissue, lineage, age_years)) |>
    dplyr::summarise(predicted_age = mean(pred), n_clocks = dplyr::n(), .by = c(donor_key, tissue, age_years)) |>
    dplyr::mutate(
      donor = as.character(forcats::fct_reorder(sub("^.*\\|", "", donor_key), age_years)),
      tissue = factor(tissue, intersect(CLOCK_TISSUE_ORDER, unique(tissue)))
    )

  list(
    panel_E = panel_E,
    panel_F = panel_F,
    ensemble = panel_E,
    eval_healthy = eval_healthy,
    perf_rep = clock_repeat_performance(eval_healthy, c("tissue", "lineage", "repeat_id")),
    perf_rep_pooled = clock_repeat_performance(eval_healthy, c("tissue", "repeat_id")) |>
      dplyr::mutate(lineage = "pooled"),
    perf_B_pooled = panel_E |>
      dplyr::group_by(tissue) |>
      dplyr::group_modify(function(dd, keys) {
        clock_performance_one_group(dd$age_years, dd$pred, rep(1, nrow(dd)))
      }) |>
      dplyr::ungroup() |>
      dplyr::mutate(lineage = "pooled"),
    band_summary_pooled = clock_band_summary(eval_healthy),
    LINEAGES = CLOCK_LINEAGES,
    TISSUE_ORDER = CLOCK_TISSUE_ORDER,
    a0 = CLOCK_A0
  )
}

load_clock_results <- function() {
  cache_path <- clock_cache_dir("clock_results.rds")
  if (file.exists(cache_path)) {
    message("Loading cached blood-clock results")
    return(readRDS(cache_path))
  }
  message("Clock cache missing; fitting BootstrapCell clocks")
  glmnet::glmnet.control(fdev = 0, devmax = 1)
  results <- assemble_clock_results()
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(results, cache_path)
  results
}

attach_clock_sample_counts <- function(clock_F_raw, count_data, donor_map) {
  if ("n_samples" %in% names(clock_F_raw) && !anyNA(clock_F_raw$n_samples)) {
    return(clock_F_raw)
  }
  counts <- count_data |>
    dplyr::inner_join(donor_map, by = "sample_id") |>
    dplyr::distinct(sample_id, donor_id, tissue_groups) |>
    dplyr::count(donor_id, tissue_groups, name = "n_samples")
  clock_F_raw |>
    dplyr::mutate(
      donor_short = sub("^.*\\|", "", as.character(donor_key)),
      tissue_chr = as.character(tissue)
    ) |>
    dplyr::left_join(counts, by = c("donor_short" = "donor_id", "tissue_chr" = "tissue_groups")) |>
    dplyr::select(-donor_short, -tissue_chr)
}
