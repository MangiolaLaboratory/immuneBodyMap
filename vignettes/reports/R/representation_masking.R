# Data-representation metrics and visual masking for Figure 2 Panel E.
# Eligible donors are tissue/sample-level (complete L3 compositional matrix with
# zeros). Positive donors have n > 0 for the target cell type. Masking is visual
# only: original effects, FDR, and clustering inputs are preserved.

default_representation_config <- function() {
  list(
    strategy = "eligible_and_positive",
    min_eligible_donors_per_group = 10L,
    min_positive_donors_either_group = 10L,
    min_overlapping_datasets = 0L,
    min_donors_per_dataset_per_group = 3L,
    min_decades_per_group = 0L,
    masking_style = "grey_slash",
    mask_body_row = FALSE,
    suppress_masked_significance = TRUE,
    preserve_clustering = TRUE,
    mask_fill = "grey85",
    mask_slash = "grey45",
    slash_size = 6
  )
}

# Dataset-scoped donor key: raw donor_id collides across studies (e.g. "1").
donor_key_from <- function(dataset_id, donor_id) {
  paste(as.character(dataset_id), as.character(donor_id), sep = "::")
}

load_interaction_count_data <- function(model_path, cache_dir) {
  out_dir <- model_cache_dir(cache_dir, model_path)
  cd_path <- file.path(out_dir, "count_data.rds")
  if (!file.exists(cd_path)) {
    est <- readRDS(model_path)
    cd <- dplyr::as_tibble(attr(est, "count_data"))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(cd, cd_path)
    rm(est)
  } else {
    cd <- readRDS(cd_path)
  }
  cd
}

load_sample_donor_map <- function(cache_dir, cellnexus_cache = NULL, sample_ids = NULL) {
  donor_path <- file.path(cache_dir, "sample_donor_map_hca_2024_2025.rds")
  if (file.exists(donor_path)) {
    return(readRDS(donor_path))
  }
  if (!requireNamespace("cellNexus", quietly = TRUE)) {
    stop("Package cellNexus is required to rebuild the sample-to-donor map.", call. = FALSE)
  }
  if (is.null(cellnexus_cache) || !nzchar(cellnexus_cache)) {
    cellnexus_cache <- publication_cellnexus_cache()
  }
  meta <- cellNexus::get_metadata(
    cellNexus::get_metadata_url(c("hca_2024", "hca_2025")),
    cache_directory = cellnexus_cache
  )
  donors <- meta |>
    dplyr::select(sample_id, donor_id) |>
    dplyr::distinct() |>
    dplyr::collect()
  stopifnot(!anyDuplicated(donors$sample_id))
  if (!is.null(sample_ids)) {
    missing_ids <- setdiff(unique(as.character(sample_ids)), as.character(donors$sample_id))
    if (length(missing_ids)) {
      stop(length(missing_ids), " sample_id(s) missing from the cellNexus donor map.", call. = FALSE)
    }
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(donors, donor_path)
  donors
}

prepare_coverage_counts <- function(count_data, donor_map, earlier_decades, later_decades,
                                    drop_L3 = "cytotoxic") {
  earlier_decades <- as.integer(earlier_decades)
  later_decades <- as.integer(later_decades)
  count_data |>
    dplyr::left_join(donor_map, by = "sample_id") |>
    dplyr::mutate(
      decade = as.integer(as.character(age_decade)),
      age_group = dplyr::case_when(
        decade %in% earlier_decades ~ "early",
        decade %in% later_decades ~ "late",
        TRUE ~ NA_character_
      ),
      donor_key = donor_key_from(dataset_id___altered, donor_id),
      positive = n > 0
    ) |>
    dplyr::filter(!is.na(age_group), !L3 %in% drop_L3) |>
    dplyr::mutate(age_group = factor(age_group, c("early", "late")))
}

.keff <- function(n) {
  n <- n[n > 0]
  if (!length(n)) return(NA_real_)
  (sum(n)^2) / sum(n^2)
}

.donor_dist_string <- function(dataset, n_donors) {
  o <- order(n_donors, decreasing = TRUE)
  paste(sprintf("%s:%d", dataset[o], n_donors[o]), collapse = ";")
}

# Tissue × cell-type × age-group coverage from model count_data (+ donor map).
# Eligibility is tissue/sample-level: every sample carries a complete L3 vector
# (zeros included), so cell-type-specific assay eligibility cannot be established
# beyond that compositional matrix.
build_tissue_celltype_coverage <- function(counts) {
  elig <- counts |>
    dplyr::distinct(tissue_groups, age_group, sex, sample_id, donor_key,
                    dataset_id___altered, decade)

  tissue_age <- elig |>
    dplyr::group_by(tissue_groups, age_group) |>
    dplyr::summarise(
      n_eligible_donors = dplyr::n_distinct(donor_key),
      n_eligible_samples = dplyr::n_distinct(sample_id),
      n_datasets = dplyr::n_distinct(dataset_id___altered),
      n_decades = dplyr::n_distinct(decade),
      samples_per_dataset = n_eligible_samples / n_datasets,
      donors_per_dataset = n_eligible_donors / n_datasets,
      .groups = "drop"
    )

  ds_don <- elig |>
    dplyr::distinct(tissue_groups, age_group, dataset_id___altered, donor_key) |>
    dplyr::count(tissue_groups, age_group, dataset_id___altered, name = "n_donors")

  tissue_age_ds <- ds_don |>
    dplyr::group_by(tissue_groups, age_group) |>
    dplyr::summarise(
      k_eff_donors = .keff(n_donors),
      max_dataset_donor_prop = max(n_donors) / sum(n_donors),
      donor_distribution = .donor_dist_string(dataset_id___altered, n_donors),
      .groups = "drop"
    )

  tissue_age <- tissue_age |>
    dplyr::left_join(tissue_age_ds, by = c("tissue_groups", "age_group"))

  overlap <- ds_don |>
    tidyr::pivot_wider(names_from = age_group, values_from = n_donors, values_fill = 0) |>
    dplyr::group_by(tissue_groups) |>
    dplyr::summarise(
      n_datasets_both_age_groups = sum(early > 0 & late > 0),
      n_age_overlapping_datasets = sum(early >= 3 & late >= 3),
      .groups = "drop"
    )

  pos <- counts |>
    dplyr::group_by(tissue_groups, L3, age_group) |>
    dplyr::summarise(
      n_positive_donors = dplyr::n_distinct(donor_key[positive]),
      n_positive_samples = dplyr::n_distinct(sample_id[positive]),
      n_cells = sum(n),
      n_datasets_positive = dplyr::n_distinct(dataset_id___altered[positive]),
      .groups = "drop"
    )

  # Full grid of tissue × L3 × age_group present in counts
  grid <- counts |>
    dplyr::distinct(tissue_groups, L3) |>
    tidyr::crossing(age_group = factor(c("early", "late"), c("early", "late")))

  grid |>
    dplyr::left_join(tissue_age, by = c("tissue_groups", "age_group")) |>
    dplyr::left_join(pos, by = c("tissue_groups", "L3", "age_group")) |>
    dplyr::left_join(overlap, by = "tissue_groups") |>
    dplyr::mutate(
      dplyr::across(
        c(n_eligible_donors, n_eligible_samples, n_datasets, n_decades,
          n_positive_donors, n_positive_samples, n_cells, n_datasets_positive,
          n_datasets_both_age_groups, n_age_overlapping_datasets),
        ~ tidyr::replace_na(.x, 0L)
      ),
      dplyr::across(
        c(samples_per_dataset, donors_per_dataset, k_eff_donors, max_dataset_donor_prop),
        ~ tidyr::replace_na(.x, NA_real_)
      ),
      donor_distribution = tidyr::replace_na(donor_distribution, "")
    )
}

# Tissue-level minimum-information coverage (MIC) from age-group positive-donor counts.
# MIC = (# L3 with min(n_pos_early, n_pos_late) >= k) / n_L3.
# Independent of posterior effects / FDR; uses build_tissue_celltype_coverage() output.
summarise_tissue_mic <- function(cov_long, min_positive_donors = 3L,
                                 tissues = NULL, l3_levels = NULL) {
  min_positive_donors <- as.integer(min_positive_donors)
  wide <- cov_long |>
    dplyr::select(tissue_groups, L3, age_group, n_positive_donors) |>
    tidyr::pivot_wider(
      names_from = age_group,
      values_from = n_positive_donors,
      values_fill = 0L
    ) |>
    dplyr::mutate(
      n_positive_early = as.integer(.data$early),
      n_positive_late = as.integer(.data$late),
      min_positive = pmin(.data$n_positive_early, .data$n_positive_late)
    ) |>
    dplyr::select(
      tissue = tissue_groups, L3,
      n_positive_early, n_positive_late, min_positive
    )

  if (is.null(l3_levels)) {
    l3_levels <- sort(unique(as.character(wide$L3)))
  } else {
    l3_levels <- as.character(l3_levels)
  }
  n_l3 <- length(l3_levels)

  if (is.null(tissues)) {
    tissues <- sort(unique(as.character(wide$tissue)))
  } else {
    tissues <- as.character(tissues)
  }

  tidyr::crossing(tissue = tissues, L3 = l3_levels) |>
    dplyr::left_join(wide, by = c("tissue", "L3")) |>
    dplyr::mutate(
      dplyr::across(
        c(n_positive_early, n_positive_late, min_positive),
        ~ tidyr::replace_na(.x, 0L)
      )
    ) |>
    dplyr::group_by(tissue) |>
    dplyr::summarise(
      n_l3_total = n_l3,
      n_supported_cell_types = sum(min_positive >= min_positive_donors),
      mic = n_supported_cell_types / n_l3_total,
      median_min_positive = stats::median(min_positive),
      mean_min_positive = mean(min_positive),
      .groups = "drop"
    )
}

# Evaluate MIC thresholds for tissue filtering (optionally gated on donor/balance pass).
evaluate_tissue_mic_strategies <- function(mic_by_k, pass_donor_balance,
                                           min_positive_donors = c(3L, 5L),
                                           mic_thresholds = c(0.50, 0.70, 0.80)) {
  stopifnot(length(pass_donor_balance) == nrow(mic_by_k))
  tidyr::crossing(
    min_positive_donors = as.integer(min_positive_donors),
    mic_threshold = as.numeric(mic_thresholds)
  ) |>
    dplyr::mutate(
      strategy_id = sprintf(
        "k%d_MIC%d",
        min_positive_donors,
        as.integer(round(100 * mic_threshold))
      ),
      summary = purrr::map2(
        min_positive_donors, mic_threshold,
        function(k, thr) {
          mic_col <- paste0("mic_k", k)
          n_col <- paste0("n_supported_k", k)
          stopifnot(mic_col %in% names(mic_by_k), n_col %in% names(mic_by_k))
          tibble::tibble(
            tissue = mic_by_k$tissue,
            pass_donor_balance = pass_donor_balance,
            mic = mic_by_k[[mic_col]],
            n_supported_cell_types = mic_by_k[[n_col]],
            pass_mic = mic >= thr,
            pass = pass_donor_balance & pass_mic
          )
        }
      )
    ) |>
    dplyr::mutate(
      n_pass_donor_balance = purrr::map_int(summary, ~ sum(.x$pass_donor_balance)),
      n_pass_mic = purrr::map_int(summary, ~ sum(.x$pass_mic)),
      n_pass = purrr::map_int(summary, ~ sum(.x$pass)),
      n_fail_mic_only = purrr::map_int(
        summary, ~ sum(.x$pass_donor_balance & !.x$pass_mic)
      ),
      excluded_by_mic_among_eligible = purrr::map_chr(
        summary,
        ~ paste(.x$tissue[.x$pass_donor_balance & !.x$pass_mic], collapse = "; ")
      )
    ) |>
    dplyr::select(
      strategy_id, min_positive_donors, mic_threshold,
      n_pass_donor_balance, n_pass_mic, n_pass, n_fail_mic_only,
      excluded_by_mic_among_eligible, summary
    )
}

# Wide tissue × cell-type table used for masking (one row per heatmap tile).
coverage_wide_for_heatmap <- function(cov_long, heatmap_df) {
  tissues <- unique(heatmap_df$tissue[heatmap_df$tissue != "body"])
  cells <- unique(heatmap_df$L3)
  wide <- cov_long |>
    dplyr::filter(tissue_groups %in% tissues, L3 %in% cells) |>
    tidyr::pivot_wider(
      id_cols = c(tissue_groups, L3, n_datasets_both_age_groups, n_age_overlapping_datasets),
      names_from = age_group,
      values_from = c(
        n_eligible_donors, n_positive_donors, n_eligible_samples, n_positive_samples,
        n_cells, n_datasets, n_datasets_positive, n_decades,
        samples_per_dataset, donors_per_dataset, k_eff_donors, max_dataset_donor_prop,
        donor_distribution
      )
    ) |>
    dplyr::mutate(
      min_eligible = pmin(n_eligible_donors_early, n_eligible_donors_late),
      max_eligible = pmax(n_eligible_donors_early, n_eligible_donors_late),
      min_positive = pmin(n_positive_donors_early, n_positive_donors_late),
      max_positive = pmax(n_positive_donors_early, n_positive_donors_late),
      min_samples_per_dataset = pmin(samples_per_dataset_early, samples_per_dataset_late),
      min_donors_per_dataset = pmin(donors_per_dataset_early, donors_per_dataset_late),
      min_decades = pmin(n_decades_early, n_decades_late)
    ) |>
    dplyr::rename(tissue = tissue_groups)

  heatmap_df |>
    dplyr::filter(tissue != "body") |>
    dplyr::select(tissue, L3, effect, lower, upper, FDR, rhat, ess_bulk) |>
    dplyr::left_join(wide, by = c("tissue", "L3")) |>
    dplyr::mutate(
      effect_original = effect,
      FDR_original = FDR,
      significant = !is.na(FDR) & FDR < 0.05,
      direction = dplyr::case_when(
        !significant ~ "ns",
        effect > 0 ~ "increase",
        TRUE ~ "decrease"
      )
    )
}

build_sex_coverage_diagnostics <- function(counts, tissues, cells) {
  elig <- counts |>
    dplyr::filter(tissue_groups %in% tissues, sex %in% c("female", "male")) |>
    dplyr::distinct(tissue_groups, age_group, sex, sample_id, donor_key, dataset_id___altered, decade)

  tissue_sex <- elig |>
    dplyr::group_by(tissue_groups, age_group, sex) |>
    dplyr::summarise(
      n_eligible_donors = dplyr::n_distinct(donor_key),
      n_eligible_samples = dplyr::n_distinct(sample_id),
      n_datasets = dplyr::n_distinct(dataset_id___altered),
      n_decades = dplyr::n_distinct(decade),
      .groups = "drop"
    )

  pos <- counts |>
    dplyr::filter(tissue_groups %in% tissues, L3 %in% cells, sex %in% c("female", "male")) |>
    dplyr::group_by(tissue_groups, L3, age_group, sex) |>
    dplyr::summarise(
      n_positive_donors = dplyr::n_distinct(donor_key[positive]),
      n_positive_samples = dplyr::n_distinct(sample_id[positive]),
      n_cells = sum(n),
      .groups = "drop"
    )

  tidyr::crossing(
    tissue_groups = tissues,
    L3 = cells,
    age_group = factor(c("early", "late"), c("early", "late")),
    sex = c("female", "male")
  ) |>
    dplyr::left_join(tissue_sex, by = c("tissue_groups", "age_group", "sex")) |>
    dplyr::left_join(pos, by = c("tissue_groups", "L3", "age_group", "sex")) |>
    dplyr::mutate(
      dplyr::across(
        c(n_eligible_donors, n_eligible_samples, n_datasets, n_decades,
          n_positive_donors, n_positive_samples, n_cells),
        ~ tidyr::replace_na(.x, 0L)
      )
    )
}

# Central candidate strategies -------------------------------------------------

representation_strategy_defs <- function() {
  dplyr::bind_rows(
    tibble::tibble(
      strategy_id = paste0("A", c(5, 10, 20, 30)),
      family = "A_positive",
      label = paste0("A: ≥", c(5, 10, 20, 30), " positive donors both groups"),
      min_positive_both = as.integer(c(5, 10, 20, 30)),
      min_eligible_both = NA_integer_,
      min_positive_either = NA_integer_,
      min_overlapping_datasets = 0L,
      min_samples_per_dataset = NA_real_,
      min_donors_per_dataset = NA_real_,
      min_decades_per_group = 0L
    ),
    tibble::tibble(
      strategy_id = c("B5_5", "B10_5", "B10_10", "B20_10", "B20_20", "B30_20"),
      family = "B_eligible_positive",
      label = c(
        "B: eligible≥5 & positive≥5 either",
        "B: eligible≥10 & positive≥5 either",
        "B: eligible≥10 & positive≥10 either",
        "B: eligible≥20 & positive≥10 either",
        "B: eligible≥20 & positive≥20 either",
        "B: eligible≥30 & positive≥20 either"
      ),
      min_positive_both = NA_integer_,
      min_eligible_both = as.integer(c(5, 10, 10, 20, 20, 30)),
      min_positive_either = as.integer(c(5, 5, 10, 10, 20, 20)),
      min_overlapping_datasets = 0L,
      min_samples_per_dataset = NA_real_,
      min_donors_per_dataset = NA_real_,
      min_decades_per_group = 0L
    ),
    tibble::tibble(
      strategy_id = paste0("C_samp", c(3, 5, 10)),
      family = "C_samples_per_dataset",
      label = paste0("C: samples/dataset ≥", c(3, 5, 10), " both groups"),
      min_positive_both = NA_integer_,
      min_eligible_both = NA_integer_,
      min_positive_either = NA_integer_,
      min_overlapping_datasets = 0L,
      min_samples_per_dataset = as.numeric(c(3, 5, 10)),
      min_donors_per_dataset = NA_real_,
      min_decades_per_group = 0L
    ),
    tibble::tibble(
      strategy_id = paste0("C_don", c(3, 5, 10)),
      family = "C_donors_per_dataset",
      label = paste0("C: donors/dataset ≥", c(3, 5, 10), " both groups"),
      min_positive_both = NA_integer_,
      min_eligible_both = NA_integer_,
      min_positive_either = NA_integer_,
      min_overlapping_datasets = 0L,
      min_samples_per_dataset = NA_real_,
      min_donors_per_dataset = as.numeric(c(3, 5, 10)),
      min_decades_per_group = 0L
    ),
    # Strategy D / E combined: B10_10 plus overlapping-dataset requirements
    tibble::tibble(
      strategy_id = c("E_B10_10", "E_B10_10_ov1", "E_B10_10_ov2", "E_B10_10_ov3"),
      family = "E_combined",
      label = c(
        "E: B10/10 (eligible≥10, positive≥10 either)",
        "E: B10/10 + ≥1 age-overlapping dataset",
        "E: B10/10 + ≥2 age-overlapping datasets",
        "E: B10/10 + ≥3 age-overlapping datasets"
      ),
      min_positive_both = NA_integer_,
      min_eligible_both = 10L,
      min_positive_either = 10L,
      min_overlapping_datasets = as.integer(c(0, 1, 2, 3)),
      min_samples_per_dataset = NA_real_,
      min_donors_per_dataset = NA_real_,
      min_decades_per_group = 0L
    )
  )
}

# Heatmap comparison versions S0–S6
heatmap_version_defs <- function() {
  tibble::tibble(
    version = c("S0", "S1", "S2", "S3", "S4", "S5", "S6"),
    strategy_id = c(NA, "A5", "A10", "A20", "B10_10", "E_B10_10_ov1", "E_B10_10_ov2"),
    label = c(
      "S0: no masking",
      "S1: ≥5 positive both groups",
      "S2: ≥10 positive both groups",
      "S3: ≥20 positive both groups",
      "S4: eligible≥10 & positive≥10 either",
      "S5: S4 + ≥1 age-overlapping dataset",
      "S6: S4 + ≥2 age-overlapping datasets"
    )
  )
}

apply_representation_mask <- function(cov_wide, strategy_row) {
  ok <- rep(TRUE, nrow(cov_wide))
  reasons <- rep(NA_character_, nrow(cov_wide))
  add_fail <- function(cond, reason) {
    hit <- cond & ok
    reasons[hit] <<- reason
    ok[hit] <<- FALSE
  }

  if (!is.na(strategy_row$min_positive_both)) {
    add_fail(cov_wide$min_positive < strategy_row$min_positive_both,
             sprintf("min_positive<%d", strategy_row$min_positive_both))
  }
  if (!is.na(strategy_row$min_eligible_both)) {
    add_fail(cov_wide$min_eligible < strategy_row$min_eligible_both,
             sprintf("min_eligible<%d", strategy_row$min_eligible_both))
  }
  if (!is.na(strategy_row$min_positive_either)) {
    add_fail(cov_wide$max_positive < strategy_row$min_positive_either,
             sprintf("max_positive<%d", strategy_row$min_positive_either))
  }
  if (!is.na(strategy_row$min_samples_per_dataset)) {
    add_fail(is.na(cov_wide$min_samples_per_dataset) |
               cov_wide$min_samples_per_dataset < strategy_row$min_samples_per_dataset,
             sprintf("min_samples_per_dataset<%s", strategy_row$min_samples_per_dataset))
  }
  if (!is.na(strategy_row$min_donors_per_dataset)) {
    add_fail(is.na(cov_wide$min_donors_per_dataset) |
               cov_wide$min_donors_per_dataset < strategy_row$min_donors_per_dataset,
             sprintf("min_donors_per_dataset<%s", strategy_row$min_donors_per_dataset))
  }
  if (!is.na(strategy_row$min_overlapping_datasets) && strategy_row$min_overlapping_datasets > 0) {
    add_fail(cov_wide$n_age_overlapping_datasets < strategy_row$min_overlapping_datasets,
             sprintf("age_overlapping_datasets<%d", strategy_row$min_overlapping_datasets))
  }
  if (!is.na(strategy_row$min_decades_per_group) && strategy_row$min_decades_per_group > 0) {
    add_fail(cov_wide$min_decades < strategy_row$min_decades_per_group,
             sprintf("min_decades<%d", strategy_row$min_decades_per_group))
  }

  cov_wide |>
    dplyr::mutate(
      retained = ok,
      low_support = !ok,
      mask_reason = reasons
    )
}

# Exact list extract (avoid `$` partial matching, e.g. min_donors_per_dataset
# vs min_donors_per_dataset_per_group).
.cfg_get <- function(cfg, name, default = NULL) {
  if (!name %in% names(cfg)) return(default)
  cfg[[name]]
}

apply_mask_from_config <- function(cov_wide, cfg) {
  strategy_row <- tibble::tibble(
    min_positive_both = if (identical(.cfg_get(cfg, "strategy"), "positive_both")) {
      as.integer(.cfg_get(cfg, "min_positive_donors_per_group"))
    } else {
      NA_integer_
    },
    min_eligible_both = .cfg_get(cfg, "min_eligible_donors_per_group", NA_integer_),
    min_positive_either = .cfg_get(cfg, "min_positive_donors_either_group", NA_integer_),
    min_overlapping_datasets = .cfg_get(cfg, "min_overlapping_datasets", 0L),
    min_samples_per_dataset = .cfg_get(cfg, "min_samples_per_dataset", NA_real_),
    min_donors_per_dataset = .cfg_get(cfg, "min_donors_per_dataset", NA_real_),
    min_decades_per_group = .cfg_get(cfg, "min_decades_per_group", 0L)
  )
  # Optional: require age-overlapping datasets defined with this donor floor.
  # Not applied unless min_overlapping_datasets > 0 (handled in apply_representation_mask).
  if (identical(.cfg_get(cfg, "strategy"), "positive_both")) {
    strategy_row$min_eligible_both <- NA_integer_
    strategy_row$min_positive_either <- NA_integer_
  } else if (identical(.cfg_get(cfg, "strategy"), "eligible_and_positive")) {
    strategy_row$min_positive_both <- NA_integer_
  }
  apply_representation_mask(cov_wide, strategy_row)
}

summarise_masking_strategy <- function(masked, strategy_id, label, family = NA_character_) {
  n <- nrow(masked)
  n_mask <- sum(masked$low_support)
  n_ret <- n - n_mask
  sig <- masked$significant
  tibble::tibble(
    strategy_id = strategy_id,
    family = family,
    label = label,
    n_testable = n,
    n_retained = n_ret,
    pct_retained = 100 * n_ret / n,
    n_masked = n_mask,
    pct_masked = 100 * n_mask / n,
    n_sig_retained = sum(sig & !masked$low_support),
    n_sig_masked = sum(sig & masked$low_support),
    n_sig_increase_masked = sum(sig & masked$low_support & masked$direction == "increase"),
    n_sig_decrease_masked = sum(sig & masked$low_support & masked$direction == "decrease")
  )
}

evaluate_all_strategies <- function(cov_wide, strategy_defs = representation_strategy_defs()) {
  purrr::pmap_dfr(strategy_defs, function(...) {
    row <- tibble::tibble(...)
    masked <- apply_representation_mask(cov_wide, row)
    summarise_masking_strategy(masked, row$strategy_id, row$label, row$family)
  })
}

masking_by_tissue <- function(cov_wide, strategy_defs = representation_strategy_defs()) {
  purrr::pmap_dfr(strategy_defs, function(...) {
    row <- tibble::tibble(...)
    masked <- apply_representation_mask(cov_wide, row)
    masked |>
      dplyr::group_by(tissue) |>
      dplyr::summarise(
        n = dplyr::n(),
        n_masked = sum(low_support),
        pct_masked = 100 * n_masked / n,
        .groups = "drop"
      ) |>
      dplyr::mutate(strategy_id = row$strategy_id, label = row$label)
  })
}

masking_by_celltype <- function(cov_wide, strategy_defs = representation_strategy_defs()) {
  purrr::pmap_dfr(strategy_defs, function(...) {
    row <- tibble::tibble(...)
    masked <- apply_representation_mask(cov_wide, row)
    masked |>
      dplyr::group_by(L3) |>
      dplyr::summarise(
        n = dplyr::n(),
        n_masked = sum(low_support),
        pct_masked = 100 * n_masked / n,
        .groups = "drop"
      ) |>
      dplyr::mutate(strategy_id = row$strategy_id, label = row$label)
  })
}

significant_affected_by_strategy <- function(cov_wide, strategy_defs = representation_strategy_defs()) {
  purrr::pmap_dfr(strategy_defs, function(...) {
    row <- tibble::tibble(...)
    masked <- apply_representation_mask(cov_wide, row)
    masked |>
      dplyr::filter(significant, low_support) |>
      dplyr::transmute(
        strategy_id = row$strategy_id,
        label = row$label,
        tissue, L3, effect = effect_original, FDR = FDR_original, direction,
        mask_reason,
        min_eligible, min_positive, max_positive,
        n_age_overlapping_datasets
      )
  })
}

attach_strategy_flags <- function(cov_wide, strategy_defs = representation_strategy_defs()) {
  out <- cov_wide
  for (i in seq_len(nrow(strategy_defs))) {
    row <- strategy_defs[i, ]
    masked <- apply_representation_mask(cov_wide, row)
    out[[paste0("mask_", row$strategy_id)]] <- masked$low_support
    out[[paste0("reason_", row$strategy_id)]] <- masked$mask_reason
  }
  out
}

# Merge masking onto full heatmap_df (body row never masked unless configured).
heatmap_with_mask <- function(heatmap_df, masked_tissue, mask_body_row = FALSE) {
  m <- masked_tissue |>
    dplyr::select(tissue, L3, low_support, mask_reason,
                  min_eligible, min_positive, max_positive,
                  n_age_overlapping_datasets,
                  n_eligible_donors_early, n_eligible_donors_late,
                  n_positive_donors_early, n_positive_donors_late)
  heatmap_df |>
    dplyr::left_join(m, by = c("tissue", "L3")) |>
    dplyr::mutate(
      effect_original = effect,
      FDR_original = FDR,
      low_support = dplyr::case_when(
        tissue == "body" & !mask_body_row ~ FALSE,
        tissue == "body" & mask_body_row ~ TRUE,
        is.na(low_support) ~ FALSE,
        TRUE ~ low_support
      ),
      mask_reason = dplyr::if_else(tissue == "body", NA_character_, mask_reason)
    )
}

effect_dendrograms <- function(heatmap_df, lim, body_label = "Body") {
  d <- heatmap_df |>
    dplyr::filter(tissue != "body") |>
    dplyr::mutate(
      effect_clipped = pmax(pmin(effect, lim), -lim),
      tissue_short = short_tissue(tissue),
      cell_type = short_cell(L3)
    )
  mat <- d |>
    dplyr::select(tissue_short, cell_type, effect_clipped) |>
    tidyr::pivot_wider(names_from = cell_type, values_from = effect_clipped) |>
    tibble::column_to_rownames("tissue_short") |>
    as.matrix()
  list(
    rows = as.dendrogram(hclust(dist(mat), method = "complete")),
    columns = as.dendrogram(hclust(dist(t(mat)), method = "complete")),
    matrix = mat
  )
}

# Sex-group coverage for Figure 5 heatmaps (positive donors by male/female).
# Analogous to age-group coverage used in Figure 2 Panel E, but groups are sex.
prepare_sex_coverage_counts <- function(count_data, donor_map, drop_L3 = "cytotoxic",
                                        sexes = c("female", "male"), decades = 1:10) {
  count_data |>
    dplyr::left_join(donor_map, by = "sample_id") |>
    dplyr::mutate(
      decade = as.integer(as.character(age_decade)),
      donor_key = donor_key_from(dataset_id___altered, donor_id),
      positive = n > 0,
      sex = as.character(sex)
    ) |>
    dplyr::filter(
      sex %in% sexes,
      decade %in% as.integer(decades),
      !L3 %in% drop_L3
    ) |>
    dplyr::mutate(sex = factor(sex, sexes))
}

build_tissue_celltype_sex_coverage <- function(counts) {
  elig <- counts |>
    dplyr::distinct(tissue_groups, sex, sample_id, donor_key, dataset_id___altered, decade)

  tissue_sex <- elig |>
    dplyr::group_by(tissue_groups, sex) |>
    dplyr::summarise(
      n_eligible_donors = dplyr::n_distinct(donor_key),
      n_eligible_samples = dplyr::n_distinct(sample_id),
      n_datasets = dplyr::n_distinct(dataset_id___altered),
      n_decades = dplyr::n_distinct(decade),
      .groups = "drop"
    )

  pos <- counts |>
    dplyr::group_by(tissue_groups, L3, sex) |>
    dplyr::summarise(
      n_positive_donors = dplyr::n_distinct(donor_key[positive]),
      n_positive_samples = dplyr::n_distinct(sample_id[positive]),
      n_cells = sum(n),
      n_datasets_positive = dplyr::n_distinct(dataset_id___altered[positive]),
      .groups = "drop"
    )

  sexes <- levels(counts$sex)
  if (is.null(sexes) || !length(sexes)) sexes <- sort(unique(as.character(counts$sex)))

  counts |>
    dplyr::distinct(tissue_groups, L3) |>
    tidyr::crossing(sex = factor(sexes, sexes)) |>
    dplyr::left_join(tissue_sex, by = c("tissue_groups", "sex")) |>
    dplyr::left_join(pos, by = c("tissue_groups", "L3", "sex")) |>
    dplyr::mutate(
      dplyr::across(
        c(n_eligible_donors, n_eligible_samples, n_datasets, n_decades,
          n_positive_donors, n_positive_samples, n_cells, n_datasets_positive),
        ~ tidyr::replace_na(.x, 0L)
      )
    )
}

# Wide tissue × cell-type table for sex-based masking.
# Aliases female→early and male→late so apply_representation_mask / heatmap_with_mask reuse.
coverage_wide_for_heatmap_by_sex <- function(cov_long, heatmap_df) {
  tissues <- unique(heatmap_df$tissue[heatmap_df$tissue != "body"])
  cells <- unique(heatmap_df$L3)
  wide <- cov_long |>
    dplyr::filter(tissue_groups %in% tissues, L3 %in% cells) |>
    tidyr::pivot_wider(
      id_cols = c(tissue_groups, L3),
      names_from = sex,
      values_from = c(
        n_eligible_donors, n_positive_donors, n_eligible_samples, n_positive_samples,
        n_cells, n_datasets, n_datasets_positive, n_decades
      )
    ) |>
    dplyr::mutate(
      n_eligible_donors_early = n_eligible_donors_female,
      n_eligible_donors_late = n_eligible_donors_male,
      n_positive_donors_early = n_positive_donors_female,
      n_positive_donors_late = n_positive_donors_male,
      n_eligible_samples_early = n_eligible_samples_female,
      n_eligible_samples_late = n_eligible_samples_male,
      n_positive_samples_early = n_positive_samples_female,
      n_positive_samples_late = n_positive_samples_male,
      min_eligible = pmin(n_eligible_donors_female, n_eligible_donors_male),
      max_eligible = pmax(n_eligible_donors_female, n_eligible_donors_male),
      min_positive = pmin(n_positive_donors_female, n_positive_donors_male),
      max_positive = pmax(n_positive_donors_female, n_positive_donors_male),
      min_samples_per_dataset = NA_real_,
      min_donors_per_dataset = NA_real_,
      min_decades = pmin(n_decades_female, n_decades_male),
      n_datasets_both_age_groups = 0L,
      n_age_overlapping_datasets = 0L
    ) |>
    dplyr::rename(tissue = tissue_groups)

  heatmap_df |>
    dplyr::filter(tissue != "body") |>
    dplyr::select(tissue, L3, effect, lower, upper, FDR, rhat, ess_bulk) |>
    dplyr::left_join(wide, by = c("tissue", "L3")) |>
    dplyr::mutate(
      effect_original = effect,
      FDR_original = FDR,
      significant = !is.na(FDR) & FDR < 0.05,
      direction = dplyr::case_when(
        !significant ~ "ns",
        effect > 0 ~ "increase",
        TRUE ~ "decrease"
      ),
      dplyr::across(
        c(min_eligible, min_positive, max_positive, min_decades,
          n_positive_donors_early, n_positive_donors_late,
          n_eligible_donors_early, n_eligible_donors_late,
          n_age_overlapping_datasets),
        ~ tidyr::replace_na(.x, 0L)
      )
    )
}
