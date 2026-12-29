# Donor age preparation used by the major-revision composition reports.
# Continuous ages and donor identifiers come from public cellNexus metadata.

prepare_tissue_donor_ages <- function(count_data, donor_map, ages_by_sample,
                                      decade_max = 10L) {
  st <- count_data |>
    dplyr::distinct(sample_id, tissue_groups, age_decade, sex, dataset_id___altered) |>
    dplyr::left_join(donor_map, by = "sample_id") |>
    dplyr::left_join(ages_by_sample, by = "sample_id") |>
    dplyr::mutate(
      decade = as.integer(as.character(age_decade)),
      donor_key = donor_key_from(dataset_id___altered, donor_id)
    )

  excluded_invalid_decade <- st |>
    dplyr::filter(is.na(decade) | decade < 1L | decade > decade_max)
  st <- st |> dplyr::filter(!is.na(decade), decade >= 1L, decade <= decade_max)

  donor_sample <- st |>
    dplyr::group_by(tissue_groups, donor_key, donor_id, dataset_id___altered) |>
    dplyr::summarise(
      n_samples = dplyr::n(),
      decades = paste(sort(unique(decade)), collapse = ","),
      n_decades = dplyr::n_distinct(decade),
      sexes = paste(sort(unique(sex)), collapse = ","),
      age_years_min = suppressWarnings(min(age_years, na.rm = TRUE)),
      age_years_max = suppressWarnings(max(age_years, na.rm = TRUE)),
      age_years_mean = mean(age_years, na.rm = TRUE),
      n_age_missing = sum(is.na(age_years)),
      decade_mode = as.integer(names(sort(table(decade), decreasing = TRUE))[1]),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      age_years_min = ifelse(is.finite(age_years_min), age_years_min, NA_real_),
      age_years_max = ifelse(is.finite(age_years_max), age_years_max, NA_real_),
      age_conflict = !is.na(age_years_min) & !is.na(age_years_max) &
        (age_years_max - age_years_min) > 1e-6,
      decade_conflict = n_decades > 1L
    )

  donors <- donor_sample |>
    dplyr::mutate(
      age_years = age_years_mean,
      decade = decade_mode
    )

  list(
    sample_table = st,
    donor_table = donors,
    excluded_invalid_decade = excluded_invalid_decade,
    n_age_missing_samples = sum(is.na(st$age_years)),
    n_age_missing_donors = sum(is.na(donors$age_years)),
    n_age_conflict_donors = sum(donors$age_conflict, na.rm = TRUE),
    n_decade_conflict_donors = sum(donors$decade_conflict, na.rm = TRUE)
  )
}

fig2_tissue_eligibility <- function(donor_prep, min_donors = 10L, min_balance = 0.30,
                                    earlier = 1:5, later = 6:10) {
  donor_age <- donor_prep$donor_table |>
    dplyr::mutate(
      age_group = dplyr::case_when(
        decade %in% earlier ~ "earlier",
        decade %in% later ~ "later",
        TRUE ~ NA_character_
      )
    )
  tissues <- sort(unique(as.character(donor_prep$sample_table$tissue_groups)))
  donor_age |>
    dplyr::filter(!is.na(age_group)) |>
    dplyr::count(tissue = tissue_groups, age_group) |>
    tidyr::complete(tissue = tissues, age_group = c("earlier", "later"), fill = list(n = 0L)) |>
    tidyr::pivot_wider(names_from = age_group, values_from = n) |>
    dplyr::mutate(
      min_group = pmin(earlier, later),
      balance = ifelse((earlier + later) > 0, min_group / (earlier + later), 0),
      eligible = min_group >= min_donors & balance >= min_balance
    )
}
