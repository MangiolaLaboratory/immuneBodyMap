# Figure 5 SI inputs, rebuilt from the fitted sccomp models when the local
# cache or Figure 5 source tables are absent.

ensure_fig5_si_inputs <- function(cache_dir, fig_dir, model_interaction, model_random_effect,
                                  seed = 42L) {
  source_dir <- file.path(fig_dir, "source_data")
  dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  INT <- run_model_stages(
    model_interaction,
    list(
      meta = int_stage_meta,
      sex_tissue_change = f5_stage_tissue("change"),
      sex_tissue_midlife = f5_stage_tissue("midlife"),
      sex_pred_eth_na = f5_stage_pred_all
    ),
    cache_dir, seed,
    stage_files = c(
      meta = "meta.rds",
      sex_tissue_change = paste0("sex_tissue_change_", age_tag, ".rds"),
      sex_tissue_midlife = paste0("sex_tissue_midlife_", mid_tag, ".rds"),
      sex_pred_eth_na = "sex_pred_eth_na_all.rds"
    )
  )
  RE <- run_model_stages(
    model_random_effect,
    list(
      meta = re_stage_meta,
      sex_gap_test = f5_stage_body_gap(),
      sex_body_midlife = f5_stage_body("midlife")
    ),
    cache_dir, seed,
    stage_files = c(
      meta = "meta.rds",
      sex_gap_test = paste0("sex_gap_test_", age_tag, ".rds"),
      sex_body_midlife = paste0("sex_body_midlife_", mid_tag, ".rds")
    )
  )

  count_data_int <- load_interaction_count_data(model_interaction, cache_dir)
  donor_map <- load_sample_donor_map(cache_dir, sample_ids = count_data_int$sample_id)
  ages_by_sample <- sample_age_years(
    unique(count_data_int$sample_id),
    cache_path = file.path(cache_dir, "sample_age_years_hca_2024_2025.rds")
  )
  donor_prep <- prepare_tissue_donor_ages(
    count_data_int, donor_map, ages_by_sample, decade_max = max(valid_decades)
  )
  donor_age <- donor_prep$donor_table |>
    dplyr::mutate(
      age_group = dplyr::case_when(
        decade %in% earlier_decades ~ "earlier",
        decade %in% later_decades ~ "later",
        TRUE ~ NA_character_
      )
    )
  all_tissues <- sort(unique(as.character(INT$meta$sample_table$tissue_groups)))
  sex_donor_counts <- donor_age |>
    dplyr::filter(!is.na(age_group), sexes %in% F5_SEXES) |>
    dplyr::group_by(tissue = tissue_groups, sex = sexes) |>
    dplyr::summarise(n_donors = dplyr::n_distinct(donor_key), .groups = "drop") |>
    tidyr::pivot_wider(names_from = sex, values_from = n_donors, values_fill = 0L)
  if (!"female" %in% names(sex_donor_counts)) sex_donor_counts$female <- 0L
  if (!"male" %in% names(sex_donor_counts)) sex_donor_counts$male <- 0L

  tissue_eligibility <- donor_age |>
    dplyr::filter(!is.na(age_group)) |>
    dplyr::count(tissue = tissue_groups, age_group) |>
    tidyr::complete(tissue = all_tissues, age_group = c("earlier", "later"), fill = list(n = 0L)) |>
    tidyr::pivot_wider(names_from = age_group, values_from = n) |>
    dplyr::transmute(
      tissue,
      n_donors_early = as.integer(earlier),
      n_donors_late = as.integer(later),
      min_group_donors = pmin(n_donors_early, n_donors_late),
      min_group_proportion = min_group_donors / (n_donors_early + n_donors_late),
      pass_fig2_age = min_group_donors >= 10L & min_group_proportion >= 0.30
    ) |>
    dplyr::left_join(
      sex_donor_counts |>
        dplyr::transmute(
          tissue,
          n_female = female,
          n_male = male,
          pass_sex_donors = female >= 10L & male >= 10L
        ),
      by = "tissue"
    ) |>
    dplyr::mutate(
      n_female = tidyr::replace_na(n_female, 0L),
      n_male = tidyr::replace_na(n_male, 0L),
      pass_sex_donors = tidyr::replace_na(pass_sex_donors, FALSE),
      eligible = pass_fig2_age & pass_sex_donors
    )
  fig5_tissues <- tissue_eligibility$tissue[tissue_eligibility$eligible]
  stopifnot(length(fig5_tissues) == 15L)

  heat_df <- function(body_stats, tissue_stats) {
    dplyr::bind_rows(
      body_stats |>
        dplyr::transmute(tissue = "body", L3, effect, lower, upper, FDR, rhat, ess_bulk),
      tissue_stats |>
        dplyr::filter(tissue %in% fig5_tissues) |>
        dplyr::transmute(tissue, L3, effect, lower, upper, FDR, rhat, ess_bulk)
    ) |>
      dplyr::filter(L3 != "cytotoxic")
  }
  heat_C2 <- heat_df(RE$sex_gap_test$stats, INT$sex_tissue_change$stats)
  heat_C3 <- heat_df(RE$sex_body_midlife$stats, INT$sex_tissue_midlife$stats)

  utils::write.csv(tibble::tibble(tissue = fig5_tissues),
                   file.path(source_dir, "Fig5_display_tissue_roster.csv"), row.names = FALSE)
  utils::write.csv(heat_C2, file.path(source_dir, "Fig5C2_heatmap_effects.csv"), row.names = FALSE)
  utils::write.csv(heat_C3, file.path(source_dir, "Fig5C3_heatmap_effects.csv"), row.names = FALSE)

  list(
    fig5_tissues = fig5_tissues,
    heat_C2 = heat_C2,
    heat_C3 = heat_C3,
    pred_all = INT$sex_pred_eth_na,
    pred_rds = file.path(model_cache_dir(cache_dir, model_interaction), "sex_pred_eth_na_all.rds")
  )
}
