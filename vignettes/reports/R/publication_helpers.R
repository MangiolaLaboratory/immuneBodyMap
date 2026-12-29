# Shared helpers for the major-revision figure reports.
#
# Two fitted sccomp models drive every panel:
#   * the interaction model (~ age_decade * sex * tissue_groups + ...), used for
#     every tissue-level quantity;
#   * the regular random-effect model (~ age_decade * sex + ... +
#     (age_decade * sex | tissue_groups)), used for every body-level quantity.
# Results are cached per model under <cache_dir>/<model_tag>/<stage>.rds.
# The tag uses the model filename and size, so a downloaded copy of the same
# fitted object reuses a local cache without depending on the original path.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(purrr); library(stringr); library(glue)
})

# -----------------------------------------------------------------------------
# sccomp build and caching
# -----------------------------------------------------------------------------

use_publication_sccomp <- function(model_cache, stan_output) {
  if (!requireNamespace("sccomp", quietly = TRUE)) {
    stop("Package sccomp is required. Install the version used for the deposited fits.", call. = FALSE)
  }
  suppressPackageStartupMessages(library(sccomp))
  dir.create(model_cache, recursive = TRUE, showWarnings = FALSE)
  dir.create(stan_output, recursive = TRUE, showWarnings = FALSE)
  ns <- asNamespace("sccomp")
  if (exists("sccomp_stan_models_cache_dir", envir = ns, inherits = FALSE)) {
    unlockBinding("sccomp_stan_models_cache_dir", ns)
    assign("sccomp_stan_models_cache_dir", model_cache, envir = ns)
    lockBinding("sccomp_stan_models_cache_dir", ns)
  }
  options(cmdstanr_output_dir = stan_output)
  sha <- packageDescription("sccomp")$RemoteSha
  list(
    version = as.character(packageVersion("sccomp")),
    sha = if (is.null(sha) || !nzchar(sha)) "installed" else sha,
    path = find.package("sccomp"),
    model_cache = model_cache
  )
}

model_tag <- function(path) {
  info <- file.info(path)
  key <- digest::digest(list(basename(path), info$size))
  paste(sub("\\.rds$", "", basename(path)), substr(key, 1, 8), sep = "__")
}

path_sccomp_model <- function(filename) {
  path_sccomp_estimates(filename)
}

path_report_dir <- function() {
  input <- tryCatch(knitr::current_input(dir = TRUE), error = function(e) NA_character_)
  if (length(input) == 1L && !is.na(input) && nzchar(input)) {
    return(dirname(normalizePath(input, winslash = "/", mustWork = FALSE)))
  }
  candidates <- c(
    getwd(),
    file.path(publication_repo_root(), "vignettes", "reports")
  )
  hit <- candidates[file.exists(file.path(candidates, "R", "publication_helpers.R"))][1]
  if (!is.na(hit)) {
    return(normalizePath(hit, winslash = "/", mustWork = FALSE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

path_report_pdf_dir <- function(pdf_dir = "figure_pdf") {
  if (grepl("^(/|[A-Za-z]:)", pdf_dir)) return(pdf_dir)
  file.path(path_report_dir(), pdf_dir)
}

model_cache_dir <- function(cache_dir, path) file.path(cache_dir, model_tag(path))

# Fit-level quantities every stage needs.
model_context <- function(est) {
  fit <- attr(est, "fit")
  mi <- attr(est, "model_input")
  cd <- as_tibble(attr(est, "count_data"))
  sample_cols <- intersect(c("sample_id", "age_decade", "sex", "ethnicity_groups_imputed",
                             "assay_groups___altered", "dataset_id___altered", "tissue_groups"), colnames(cd))
  st <- cd |> distinct(across(all_of(sample_cols)))
  stopifnot(!anyDuplicated(st$sample_id))
  md <- fit$metadata()
  list(cd = cd, st = st, X_cols = colnames(mi$X), n_ct = ncol(mi$y), cell_types = colnames(mi$y),
       iter_sampling = md$iter_sampling, chains = length(md$id),
       formula_composition = paste(deparse(attr(est, "formula_composition"), width.cutoff = 500), collapse = " "),
       age_levels = levels(factor(cd$age_decade)))
}

# Recent sccomp count_data keeps age_decade but drops age_days. Recover age in years
# from cellNexus HCA cell tables by sample_id (one age per sample).
publication_cellnexus_cache <- function() {
  cache_dir <- Sys.getenv(
    "CELLNEXUS_CACHE_DIR",
    unset = file.path(publication_data_root(), "processed", "cellNexus_cache")
  )
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  cache_dir
}

sample_age_years <- function(sample_ids,
                             cache_path = NULL,
                             cache_directory = NULL) {
  sample_ids <- unique(as.character(sample_ids))
  if (!is.null(cache_path) && file.exists(cache_path)) {
    ages <- readRDS(cache_path)
  } else {
    if (!requireNamespace("cellNexus", quietly = TRUE)) {
      stop("Package cellNexus is required to join sample ages.", call. = FALSE)
    }
    if (is.null(cache_directory) || !nzchar(cache_directory)) {
      cache_directory <- publication_cellnexus_cache()
    }
    meta <- cellNexus::get_metadata(
      cellNexus::get_metadata_url(c("hca_2024", "hca_2025")),
      cache_directory = cache_directory)
    ages <- meta |>
      dplyr::select(sample_id, age_days) |>
      dplyr::distinct() |>
      dplyr::collect() |>
      dplyr::mutate(age_years = age_days / 365)
    stopifnot(!anyDuplicated(ages$sample_id))
    if (!is.null(cache_path)) {
      dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
      saveRDS(ages, cache_path)
    }
  }
  out <- tibble(sample_id = sample_ids) |>
    dplyr::left_join(ages |> dplyr::select(sample_id, age_days, age_years), by = "sample_id")
  miss <- sum(is.na(out$age_years))
  if (miss) stop(miss, " of ", length(sample_ids), " sample_id(s) missing age in cellNexus metadata.")
  out
}

# Age-group definitions for body / tissue / lineage contrasts.
# Legacy (Fig2.qmd): decade 5 sits in the later group. V2 (Fig2_v2_age50.qmd):
# decade 5 sits in the earlier group. Reference decade coding in the fitted
# models stays at 5 in both cases.
EARLIER_DECADES_LEGACY <- 1:4
LATER_DECADES_LEGACY <- 5:10
AGE_GROUPS_LEGACY <- list(earlier = EARLIER_DECADES_LEGACY, later = LATER_DECADES_LEGACY,
                          reference = 5L, lineage_old_from = 5L)
EARLIER_DECADES_V2 <- 1:5
LATER_DECADES_V2 <- 6:10
AGE_GROUPS_V2 <- list(earlier = EARLIER_DECADES_V2, later = LATER_DECADES_V2,
                      reference = 5L, lineage_old_from = 6L)

# Cache-filename tag encoding earlier/later decade sets, e.g. E12345_L678910.
age_group_tag <- function(earlier, later) {
  paste0("E", paste(earlier, collapse = ""), "_L", paste(later, collapse = ""))
}

# Run the named stages of one model, computing only the stages without a cache.
# Each stage is function(est, ctx) returning an R object. By default the cache
# file is <stage>.rds; pass stage_files (named character, values ending in .rds
# or bare basenames) to use contrast-aware names while keeping list names stable.
run_model_stages <- function(model_path, stages, cache_dir, seed = 42L, stage_files = NULL) {
  out <- model_cache_dir(cache_dir, model_path)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (is.null(stage_files)) {
    stage_files <- set_names(paste0(names(stages), ".rds"), names(stages))
  } else {
    stopifnot(all(names(stages) %in% names(stage_files)))
    stage_files <- stage_files[names(stages)]
    stage_files <- ifelse(grepl("\\.rds$", stage_files), stage_files, paste0(stage_files, ".rds"))
    stage_files <- set_names(stage_files, names(stages))
  }
  files <- set_names(file.path(out, stage_files), names(stages))
  missing <- names(files)[!file.exists(files)]
  if (length(missing)) {
    message("Loading ", basename(model_path), " to compute: ", paste(missing, collapse = ", "))
    t_start <- Sys.time()
    # sccomp_predict() leaves its CmdStan CSVs behind (gigabytes for large grids).
    on.exit({
      csv <- list.files(getOption("cmdstanr_output_dir", tempdir()), pattern = "\\.csv$", full.names = TRUE)
      unlink(csv[file.mtime(csv) >= t_start])
    }, add = TRUE)
    est <- readRDS(model_path)
    ctx <- model_context(est)
    ctx$seed <- seed
    for (s in missing) {
      t0 <- Sys.time()
      res <- stages[[s]](est, ctx)
      saveRDS(res, files[[s]])
      message("  ", s, " -> ", basename(files[[s]]), " in ", format(Sys.time() - t0, digits = 3))
    }
    rm(est); invisible(gc())
  }
  map(files, readRDS)
}

# -----------------------------------------------------------------------------
# Contrast statistics (identical convention for both models)
# -----------------------------------------------------------------------------
cummean <- function(x) cumsum(x) / seq_along(x)

# Posterior summaries per cell type and contrast; pH0 and FDR follow sccomp
# (threshold on the unconstrained scale; FDR within a contrast across cell types).
summarise_contrast_draws <- function(draws, threshold = 0.1, fpr = 0.05) {
  draws |>
    group_by(L3, parameter) |>
    summarise(
      effect = mean(.value),
      effect_median = median(.value),
      effect_sd = sd(.value),
      lower = quantile(.value, fpr / 2),
      upper = quantile(.value, 1 - fpr / 2),
      pH0 = 1 - max(sum(.value > threshold), sum(.value < -threshold)) / n(),
      n_draws = n(),
      .groups = "drop") |>
    group_by(parameter) |>
    mutate(FDR = { o <- order(pH0); f <- numeric(length(pH0)); f[o] <- cummean(pH0[o]); f }) |>
    ungroup()
}

contrast_rhat <- function(draws) {
  by_chain <- function(v, ch, it) { o <- order(ch, it); matrix(v[o], ncol = length(unique(ch))) }
  draws |>
    mutate(.chain = as.integer(.chain), .iteration = as.integer(.iteration)) |>
    group_by(L3, parameter) |>
    summarise(rhat = posterior::rhat(by_chain(.value, .chain, .iteration)),
              ess_bulk = posterior::ess_bulk(by_chain(.value, .chain, .iteration)), .groups = "drop")
}

contrast_draws <- function(est, contrasts) {
  as_tibble(sccomp:::get_abundance_contrast_draws(est, unname(contrasts))) |>
    mutate(parameter = as.character(parameter))
}

bt <- function(x) sprintf("`%s`", x)

# -----------------------------------------------------------------------------
# Random-effect model: body-level age contrast
# -----------------------------------------------------------------------------
# Sex-averaged body-level age effect of decade d (female reference): the mean of the
# female (b_d) and male (b_d + b_d:male) effects; decade 5 is the reference and is 0.
sex_avg_age_term <- function(d, X_cols) {
  if (d == 5) return("0")
  terms <- paste0("age_decade", d, c("", ":sexmale"))
  miss <- setdiff(terms, X_cols)
  if (length(miss)) stop("Body age coefficients missing: ", paste(miss, collapse = ", "))
  sprintf("(%s + %s / 2)", bt(terms[1]), bt(terms[2]))
}

# Later minus earlier mean of sex-averaged decade effects; decade 5 is always 0.
# Defaults preserve the legacy Fig2 contrast (1-4 vs 5-10). Pass earlier = 1:5,
# later = 6:10 for the age50 revision (decade 5 in the earlier denominator).
body_age_contrast <- function(X_cols, early = EARLIER_DECADES_LEGACY, late = LATER_DECADES_LEGACY) {
  side <- function(d) sprintf("(%s)/%d", paste(vapply(d, sex_avg_age_term, "", X_cols = X_cols), collapse = " + "), length(d))
  paste(side(late), "-", side(early))
}

re_stage_meta <- function(est, ctx) {
  list(sample_table = ctx$st, n_cells_total = sum(ctx$cd$n), formula_composition = ctx$formula_composition,
       iter_sampling = ctx$iter_sampling, chains = ctx$chains)
}

re_stage_body_test <- function(est, ctx, earlier = EARLIER_DECADES_LEGACY, later = LATER_DECADES_LEGACY) {
  k <- body_age_contrast(ctx$X_cols, early = earlier, late = later)
  dr <- contrast_draws(est, k)
  stats <- summarise_contrast_draws(dr) |> left_join(contrast_rhat(dr), by = c("L3", "parameter"))
  list(contrast = k, earlier = earlier, later = later,
       stats = stats |> select(-parameter))
}

f_body <- ~ age_decade * sex + ethnicity_groups_imputed

predict_draws <- function(est, formula, grid, draws, seed) {
  set.seed(seed)
  as_tibble(sccomp_predict(est, formula_composition = formula, new_data = grid,
                           number_of_draws = draws, mcmc_seed = seed, summary_instead_of_draws = FALSE))
}

check_closure <- function(p, n_ct) {
  clos <- p |> summarise(s = sum(proportion), n = n(), .by = c(sample_id, .draw))
  stopifnot(all(is.finite(p$proportion)), all(clos$n == n_ct), max(abs(clos$s - 1)) < 1e-6)
  invisible(p)
}

# Body-level proportion per decade (sex and ethnicity averaged): the box plots.
re_stage_body_pred <- function(est, ctx, n_draws = 100L) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- ctx$st |> distinct(age_decade) |>
    mutate(decade = as.integer(as.character(age_decade))) |> arrange(decade) |>
    mutate(sex = NA, ethnicity_groups_imputed = NA, sample_id = paste0("body_decade_", decade)) |>
    select(-decade)
  p <- predict_draws(est, f_body, grid, n, ctx$seed) |> check_closure(ctx$n_ct)
  p |> transmute(decade = as.integer(as.character(age_decade)), L3, .draw, proportion)
}

# Per-sample body-level predictions at each sample's own age, sex and ethnicity: the dots.
re_stage_body_dots <- function(est, ctx, n_draws = 100L) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- ctx$st |> select(sample_id, age_decade, sex, ethnicity_groups_imputed)
  p <- predict_draws(est, f_body, grid, n, ctx$seed) |> check_closure(ctx$n_ct)
  p |> group_by(sample_id, L3) |> summarise(proportion = mean(proportion), .groups = "drop") |>
    left_join(ctx$st |> transmute(sample_id, decade = as.integer(as.character(age_decade)), sex, tissue_groups), by = "sample_id")
}

# Sample-level proportions with every effect except those in f_body removed
# (keeps age_decade * sex + ethnicity; removes assay, dataset, tissue REs).
re_stage_body_adjusted <- function(est, ctx) {
  adj <- as_tibble(sccomp_remove_unwanted_effects(est, formula_composition_keep = f_body, cores = 4))
  adj |> select(sample_id, L3, adjusted_proportion) |>
    left_join(ctx$st |> transmute(sample_id, decade = as.integer(as.character(age_decade)), sex, tissue_groups), by = "sample_id")
}

# -----------------------------------------------------------------------------
# Interaction model: tissue-level contrasts and predictions
# -----------------------------------------------------------------------------
# Age-dependent part of the linear predictor for tissue t, decade d and sex s
# (reference levels: decade 5, female, adipose tissue):
#   b_d + b_d:t + [s = male] (b_d:male + b_d:male:t)
# Every tissue x decade x sex cell has its own column, so cells without samples are
# prior-only: each sex-specific contrast averages over that sex's observed decades.
REF_TISSUE <- "adipose tissue"
REF_SEX <- "female"
SEXES <- c("female", "male")

observed_cells <- function(st) {
  st |> mutate(decade = as.integer(as.character(age_decade))) |>
    count(tissue_groups, decade, sex, name = "n_samples")
}

age_terms <- function(t, d, s, X_cols) {
  if (d == 5) return(character())
  a <- paste0("age_decade", d); tt <- paste0("tissue_groups", t); ss <- paste0("sex", s)
  terms <- c(a, if (t != REF_TISSUE) paste0(a, ":", tt),
             if (s != REF_SEX) paste0(a, ":", ss),
             if (s != REF_SEX && t != REF_TISSUE) paste0(a, ":", ss, ":", tt))
  miss <- setdiff(terms, X_cols)
  if (length(miss)) stop("Design column missing: ", paste(miss, collapse = ", "))
  terms
}

mean_side <- function(t, decades, s, X_cols) {
  parts <- vapply(decades, function(d) {
    x <- age_terms(t, d, s, X_cols)
    if (length(x)) paste0("(", paste(bt(x), collapse = " + "), ")") else "0"
  }, character(1))
  sprintf("(%s)/%d", paste(parts, collapse = " + "), length(decades))
}

# Later minus earlier mean over the decades observed for that sex and tissue.
# Defaults preserve legacy 1-4 vs 5-10; pass earlier = 1:5, later = 6:10 for age50.
sex_tissue_contrast <- function(t, s, observed, X_cols,
                                earlier = EARLIER_DECADES_LEGACY,
                                later = LATER_DECADES_LEGACY) {
  late <- sort(intersect(observed, later)); early <- sort(intersect(observed, earlier))
  if (!length(late) || !length(early)) return(NA_character_)
  paste(mean_side(t, late, s, X_cols), "-", mean_side(t, early, s, X_cols))
}

int_stage_meta <- function(est, ctx) {
  list(sample_table = ctx$st, cells = observed_cells(ctx$st),
       cells_by_L3 = ctx$cd |> group_by(L3) |> summarise(n_cells = sum(n), n_samples = sum(n > 0), .groups = "drop"),
       cells_by_tissue = ctx$cd |> group_by(tissue_groups) |>
         summarise(n_cells = sum(n), n_samples = n_distinct(sample_id), .groups = "drop"),
       formula_composition = ctx$formula_composition, iter_sampling = ctx$iter_sampling, chains = ctx$chains)
}

# Population tissue age trend per draw: mean of the sexes that are testable for that
# tissue (both sides of the age split). If both female and male are testable,
# P_t = (C_t,female + C_t,male) / 2; if only one sex is (gender-specific tissue),
# that sex's contrast is the population trend. Female and male trends are kept
# for reference.
int_stage_tissue_test <- function(est, ctx,
                                  earlier = EARLIER_DECADES_LEGACY,
                                  later = LATER_DECADES_LEGACY) {
  cells <- observed_cells(ctx$st)
  obs <- function(t, s) cells |> filter(tissue_groups == t, sex == s, decade <= 10) |> pull(decade) |> sort()
  defs <- expand_grid(tissue = sort(unique(ctx$st$tissue_groups)), sex = SEXES) |>
    mutate(decades = map2(tissue, sex, obs),
           decades_early = map_chr(decades, ~ paste(intersect(.x, earlier), collapse = ",")),
           decades_late = map_chr(decades, ~ paste(intersect(.x, later), collapse = ",")),
           contrast = pmap_chr(list(tissue, sex, decades), sex_tissue_contrast,
                               X_cols = ctx$X_cols, earlier = earlier, later = later)) |>
    select(-decades)
  testable <- defs |> filter(!is.na(contrast))
  dr <- contrast_draws(est, testable$contrast) |>
    left_join(testable |> select(parameter = contrast, tissue, sex), by = "parameter")
  stopifnot(!anyNA(dr$tissue))
  keys <- c("L3", ".chain", ".iteration", ".draw")
  base <- dr |> select(all_of(keys), tissue, sex, .value)
  pop_tissues <- testable |> distinct(tissue) |> pull(tissue) |> sort()
  pop <- base |> filter(tissue %in% pop_tissues) |>
    group_by(across(all_of(keys)), tissue) |> summarise(.value = mean(.value), .groups = "drop") |>
    mutate(sex = "population")
  all_draws <- bind_rows(base, pop) |> mutate(parameter = paste(sex, tissue, sep = "__"))
  stats <- summarise_contrast_draws(all_draws) |>
    left_join(contrast_rhat(all_draws), by = c("L3", "parameter")) |>
    separate_wider_delim(parameter, "__", names = c("sex", "tissue"))
  list(defs = defs, tissues_population = pop_tissues, stats = stats,
       earlier = earlier, later = later)
}

f_int_pred <- ~ age_decade * sex * tissue_groups + ethnicity_groups_imputed + assay_groups___altered

# Sex-averaged tissue x decade proportions: predictions for every observed tissue x
# decade x sex cell (ethnicity and assay averaged), then the mean of the female and
# male predictions where both sexes are observed, otherwise the observed sex.
int_stage_tissue_pred <- function(est, ctx, n_draws = 500L) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- observed_cells(ctx$st) |> filter(sex %in% SEXES) |>
    arrange(tissue_groups, decade, sex) |>
    mutate(age_decade = factor(as.character(decade), levels = ctx$age_levels),
           ethnicity_groups_imputed = NA, assay_groups___altered = NA,
           sample_id = paste0("cell_", row_number()))
  p <- predict_draws(est, f_int_pred, grid |> select(sample_id, tissue_groups, age_decade, sex,
                                                     ethnicity_groups_imputed, assay_groups___altered), n, ctx$seed)
  check_closure(p, ctx$n_ct)
  ta <- p |> mutate(decade = as.integer(as.character(age_decade))) |>
    group_by(tissue_groups, decade, L3, .draw) |>
    summarise(proportion = mean(proportion), n_sexes = n(), .groups = "drop")
  ta |> group_by(tissue_groups, decade, L3, n_sexes) |>
    summarise(mean = mean(proportion), lower = quantile(proportion, 0.025), upper = quantile(proportion, 0.975),
              n_draws = n(), .groups = "drop") |>
    left_join(grid |> group_by(tissue_groups, decade) |> summarise(n_samples = sum(n_samples), .groups = "drop"),
              by = c("tissue_groups", "decade"))
}

# Myeloid vs lymphoid age shift per tissue (Figure 2 anatogram).
# One row per observed tissue x decade from count_data with sex and
# ethnicity set to NA (sccomp averages over their levels), the interaction model's fixed
# counterpart of the publication formula, lineages summed per draw, observed decades
# averaged within young (< old_from) and old (>= old_from).
# Legacy: old_from = 5 (decade 5 in old). Age50: old_from = 6 (decade 5 in young).
# Unlike coefficient contrasts, predicted proportions at decade 5 are not zero.
# Observed decades beyond 10 are retained here (coefficient contrasts use decade <= 10).
L3_MYELOID <- c("cd14 mono", "cd16 mono", "cdc", "pdc", "granulocyte", "macrophage", "mast")
f_int_anatogram <- ~ age_decade * sex * tissue_groups + ethnicity_groups_imputed

int_stage_lineage_shift <- function(est, ctx, n_draws = 500L, old_from = 5L) {
  n <- min(n_draws, ctx$iter_sampling)
  new_df <- ctx$cd |> distinct(age_decade, tissue_groups) |> arrange(age_decade) |>
    mutate(sex = NA, ethnicity_groups_imputed = NA, sample_id = paste0("my_sample_", row_number()))
  set.seed(ctx$seed)
  pp <- as_tibble(sccomp_predict(est, formula_composition = f_int_anatogram, new_data = new_df, number_of_draws = n,
                                 mcmc_seed = ctx$seed, summary_instead_of_draws = FALSE, robust = TRUE))
  lin <- pp |>
    mutate(lineage = if_else(L3 %in% L3_MYELOID, "myeloid", "lymphoid"), decade = as.integer(as.character(age_decade))) |>
    group_by(.draw, tissue_groups, decade, lineage) |>
    summarise(proportion = sum(proportion), .groups = "drop")
  draw_effect <- lin |>
    mutate(age_group = if_else(decade < old_from, "young", "old")) |>
    group_by(.draw, tissue_groups, lineage, age_group) |>
    summarise(proportion = mean(proportion), .groups = "drop") |>
    pivot_wider(names_from = age_group, values_from = proportion) |>
    filter(!is.na(old), !is.na(young)) |>
    mutate(effect = old - young)
  lineage_stats <- draw_effect |> group_by(tissue_groups, lineage) |>
    summarise(c_effect = median(effect), .groups = "drop")
  contrast_stats <- draw_effect |> select(.draw, tissue_groups, lineage, effect) |>
    pivot_wider(names_from = lineage, values_from = effect) |>
    mutate(delta = myeloid - lymphoid) |>
    group_by(tissue_groups) |>
    summarise(c_delta = median(delta), delta_lower = quantile(delta, 0.025), delta_upper = quantile(delta, 0.975),
              pH0 = 1 - max(mean(delta > 0), mean(delta < 0)), .groups = "drop") |>
    arrange(pH0) |> mutate(FDR = cummean(pH0))
  decades <- lin |> distinct(tissue_groups, decade) |> group_by(tissue_groups) |>
    summarise(young_decades = paste(sort(decade[decade < old_from]), collapse = ","),
              old_decades = paste(sort(decade[decade >= old_from]), collapse = ","),
              decades_gt_10 = paste(sort(unique(decade[decade > 10])), collapse = ","),
              .groups = "drop")
  list(formula = paste(deparse(f_int_anatogram, width.cutoff = 500), collapse = " "), n_draws = n,
       old_from = old_from,
       lineage_stats = lineage_stats,
       contrast_stats = contrast_stats |> left_join(decades, by = "tissue_groups"))
}

# -----------------------------------------------------------------------------
# Sex differences (Figure 5) — shared stage primitives used by older Fig5 caches.
# Age-50 Fig5.qmd defines its contrast builders inline and does not depend on the
# estimand-specific helpers below.
# -----------------------------------------------------------------------------
SEX_DECADES <- 1:10

# Random-effect model, body level. Change of the male - female gap from earlier
# to later decades: age x sex interaction terms only, decade 5 = 0.
# Defaults preserve the legacy Fig5 contrast (1-4 vs 5-10). Pass earlier = 1:5,
# later = 6:10 for the age50 revision (decade 5 in the earlier denominator).
body_sex_gap_contrast <- function(X_cols, early = 1:4, late = 5:10) {
  miss <- setdiff(paste0("age_decade", setdiff(c(early, late), 5), ":sexmale"), X_cols)
  if (length(miss)) stop("Age x sex columns missing: ", paste(miss, collapse = ", "))
  side <- function(d) sprintf("(%s)/%d", paste(vapply(d, function(x) if (x == 5) "0" else bt(paste0("age_decade", x, ":sexmale")), ""),
                                               collapse = " + "), length(d))
  paste(side(late), "-", side(early))
}

# Random-effect model, body level. Male - female difference averaged over the decades
# 1-10: (1/10) sum_d (b_male + b_d:male), with b_5:male = 0 at the reference decade.
body_sex_diff_contrast <- function(X_cols, decades = SEX_DECADES) {
  miss <- setdiff(c("sexmale", paste0("age_decade", setdiff(decades, 5), ":sexmale")), X_cols)
  if (length(miss)) stop("Sex columns missing: ", paste(miss, collapse = ", "))
  per <- vapply(decades, function(d) paste(bt(c("sexmale", if (d != 5) paste0("age_decade", d, ":sexmale"))), collapse = " + "), "")
  sprintf("(%s) / %d", paste(per, collapse = " + "), length(decades))
}

re_contrast_stage <- function(contrast_fun) {
  function(est, ctx) {
    k <- contrast_fun(ctx$X_cols)
    dr <- contrast_draws(est, k)
    list(contrast = k,
         stats = summarise_contrast_draws(dr) |> left_join(contrast_rhat(dr), by = c("L3", "parameter")) |> select(-parameter))
  }
}
re_stage_sex_gap_test <- re_contrast_stage(body_sex_gap_contrast)
re_stage_sex_body_test <- re_contrast_stage(body_sex_diff_contrast)

# Sample-level proportions with every effect except age, sex and age x sex removed.
re_stage_sex_adjusted <- function(est, ctx) {
  adj <- as_tibble(sccomp_remove_unwanted_effects(est, formula_composition_keep = ~ age_decade * sex, cores = 4))
  adj |> select(sample_id, L3, adjusted_proportion) |>
    left_join(ctx$st |> transmute(sample_id, decade = as.integer(as.character(age_decade)), sex, tissue_groups), by = "sample_id")
}

# Interaction model, tissue level. Male - female difference in tissue t at decade d:
#   b_male + b_male:t + b_d:male + b_d:male:t   (age terms 0 at decade 5)
# identified only where both sexes have samples, so it is averaged over the decades
# 1-10 observed in both sexes in that tissue (at the reference decade 5 the age terms are 0).
sex_diff_contrast <- function(t, decades, X_cols) {
  decs <- sort(decades)
  if (!length(decs)) return(NA_character_)
  per <- vapply(decs, function(d) {
    terms <- c("sexmale", if (t != REF_TISSUE) paste0("sexmale:tissue_groups", t),
               if (d != 5) paste0("age_decade", d, ":sexmale"),
               if (d != 5 && t != REF_TISSUE) paste0("age_decade", d, ":sexmale:tissue_groups", t))
    miss <- setdiff(terms, X_cols)
    if (length(miss)) stop("Design column missing: ", paste(miss, collapse = ", "))
    paste(bt(terms), collapse = " + ")
  }, character(1))
  sprintf("(%s) / %d", paste(per, collapse = " + "), length(decs))
}

int_stage_sex_tissue_test <- function(est, ctx) {
  cells <- observed_cells(ctx$st) |> filter(decade <= 10)
  both <- function(t) {
    f <- cells$decade[cells$tissue_groups == t & cells$sex == "female"]
    m <- cells$decade[cells$tissue_groups == t & cells$sex == "male"]
    sort(intersect(f, m))
  }
  defs <- tibble(tissue = sort(unique(ctx$st$tissue_groups))) |>
    mutate(decades = map(tissue, both),
           decades_both_sexes = map_chr(decades, ~ paste(.x, collapse = ",")),
           decades_used = map_chr(decades, ~ paste(.x, collapse = ",")),
           contrast = map2_chr(tissue, decades, sex_diff_contrast, X_cols = ctx$X_cols)) |>
    select(-decades)
  testable <- defs |> filter(!is.na(contrast))
  dr <- contrast_draws(est, testable$contrast) |>
    left_join(testable |> select(parameter = contrast, tissue), by = "parameter")
  stopifnot(!anyNA(dr$tissue))
  stats <- summarise_contrast_draws(dr) |> left_join(contrast_rhat(dr), by = c("L3", "parameter")) |>
    left_join(testable |> select(parameter = contrast, tissue), by = "parameter") |> select(-parameter)
  list(defs = defs, stats = stats)
}

# Plasma by tissue x decade x sex (Fig5.qmd construction): ethnicity, assay and dataset
# set to NA and the interaction model's fixed age x sex x tissue terms. Fig5.qmd predicts
# every sample, but the prediction depends only on the tissue x decade x sex cell, so one
# row per observed cell gives the same values.
f_int_sex_pred <- ~ age_decade * sex * tissue_groups

# As above with ethnicity in the formula and NA in the grid, so it is averaged over its
# fitted levels instead of held at the reference level.
f_int_sex_pred_eth_na <- ~ age_decade * sex * tissue_groups + ethnicity_groups_imputed

int_stage_plasma_sex_pred_eth_na <- function(est, ctx, n_draws = 500L, cell_type = "plasma") {
  int_stage_plasma_sex_pred(est, ctx, n_draws, cell_type, formula = f_int_sex_pred_eth_na)
}

int_stage_plasma_sex_pred <- function(est, ctx, n_draws = 500L, cell_type = "plasma", formula = f_int_sex_pred) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- observed_cells(ctx$st) |>
    arrange(tissue_groups, decade, sex) |>
    mutate(age_decade = factor(as.character(decade), levels = ctx$age_levels),
           ethnicity_groups_imputed = NA, assay_groups___altered = NA, dataset_id___altered = NA,
           sample_id = paste0("cell_", row_number()))
  set.seed(ctx$seed)
  p <- as_tibble(sccomp_predict(est, formula_composition = formula,
                                new_data = grid |> select(-decade, -n_samples),
                                number_of_draws = n, mcmc_seed = ctx$seed, summary_instead_of_draws = TRUE))
  p |> filter(L3 == cell_type) |>
    select(sample_id, L3, proportion_mean, proportion_lower, proportion_upper) |>
    left_join(grid |> select(sample_id, tissue_groups, decade, sex, n_samples), by = "sample_id") |>
    select(tissue_groups, decade, sex, L3, n_samples, starts_with("proportion")) |>
    mutate(n_draws = n)
}

# -----------------------------------------------------------------------------
# Ageing distances (Figure 4)
# -----------------------------------------------------------------------------
# Random-effect model, body level. Split-at-k contrasts of reports/Fig4.qmd: mean of the
# sex-averaged decade effects above the split minus the mean below it, over decades 1-9,
# with the reference decade 5 entering as 0.
split_at_k_contrasts <- function(X_cols, decades = 1:9) {
  term <- function(d) sex_avg_age_term(d, X_cols)
  k <- seq_len(length(decades) - 1)
  set_names(
    vapply(k, function(i) sprintf("(%s)/%d - (%s)/%d",
                                  paste(vapply(decades[(i + 1):length(decades)], term, ""), collapse = " + "), length(decades) - i,
                                  paste(vapply(decades[1:i], term, ""), collapse = " + "), i), ""),
    paste0("split_at_", decades[k + 1]))
}

re_stage_split_test <- function(est, ctx) {
  k <- split_at_k_contrasts(ctx$X_cols)
  test <- sccomp_test(est, contrasts = k)
  list(contrasts = k,
       stats = as_tibble(as.list(test)[c("L3", "parameter", "c_lower", "c_effect", "c_upper", "c_pH0", "c_FDR")]))
}

# Body-level proportions per decade and posterior draw (sex and ethnicity averaged),
# with up to 500 draws for the distance computation.
re_stage_body_pred_dist <- function(est, ctx) re_stage_body_pred(est, ctx, n_draws = 500L)

# Interaction model, tissue level. Per draw, sex-averaged tissue x decade proportions:
# every observed tissue x decade x sex cell (ethnicity and assay averaged), then the mean
# of the female and male predictions where both sexes are observed, otherwise the
# observed sex (as in int_stage_tissue_pred, without summarising over draws).
# Interaction model, tissue level, sex- and ethnicity-averaged predictions
# (random-effect fits): one row per observed tissue x decade, sex and ethnicity NA
# (an equal-weight average over their fitted levels, unknown sex included) and assay
# left out of the formula, so held at the reference assay; dataset intercept dropped.
f_int_pred_sex_na <- ~ age_decade * sex * tissue_groups + ethnicity_groups_imputed

int_stage_tissue_pred_draws_sex_na <- function(est, ctx, n_draws = 500L) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- ctx$st |> mutate(decade = as.integer(as.character(age_decade))) |>
    distinct(tissue_groups, decade) |>
    arrange(tissue_groups, decade) |>
    mutate(age_decade = factor(as.character(decade), levels = ctx$age_levels),
           sex = NA, ethnicity_groups_imputed = NA, sample_id = paste0("cell_", row_number()))
  p <- predict_draws(est, f_int_pred_sex_na, grid |> select(sample_id, tissue_groups, age_decade, sex, ethnicity_groups_imputed),
                     n, ctx$seed)
  check_closure(p, ctx$n_ct)
  p |> mutate(decade = as.integer(as.character(age_decade))) |>
    select(tissue_groups, decade, L3, .draw, proportion)
}

int_stage_tissue_pred_draws <- function(est, ctx, n_draws = 500L) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- observed_cells(ctx$st) |> filter(sex %in% SEXES) |>
    arrange(tissue_groups, decade, sex) |>
    mutate(age_decade = factor(as.character(decade), levels = ctx$age_levels),
           ethnicity_groups_imputed = NA, assay_groups___altered = NA,
           sample_id = paste0("cell_", row_number()))
  p <- predict_draws(est, f_int_pred, grid |> select(sample_id, tissue_groups, age_decade, sex,
                                                     ethnicity_groups_imputed, assay_groups___altered), n, ctx$seed)
  check_closure(p, ctx$n_ct)
  p |> mutate(decade = as.integer(as.character(age_decade))) |>
    group_by(tissue_groups, decade, L3, .draw) |>
    summarise(proportion = mean(proportion), n_sexes = n(), .groups = "drop")
}

# -----------------------------------------------------------------------------
# Heatmaps with a body row (Figures 2 and 5)
# -----------------------------------------------------------------------------
# Symmetric colour limit at the 99th percentile of |effect| (rounded up to 0.1); effects
# beyond it are clipped for colour and clustering, so a few extreme unpooled tissue
# estimates neither saturate the scale nor dominate the dendrograms.
adaptive_limit <- function(x, p = 0.99) ceiling(quantile(abs(x), p, na.rm = TRUE, names = FALSE) * 10) / 10
vik_palette <- function(lim, n = 25) circlize::colorRamp2(seq(-lim, lim, length.out = n), scico::scico(n, palette = "vik", begin = 0.1, end = 0.9))
gp5 <- grid::gpar(fontsize = 5, fontface = "plain")

# The body row sits in its own slice and is kept out of both dendrograms: rows are
# clustered within the tissue slice, and the cell-type tree (optionally cut into
# `n_groups` column groups) comes from the tissue rows. ComplexHeatmap needs a
# precomputed dendrogram here; a clustering function fails to draw.
exclude_body_from_columns <- function(h, body_label, n_groups = NULL) {
  x <- h@input[[1]]
  h@input$cluster_columns <- as.dendrogram(hclust(dist(t(x[rownames(x) != body_label, , drop = FALSE])), method = "complete"))
  if (!is.null(n_groups)) h@input$column_split <- n_groups
  h
}

# group_by() adds a labelled slice annotation; the gap between slices already sets the
# body row apart, so drop it. tidyHeatmap gives the slice block and the row bar 3 mm
# between them, so both bars are rebuilt from the same values: the row bar `row_bar_mm`
# long, the column bar `col_bar_mm` tall. The layout
# reads the annotation sizes (plus padding) from the *_annotation_param slots.
heatmap_without_slice_annotation <- function(h, row_bar_mm = 4, col_bar_mm = 2.5,
                                             row_bar_label = NULL, col_bar_label = "log(Cells)") {
  ht <- tidyHeatmap::as_ComplexHeatmap(h)
  left_names <- names(ht@left_annotation@anno_list)
  top_names <- names(ht@top_annotation@anno_list)
  left_keep <- setdiff(left_names, "row_block")
  # tidyHeatmap may attach both bars to both sides; pick by name when needed.
  row_name <- if ("samples" %in% left_keep) {
    "samples"
  } else if ("n_samples" %in% left_keep) {
    "n_samples"
  } else if ("donors" %in% left_keep) {
    "donors"
  } else if ("n_donors" %in% left_keep) {
    "n_donors"
  } else if ("log samples" %in% left_keep) {
    "log samples"
  } else if (length(left_keep) == 1) {
    left_keep[[1]]
  } else {
    stop("Cannot identify row bar annotation among: ", paste(left_keep, collapse = ", "))
  }
  if (is.null(row_bar_label)) {
    row_bar_label <- if (row_name %in% c("samples", "n_samples")) {
      "Samples"
    } else if (row_name %in% c("donors", "n_donors")) {
      "Donors"
    } else {
      "log(Samples)"
    }
  }
  col_name <- if ("NCellsCellType" %in% top_names) {
    "NCellsCellType"
  } else if (length(top_names) == 1) {
    top_names[[1]]
  } else {
    stop("Cannot identify column bar annotation among: ", paste(top_names, collapse = ", "))
  }
  bar_gp <- grid::gpar(fill = "grey50", col = NA)
  row_vals <- ht@left_annotation@anno_list[[row_name]]@fun@var_env$value
  col_vals <- ht@top_annotation@anno_list[[col_name]]@fun@var_env$value
  ht@left_annotation <- ComplexHeatmap::rowAnnotation(
    row_bar = ComplexHeatmap::anno_barplot(row_vals, gp = bar_gp, border = FALSE, axis = FALSE, extend = 0,
                                           bar_width = 0.75, width = grid::unit(row_bar_mm, "mm")),
    annotation_label = row_bar_label, annotation_name_gp = gp5, annotation_name_side = "bottom", annotation_name_rot = 90)
  ht@top_annotation <- ComplexHeatmap::HeatmapAnnotation(
    col_bar = ComplexHeatmap::anno_barplot(col_vals, gp = bar_gp, border = FALSE, axis = FALSE, extend = 0,
                                           bar_width = 0.75, height = grid::unit(col_bar_mm, "mm")),
    annotation_label = col_bar_label, annotation_name_gp = gp5, annotation_name_side = "right")
  ht@left_annotation_param$width <- grid::unit(row_bar_mm, "mm") + ComplexHeatmap::ht_opt("ROW_ANNO_PADDING")
  ht@top_annotation_param$height <- grid::unit(col_bar_mm, "mm") + ComplexHeatmap::ht_opt("COLUMN_ANNO_PADDING")

  # Optional grey overlay for low-support tiles (matrix values / clustering unchanged).
  mask_cells <- attr(h, "mask_cells")
  mask_fill <- attr(h, "mask_fill")
  if (!is.null(mask_cells) && nrow(mask_cells) > 0) {
    rn <- rownames(ht@matrix)
    cn <- colnames(ht@matrix)
    mask_mat <- matrix(FALSE, nrow = length(rn), ncol = length(cn), dimnames = list(rn, cn))
    for (k in seq_len(nrow(mask_cells))) {
      rr <- as.character(mask_cells$tissue_short[k])
      cc <- as.character(mask_cells$cell_type[k])
      if (rr %in% rn && cc %in% cn) mask_mat[rr, cc] <- TRUE
    }
    old_layer <- ht@matrix_param$layer_fun
    fill_col <- if (is.null(mask_fill)) "grey85" else mask_fill
    ht@matrix_param$layer_fun <- function(j, i, x, y, w, h, fill) {
      # Paint grey first so tidyHeatmap point/text layers remain visible on top.
      masked <- mask_mat[cbind(i, j)]
      if (any(masked)) {
        grid::grid.rect(
          x = x[masked], y = y[masked], width = w[masked], height = h[masked],
          gp = grid::gpar(col = NA, fill = fill_col)
        )
      }
      if (!is.null(old_layer)) old_layer(j, i, x, y, w, h, fill)
    }
  }
  ht
}

# Space between the heatmap body and its bars (ComplexHeatmap default 1 mm).
ComplexHeatmap::ht_opt(ROW_ANNO_PADDING = grid::unit(0.3, "mm"), COLUMN_ANNO_PADDING = grid::unit(0.3, "mm"))

# Heatmap legends as standalone objects, for placing them outside the heatmap grob:
# the colour bar of the clipped effect and the point sizes of layer_point()
# (size = min(-log10 FDR, 3) / 2 mm, drawn for FDR < 0.05).
body_heatmap_legends <- function(lim, title = "Effect", bar_mm = 12, fdr_nrow = 1,
                                 direction = c("horizontal", "vertical")) {
  direction <- match.arg(direction)
  fdr <- c(0.05, 0.01, 0.001)
  effect_args <- list(
    col_fun = vik_palette(lim), at = c(-lim, 0, lim), labels = sprintf("%.1f", c(-lim, 0, lim)),
    title = title, direction = direction, title_position = "topleft",
    tick_length = grid::unit(0.4, "mm"), title_gap = grid::unit(0.5, "mm"),
    title_gp = gp5, labels_gp = gp5)
  if (direction == "horizontal") {
    effect_args$legend_width <- grid::unit(bar_mm, "mm")
    effect_args$grid_height <- grid::unit(1.5, "mm")
  } else {
    effect_args$legend_height <- grid::unit(bar_mm, "mm")
    effect_args$grid_width <- grid::unit(1.5, "mm")
  }
  list(
    effect = do.call(ComplexHeatmap::Legend, effect_args),
    fdr = ComplexHeatmap::Legend(
      # ASCII "<=.001" (not Unicode ≤) so PDF text stays WinAnsi / Illustrator-editable.
      labels = c(".05", ".01", "<=.001"), title = "FDR", type = "points", pch = 21,
      size = grid::unit(pmin(-log10(fdr), 3) / 2, "mm"), legend_gp = grid::gpar(fill = "#161616", col = "black"),
      background = NA, nrow = fdr_nrow, grid_width = grid::unit(2, "mm"), grid_height = grid::unit(2, "mm"),
      column_gap = grid::unit(0.8, "mm"), title_position = "topleft", title_gap = grid::unit(0.5, "mm"),
      title_gp = gp5, labels_gp = gp5))
}

# Tissue rows plus a body row; text 5 pt, log(Cells) bar per cell type on top and
# log samples bar per tissue at the side, legend title left of the colour bar.
# Pass lim to fix the colour scale (e.g. 1.5 for Fig2_v2); NULL uses adaptive_limit().
# Clipping applies only to colour/clustering inputs, not to the underlying effects.
#
# Optional visual masking (does not alter stored effects/FDR used for stats):
#   masking_style: "none" | "slash" | "grey" | "grey_slash" | "alpha_slash"
#   low_support column in `d` marks insufficient representation.
# Grey fill is applied as a ComplexHeatmap layer_fun overlay so the effect matrix
# (and therefore clustering / dendrograms) stays identical to the unmasked heatmap.
# `dendrograms` / `preserve_clustering` are accepted for API compatibility; when
# supplied, `dendrograms$columns` replaces the body-excluded column tree.
body_tissue_heatmap <- function(d, ct_bars, tissue_bars, body_label = "Body", n_col_groups = NULL,
                                lim = NULL,
                                masking_style = c("none", "slash", "grey", "grey_slash", "alpha_slash"),
                                suppress_masked_significance = TRUE,
                                preserve_clustering = TRUE,
                                dendrograms = NULL,
                                mask_fill = "grey85",
                                mask_slash = "grey45",
                                slash_size = 6) {
  masking_style <- match.arg(masking_style)
  if (is.null(lim)) lim <- adaptive_limit(d$effect)
  if (!"low_support" %in% names(d)) d$low_support <- FALSE
  d$low_support <- tidyr::replace_na(as.logical(d$low_support), FALSE)

  plot_df <- d |>
    mutate(
      effect_clipped = pmax(pmin(effect, lim), -lim),
      FDR_raw = FDR,
      FDR = pmax(FDR, min(FDR[FDR > 0 & is.finite(FDR)], na.rm = TRUE)),
      size = pmin(-log10(FDR), 3) / 2,
      show_sig = (FDR_raw < 0.05) & !(suppress_masked_significance & low_support),
      show_slash = low_support & masking_style %in% c("slash", "grey_slash", "alpha_slash"),
      row_block = factor(if_else(tissue == "body", "body", "tissues"), c("body", "tissues")),
      tissue_short = if_else(tissue == "body", body_label, short_tissue(tissue)),
      cell_type = short_cell(L3)
    ) |>
    left_join(ct_bars, by = "L3") |>
    left_join(tissue_bars, by = "tissue")

  ht <- plot_df |>
    group_by(row_block) |>
    tidyHeatmap::heatmap(
      .row = tissue_short, .column = cell_type, .value = effect_clipped,
      name = "Effect",
      palette_value = vik_palette(lim),
      heatmap_legend_param = list(at = c(-lim, 0, lim), labels = sprintf("%.1f", c(-lim, 0, lim)),
                                  direction = "horizontal", title_position = "leftcenter",
                                  legend_width = grid::unit(18, "mm"), grid_height = grid::unit(1.5, "mm"),
                                  title_gp = gp5, labels_gp = gp5),
      palette_grouping = list(c("grey30", "grey85")),
      row_title = NULL, column_title = NULL,
      row_dend_width = grid::unit(2.5, "mm"), column_dend_height = grid::unit(3, "mm"),
      row_names_gp = gp5, column_names_gp = gp5
    ) |>
    tidyHeatmap::layer_point(show_sig, .size = size)

  if (any(plot_df$show_slash)) {
    ht <- ht |>
      tidyHeatmap::layer_text(show_slash, .value = "/", .color = mask_slash, .size = slash_size)
  }

  # Prefer sample counts; then donors; then log(samples) for older callers.
  row_bar_candidates <- c("samples", "n_samples", "donors", "n_donors", "log samples")
  row_bar_col <- intersect(row_bar_candidates, names(plot_df))[1]
  if (is.na(row_bar_col) || !nzchar(row_bar_col)) {
    stop("tissue_bars must provide one of: ", paste(row_bar_candidates, collapse = ", "))
  }
  ht <- ht |>
    tidyHeatmap::annotation_bar(NCellsCellType, annotation_label = "log(Cells)", size = grid::unit(1.5, "mm"), annotation_name_gp = gp5, axis = FALSE)
  ht <- if (identical(row_bar_col, "samples")) {
    ht |> tidyHeatmap::annotation_bar(samples, width = grid::unit(3, "mm"), annotation_name_gp = gp5, axis = FALSE)
  } else if (identical(row_bar_col, "n_samples")) {
    ht |> tidyHeatmap::annotation_bar(n_samples, width = grid::unit(3, "mm"), annotation_name_gp = gp5, axis = FALSE)
  } else if (identical(row_bar_col, "donors")) {
    ht |> tidyHeatmap::annotation_bar(donors, width = grid::unit(3, "mm"), annotation_name_gp = gp5, axis = FALSE)
  } else if (identical(row_bar_col, "n_donors")) {
    ht |> tidyHeatmap::annotation_bar(n_donors, width = grid::unit(3, "mm"), annotation_name_gp = gp5, axis = FALSE)
  } else {
    ht |> tidyHeatmap::annotation_bar(`log samples`, width = grid::unit(3, "mm"), annotation_name_gp = gp5, axis = FALSE)
  }

  if (is.null(dendrograms)) {
    ht <- exclude_body_from_columns(ht, body_label, n_col_groups)
  } else {
    ht@input$cluster_columns <- dendrograms$columns
    if (!is.null(n_col_groups)) ht@input$column_split <- n_col_groups
  }

  # Stash mask overlay instructions for heatmap_without_slice_annotation().
  mask_cells <- plot_df |>
    filter(low_support, masking_style %in% c("grey", "grey_slash", "alpha_slash")) |>
    distinct(tissue_short, cell_type)
  attr(ht, "mask_cells") <- mask_cells
  attr(ht, "mask_fill") <- if (identical(masking_style, "alpha_slash")) {
    grDevices::adjustcolor(mask_fill, alpha.f = 0.55)
  } else {
    mask_fill
  }
  ht
}

# Compact legend entry for Panel E representation masking (slash and/or grey swatch).
representation_slash_legend <- function(label = "/  Insufficient data representation",
                                        colour = "grey45", fontsize = 6,
                                        style = c("slash", "grey", "grey_slash"),
                                        fill = "grey92") {
  style <- match.arg(style)
  if (identical(style, "grey")) {
    return(grid::grobTree(
      grid::rectGrob(x = 0.04, y = 0.5, width = 0.06, height = 0.55, just = "left",
                     gp = grid::gpar(col = "grey60", fill = fill, lwd = 0.4)),
      grid::textGrob(label, x = 0.12, y = 0.5, just = "left",
                     gp = grid::gpar(col = "grey20", fontsize = fontsize))
    ))
  }
  grid::grobTree(
    grid::textGrob("/", x = 0.02, y = 0.5, just = "left",
                   gp = grid::gpar(col = colour, fontsize = fontsize + 1, fontface = "bold")),
    grid::textGrob(sub("^/\\s*", "", label), x = 0.10, y = 0.5, just = "left",
                   gp = grid::gpar(col = "grey20", fontsize = fontsize))
  )
}

# Heatmap grob sized for its slot in an assembled figure; with legends = FALSE the
# heatmap takes the whole slot and its legends are placed separately.
heatmap_grob <- function(h, width_mm, height_mm, legends = TRUE) {
  grid::grid.grabExpr(
    ComplexHeatmap::draw(heatmap_without_slice_annotation(h), heatmap_legend_side = "bottom",
                         annotation_legend_side = "bottom", merge_legends = TRUE,
                         show_heatmap_legend = legends, show_annotation_legend = legends,
                         padding = grid::unit(c(1, 1, 1, 1), "mm")),
    width = width_mm / 25.4, height = height_mm / 25.4)
}

# Overlay a grob on an assembled figure (wrap_elements(full = <patchwork>)), in a box
# of `width_mm` x `height_mm` whose top-left corner is `left_mm`/`top_mm` from the
# figure's top-left corner.
place_on_figure <- function(fig, grob, left_mm, top_mm, width_mm, height_mm, fig_w_mm, fig_h_mm) {
  inset <- patchwork::wrap_elements(full = grob, clip = FALSE) +
    ggplot2::theme(plot.background = ggplot2::element_blank(), plot.margin = ggplot2::margin(0, 0, 0, 0))
  fig + patchwork::inset_element(inset, align_to = "full", clip = FALSE,
                                 left = left_mm / fig_w_mm, right = (left_mm + width_mm) / fig_w_mm,
                                 top = 1 - top_mm / fig_h_mm, bottom = 1 - (top_mm + height_mm) / fig_h_mm)
}

# Place a legend with its top-left corner at `left_mm`/`top_mm`; the box takes the
# legend's own size. `lgd` is a ComplexHeatmap Legends object, a list of them (packed
# in `direction`), or a grob with absolute size such as a ggplot guide box.
place_legend <- function(fig, lgd, left_mm, top_mm, fig_w_mm, fig_h_mm, direction = "vertical", gap_mm = 1.5) {
  if (!grid::is.grob(lgd) && is.list(lgd)) {
    lgd <- do.call(ComplexHeatmap::packLegend, c(unname(lgd), list(direction = direction, gap = grid::unit(gap_mm, "mm"))))
  }
  if (grid::is.grob(lgd)) {
    sized <- grob <- lgd
  } else {
    sized <- lgd@grob
    grob <- grid::grid.grabExpr(ComplexHeatmap::draw(lgd))
  }
  w <- grid::convertWidth(grid::grobWidth(sized), "mm", valueOnly = TRUE)
  h <- grid::convertHeight(grid::grobHeight(sized), "mm", valueOnly = TRUE)
  place_on_figure(fig, grob, left_mm, top_mm, w, h, fig_w_mm, fig_h_mm)
}

# -----------------------------------------------------------------------------
# Illustrator-friendly PDF export
# -----------------------------------------------------------------------------
# Native pdf() + Helvetica keeps Type1 / WinAnsi fonts and whole-string Tj text
# objects (editable axis ticks in Illustrator). Avoid cairo_pdf: it subsets
# TrueType as CID/Identity-H and often merges tick labels into one TJ run.
ILLUSTRATOR_PDF_FAMILY <- "Helvetica"

save_illustrator_pdf <- function(plot, path, width_mm, height_mm,
                                 family = ILLUSTRATOR_PDF_FAMILY) {
  stopifnot(length(path) == 1L, nzchar(path), is.finite(width_mm), is.finite(height_mm))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::pdf(
    path,
    width = width_mm / 25.4,
    height = height_mm / 25.4,
    useDingbats = FALSE,
    useKerning = TRUE,
    family = family
  )
  on.exit(invisible(grDevices::dev.off()), add = TRUE)
  print(plot)
  invisible(normalizePath(path, winslash = "/", mustWork = TRUE))
}

# -----------------------------------------------------------------------------
# Labels and theme
# -----------------------------------------------------------------------------
tissue_name_dict <- c(
  "blood" = "Blood", "sensory-related structures" = "Sensory",
  "cerebral lobes and cortical areas" = "Cerebral cortex", "limbic and basal systems" = "Limbic/basal",
  "liver" = "Liver", "bone marrow" = "Bone marrow", "large intestine" = "Large int",
  "lymphatic system" = "Lymphatic", "small intestine" = "Small int", "respiratory system" = "Respiratory",
  "renal system" = "Renal", "brainstem and cerebellar structures" = "Hindbrain",
  "cardiovascular system" = "Cardiovascular", "general brain and major structures" = "Brain",
  "vasculature" = "Vasculature", "ovary" = "Ovary", "integumentary system (skin)" = "Skin",
  "nasal, oral, and pharyngeal regions" = "Pharyngeal", "muscular system (skeletal muscles)" = "Skeletal muscle",
  "prostate" = "Prostate", "breast" = "Breast", "digestive system (general)" = "Digestive",
  "digestive tract junctions and connections" = "Digestive junction", "oesophagus" = "Oesophagus",
  "female reproductive system" = "Female repro", "spleen" = "Spleen",
  "peritoneal and abdominal cavity structures" = "Peritoneal", "thymus" = "Thymus",
  "adipose tissue" = "Adipose", "trachea" = "Trachea", "endocrine system" = "Endocrine",
  "pancreas" = "Pancreas", "miscellaneous glands" = "Glands", "stomach" = "Stomach",
  "gallbladder" = "Gallbladder", "connective tissue" = "Connective"
)

cell_type_abbrev_dict <- c(
  "macrophage" = "Mac", "cd4 th1 em" = "CD4 Th1 EM", "cd4 th1/th17 em" = "CD4 Th1/17 EM",
  "cd4 th17 em" = "CD4 Th17 EM", "cd4 th2 em" = "CD4 Th2 EM", "cd8 naive" = "CD8 Naive",
  "plasma" = "Plasma", "granulocyte" = "Gran", "cd4 naive" = "CD4 Naive", "b naive" = "B Naive",
  "nk" = "NK", "nkt" = "NKT", "cdc" = "CDC", "pdc" = "PDC", "b memory" = "B Memory",
  "cd14 mono" = "CD14 Mono", "cd16 mono" = "CD16 Mono", "cd4 fh em" = "CD4 FH EM",
  "cd4 tcm" = "CD4 TCM", "cd8 tcm" = "CD8 TCM", "cd8 tem" = "CD8 TEM", "ilc" = "ILC",
  "mait" = "MAIT", "mast" = "Mast", "tgd" = "TGD", "treg" = "Treg"
)

short_tissue <- function(x) unname(dplyr::recode(x, !!!tissue_name_dict))
short_cell <- function(x) unname(dplyr::recode(x, !!!cell_type_abbrev_dict))

# Shared multipanel theme. ggplot linewidth L draws at about 2.13 * L pt,
# so 0.12 is the thinnest line used.
theme_multipanel <-
  ggplot2::theme_bw() +
  ggplot2::theme(
    panel.border = ggplot2::element_blank(),
    axis.line = ggplot2::element_line(linewidth = 0.1),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom",
    strip.background = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(margin = ggplot2::margin(t = 0, r = 0, b = 0, l = 0), size = 7),
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 0, r = 0, b = 0, l = 0), size = 7),
    panel.spacing.x = grid::unit(0.1, "lines"),
    axis.text.x = ggplot2::element_text(size = 6),
    axis.text.y = ggplot2::element_text(size = 6),
    strip.text.x = ggplot2::element_text(size = 7),
    strip.text.y = ggplot2::element_text(size = 7),
    legend.key.size = grid::unit(5, "mm"),
    legend.title = ggplot2::element_text(size = 7),
    legend.text = ggplot2::element_text(size = 6),
    # Avoid text clipping for facets.
    strip.clip = "off",
    plot.title = ggplot2::element_text(size = 7),
    axis.line.x = ggplot2::element_line(linewidth = 0.2),
    axis.line.y = ggplot2::element_line(linewidth = 0.2),
    axis.ticks.x = ggplot2::element_line(linewidth = 0.2),
    axis.ticks.y = ggplot2::element_line(linewidth = 0.2),
    plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"),
    plot.tag = ggplot2::element_text(size = 8, face = "bold"),
    plot.tag.position = c(0, 1)
  )

asin_sqrt_trans <- scales::trans_new(
  "asin_sqrt",
  function(x) ifelse(is.infinite(x), x, asin(sqrt(pmin(pmax(x, 0), 1)))),
  function(y) sin(y)^2
)

# Drop the leading zero of proportions and FDRs ("0.05" -> ".05").
drop_lead_zero <- function(x) gsub("^0\\.", ".", format(x, drop0trailing = TRUE, trim = TRUE))

fmt_fdr <- function(x) {
  case_when(x < 0.001 ~ "<.001", TRUE ~ gsub("^0\\.", ".", formatC(x, format = "f", digits = 3)))
}

.report_r_dir <- file.path(path_report_dir(), "R")
.representation_masking <- file.path(.report_r_dir, "representation_masking.R")
if (file.exists(.representation_masking)) {
  source(.representation_masking, local = FALSE)
}
.donor_ages <- file.path(.report_r_dir, "donor_ages.R")
if (file.exists(.donor_ages)) {
  source(.donor_ages, local = FALSE)
}
