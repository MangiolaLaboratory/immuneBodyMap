# Figure 5 sex-gap contrasts and model-stage factories.
# Used by Fig5.qmd and Fig5_supplementary.qmd.

# =============================================================================
# CONTRAST MATHEMATICS (defined in this document; nothing here lives in a helper file)
# -----------------------------------------------------------------------------
# G_t(d)   = male - female gap in tissue t at decade d (female / decade 5 / adipose reference):
#            b_male + b_male:t + b_d:male + b_d:male:t        (age terms are 0 at d = 5)
# G_body(d)= b_male + b_d:male                                  (random-effect model)
# Gbar(D)  = mean_{d in D} G(d)
# Contrasts are stored as named weight vectors over model coefficients, then rendered to the
# plain "(`a` + `b`)/n - (`c`)/m" syntax used by sccomp. Coefficients that cancel get weight 0
# and drop out of the rendered string.
# =============================================================================
F5_REF_TISSUE <- "adipose tissue"
F5_SEXES <- c("female", "male")
f5_bt <- function(x) sprintf("`%s`", x)

f5_gap_terms <- function(t, d) {
  tis <- !is.null(t) && t != F5_REF_TISSUE
  c("sexmale",
    if (tis) paste0("sexmale:tissue_groups", t),
    if (d != 5) paste0("age_decade", d, ":sexmale"),
    if (d != 5 && tis) paste0("age_decade", d, ":sexmale:tissue_groups", t))
}

# Weights of Gbar(D) over coefficients.
f5_gap_weights <- function(t, decades) {
  decades <- sort(unique(as.integer(decades)))
  if (!length(decades)) return(numeric())
  terms <- unlist(lapply(decades, function(d) f5_gap_terms(t, d)))
  w <- tapply(rep(1 / length(decades), length(terms)), terms, sum)
  setNames(as.numeric(w), names(w))
}

f5_wcomb <- function(w1, c1, w2 = NULL, c2 = 0) {
  nm <- union(names(w1), names(w2))
  out <- setNames(numeric(length(nm)), nm)
  out[names(w1)] <- out[names(w1)] + c1 * w1
  if (!is.null(w2)) out[names(w2)] <- out[names(w2)] + c2 * w2
  out[abs(out) > 1e-12]
}

# sets: list(all = decades with both sexes, E = earlier, L = later, mid = midlife), already intersected.
f5_estimand_weights <- function(t, estimand, sets) {
  gw <- function(d) f5_gap_weights(t, d)
  has <- function(x) length(x) > 0
  switch(estimand,
    observed = if (has(sets$all)) list(w = gw(sets$all), used = sets$all) else list(w = numeric(), used = integer()),
    average = if (has(sets$E) && has(sets$L)) list(w = f5_wcomb(gw(sets$E), 0.5, gw(sets$L), 0.5), used = sort(c(sets$E, sets$L))) else list(w = numeric(), used = integer()),
    change = if (has(sets$E) && has(sets$L)) list(w = f5_wcomb(gw(sets$L), 1, gw(sets$E), -1), used = sort(c(sets$E, sets$L))) else list(w = numeric(), used = integer()),
    midlife = if (has(sets$mid)) list(w = gw(sets$mid), used = sets$mid) else list(w = numeric(), used = integer()),
    stop("unknown estimand"))
}

# Weights -> sccomp contrast string: terms sharing a weight 1/n are grouped as (a + b)/n.
f5_render <- function(w) {
  if (!length(w)) return(NA_character_)
  n <- round(1 / abs(w))
  stopifnot(max(abs(1 / abs(w) - n)) < 1e-8)
  g <- tibble(term = names(w), sgn = sign(w), den = as.integer(n)) |>
    group_by(sgn, den) |>
    summarise(part = if (length(term) == 1 && first(den) == 1L) f5_bt(term) else if (first(den) == 1L) sprintf("(%s)", paste(f5_bt(term), collapse = " + ")) else sprintf("(%s)/%d", paste(f5_bt(term), collapse = " + "), first(den)),
              .groups = "drop")
  pos <- g$part[g$sgn > 0]; neg <- g$part[g$sgn < 0]
  s <- if (length(pos)) paste(pos, collapse = " + ") else "0"
  if (length(neg)) s <- paste(s, "-", paste(neg, collapse = " - "))
  s
}

# Multiline readable contrast (explicit reference zeros; decade groups). Algebraically
# equivalent to f5_render(f5_estimand_weights(...)$w); for display in C1–C3 sections.
f5_append_plus <- function(block) {
  lines <- strsplit(block, "\n", fixed = TRUE)[[1]]
  lines[length(lines)] <- paste0(lines[length(lines)], " +")
  paste(lines, collapse = "\n")
}
f5_sex_main_block <- function(t) {
  tis <- !is.null(t) && !is.na(t) && nzchar(t) && t != F5_REF_TISSUE
  lines <- f5_bt("sexmale")
  if (tis) lines <- c(lines, f5_bt(paste0("sexmale:tissue_groups", t)))
  paste(lines, collapse = " +\n")
}
f5_decade_block <- function(t, decades, denom, indent = "  ") {
  decades <- sort(unique(as.integer(decades)))
  stopifnot(length(decades) > 0L, denom > 0L)
  tis <- !is.null(t) && !is.na(t) && nzchar(t) && t != F5_REF_TISSUE
  nonref <- decades[decades != reference_decade]
  has_ref <- reference_decade %in% decades
  chunks <- lapply(nonref, function(d) {
    terms <- f5_bt(paste0("age_decade", d, ":sexmale"))
    if (tis) terms <- c(terms, f5_bt(paste0("age_decade", d, ":sexmale:tissue_groups", t)))
    terms
  })
  if (has_ref) chunks <- c(chunks, list("0"))
  if (!length(chunks)) chunks <- list("0")
  out <- "("
  for (i in seq_along(chunks)) {
    terms <- chunks[[i]]
    for (j in seq_along(terms)) {
      is_last <- i == length(chunks) && j == length(terms)
      out <- c(out, paste0(indent, terms[j], if (!is_last) " +" else ""))
    }
    # Blank lines only between multi-term decade groups (tissue interactions); keep `0` tight.
    next_is_zero <- i < length(chunks) && length(chunks[[i + 1]]) == 1L && identical(chunks[[i + 1]][[1]], "0")
    if (i < length(chunks) && !next_is_zero && length(terms) > 1L) out <- c(out, "")
  }
  paste(c(out, paste0(") / ", as.integer(denom))), collapse = "\n")
}
f5_format_readable <- function(t, estimand, sets) {
  has <- function(x) length(x) > 0
  switch(estimand,
    average = {
      stopifnot(has(sets$E), has(sets$L))
      paste(c(f5_append_plus(f5_sex_main_block(t)),
              f5_append_plus(f5_decade_block(t, sets$E, 2L * length(sets$E))),
              f5_decade_block(t, sets$L, 2L * length(sets$L))),
            collapse = "\n")
    },
    change = {
      stopifnot(has(sets$E), has(sets$L))
      paste0(f5_decade_block(t, sets$L, length(sets$L)), " -\n",
             f5_decade_block(t, sets$E, length(sets$E)))
    },
    midlife = {
      stopifnot(has(sets$mid))
      paste(c(f5_append_plus(f5_sex_main_block(t)),
              f5_decade_block(t, sets$mid, length(sets$mid))),
            collapse = "\n")
    },
    stop("readable format not defined for estimand: ", estimand))
}
# Collapse readable multiline form to a one-line expression for eval checks.
f5_readable_oneline <- function(s) gsub("\\s+", " ", gsub("\n", " ", s, fixed = TRUE))
f5_asis_code <- function(expr) {
  knitr::asis_output(paste0("\n```r\n", expr, "\n```\n\n"))
}

f5_parse_set <- function(x) if (is.na(x) || !nzchar(x)) integer() else as.integer(strsplit(x, ",")[[1]])
f5_sets_from_def <- function(def) list(all = f5_parse_set(def$decades_both_sexes), E = f5_parse_set(def$decades_earlier),
                                       L = f5_parse_set(def$decades_later), mid = f5_parse_set(def$decades_midlife))

# Decades with both sexes observed in tissue t (female and male samples in the same decade).
f5_both_sex_decades <- function(cells, t) {
  x <- cells |> filter(tissue_groups == t, decade >= min(valid_decades), decade <= max(valid_decades))
  sort(intersect(x$decade[x$sex == "female"], x$decade[x$sex == "male"]))
}

# One row per tissue: observed decade sets, rendered contrast for the requested estimand.
f5_tissue_defs <- function(st, estimand, earlier, later, midlife) {
  cells <- observed_cells(st)
  map_dfr(sort(unique(as.character(st$tissue_groups))), function(t) {
    d_all <- f5_both_sex_decades(cells, t)
    sets <- list(all = d_all, E = intersect(d_all, earlier), L = intersect(d_all, later), mid = intersect(d_all, midlife))
    est <- f5_estimand_weights(t, estimand, sets)
    tibble(tissue = t, estimand = estimand,
           decades_both_sexes = paste(d_all, collapse = ","), decades_earlier = paste(sets$E, collapse = ","),
           decades_later = paste(sets$L, collapse = ","), decades_midlife = paste(sets$mid, collapse = ","),
           decades_used = paste(est$used, collapse = ","), n_decades_both = length(d_all),
           testable = length(est$w) > 0, contrast = f5_render(est$w))
  })
}

# Posterior summary of a contrast (sccomp convention: pH0 threshold 0.1, FDR across cell types).
f5_contrast_stats <- function(est, contrasts) {
  dr <- contrast_draws(est, contrasts)
  summarise_contrast_draws(dr) |> left_join(contrast_rhat(dr), by = c("L3", "parameter"))
}

# --- Stage factories (each returns function(est, ctx) for run_model_stages) ---
f5_stage_tissue <- function(estimand, earlier = earlier_decades, later = later_decades, midlife = midlife_decades) {
  force(estimand)
  function(est, ctx) {
    defs <- f5_tissue_defs(ctx$st, estimand, earlier, later, midlife)
    tt <- defs |> filter(testable)
    if (!nrow(tt)) return(list(estimand = estimand, earlier = earlier, later = later, midlife = midlife, defs = defs, stats = tibble()))
    for (i in seq_len(nrow(tt))) {
      w <- f5_estimand_weights(tt$tissue[i], estimand, f5_sets_from_def(tt[i, ]))$w
      miss <- setdiff(names(w), ctx$X_cols)
      if (length(miss)) stop("Design column missing for ", tt$tissue[i], ": ", paste(miss, collapse = ", "))
    }
    key <- tt |> select(parameter = contrast, tissue)
    stats <- f5_contrast_stats(est, tt$contrast) |> left_join(key, by = "parameter") |> select(-parameter)
    stopifnot(!anyNA(stats$tissue))
    list(estimand = estimand, earlier = earlier, later = later, midlife = midlife, defs = defs, stats = stats)
  }
}

# Body-level male - female contrast built from the same G weights (random-effect model).
f5_stage_body <- function(estimand, earlier = earlier_decades, later = later_decades, midlife = midlife_decades) {
  force(estimand)
  function(est, ctx) {
    present <- intersect(valid_decades, as.integer(as.character(ctx$st$age_decade)))
    sets <- list(all = present, E = intersect(present, earlier), L = intersect(present, later), mid = intersect(present, midlife))
    w <- f5_estimand_weights(NULL, estimand, sets)$w
    stopifnot(length(w) > 0, all(names(w) %in% ctx$X_cols))
    k <- f5_render(w)
    list(estimand = estimand, contrast = k, weights = w, earlier = earlier, later = later, midlife = midlife,
         decades = present, stats = f5_contrast_stats(est, k) |> select(-parameter))
  }
}

# Panel B contrast written directly from the age x sex interaction terms (independent of the G weights):
# B = mean_{d in later} b_d:male - mean_{d in earlier} b_d:male, with b_5:male = 0.
f5_body_gap_terms <- function(earlier, later) {
  side <- function(d, sgn) tibble(term = ifelse(d == 5, NA_character_, paste0("age_decade", d, ":sexmale")), w = sgn / length(d))
  bind_rows(side(later, 1), side(earlier, -1)) |> filter(!is.na(term)) |> group_by(term) |> summarise(w = sum(w), .groups = "drop")
}
f5_stage_body_gap <- function(earlier = earlier_decades, later = later_decades) {
  force(earlier); force(later)
  function(est, ctx) {
    side <- function(d) sprintf("(%s)/%d", paste(ifelse(d == 5, "0", f5_bt(paste0("age_decade", d, ":sexmale"))), collapse = " + "), length(d))
    k <- paste(side(later), "-", side(earlier))
    miss <- setdiff(f5_body_gap_terms(earlier, later)$term, ctx$X_cols)
    if (length(miss)) stop("Age x sex columns missing: ", paste(miss, collapse = ", "))
    list(contrast = k, earlier = earlier, later = later, stats = f5_contrast_stats(est, k) |> select(-parameter))
  }
}

# Body-level sex gap at a single decade: G_body(d) = sexmale [+ age_decade{d}:sexmale].
# Decade 5 (reference) is just `sexmale`.
f5_body_decade_contrast <- function(d) {
  d <- as.integer(d)
  if (d == reference_decade) f5_bt("sexmale") else
    paste(f5_bt("sexmale"), "+", f5_bt(paste0("age_decade", d, ":sexmale")))
}
f5_stage_body_by_decade <- function(decades = valid_decades) {
  force(decades)
  function(est, ctx) {
    decades <- intersect(as.integer(decades), valid_decades)
    stopifnot(length(decades) > 0)
    for (d in decades[decades != reference_decade]) {
      miss <- setdiff(paste0("age_decade", d, ":sexmale"), ctx$X_cols)
      if (length(miss)) stop("Body age x sex columns missing: ", paste(miss, collapse = ", "))
    }
    stopifnot("sexmale" %in% ctx$X_cols)
    contrasts <- map_chr(decades, f5_body_decade_contrast)
    key <- tibble(parameter = contrasts, decade = decades)
    stats <- f5_contrast_stats(est, contrasts) |>
      left_join(key, by = "parameter") |>
      select(-parameter)
    stopifnot(!anyNA(stats$decade))
    list(decades = decades, contrasts = setNames(contrasts, decades), stats = stats)
  }
}

# Tissue-level sex gap at a single decade: G_t(d) from f5_gap_weights(t, d).
# Only decades with both sexes observed in tissue t are tested.
f5_stage_tissue_by_decade <- function(decades = valid_decades) {
  force(decades)
  function(est, ctx) {
    decades <- intersect(as.integer(decades), valid_decades)
    cells <- observed_cells(ctx$st)
    tissues <- sort(unique(as.character(ctx$st$tissue_groups)))
    defs <- map_dfr(tissues, function(t) {
      d_use <- intersect(f5_both_sex_decades(cells, t), decades)
      if (!length(d_use)) {
        return(tibble(tissue = character(), decade = integer(), contrast = character(),
                      decades_both_sexes = character(), testable = logical()))
      }
      tibble(tissue = t, decade = d_use,
             contrast = map_chr(d_use, function(d) f5_render(f5_gap_weights(t, d))),
             decades_both_sexes = paste(f5_both_sex_decades(cells, t), collapse = ","),
             testable = TRUE)
    })
    stopifnot(nrow(defs) > 0, !anyDuplicated(defs$contrast))
    for (i in seq_len(nrow(defs))) {
      w <- f5_gap_weights(defs$tissue[i], defs$decade[i])
      miss <- setdiff(names(w), ctx$X_cols)
      if (length(miss)) stop("Design column missing for ", defs$tissue[i], " decade ", defs$decade[i], ": ",
                             paste(miss, collapse = ", "))
    }
    key <- defs |> select(parameter = contrast, tissue, decade)
    stats <- f5_contrast_stats(est, defs$contrast) |>
      left_join(key, by = "parameter") |>
      select(-parameter)
    stopifnot(!anyNA(stats$tissue), !anyNA(stats$decade))
    list(decades = decades, defs = defs, stats = stats)
  }
}

# Predictions per observed tissue x decade x sex cell (ethnicity averaged via NA, assay and dataset NA).
f5_predict_cells <- function(est, ctx, n_draws, cell_types = NULL) {
  n <- min(n_draws, ctx$iter_sampling)
  grid <- observed_cells(ctx$st) |> filter(sex %in% F5_SEXES) |> arrange(tissue_groups, decade, sex) |>
    mutate(age_decade = factor(as.character(decade), levels = ctx$age_levels),
           ethnicity_groups_imputed = NA, assay_groups___altered = NA, dataset_id___altered = NA,
           sample_id = paste0("cell_", row_number()))
  set.seed(ctx$seed)
  p <- as_tibble(sccomp_predict(est, formula_composition = ~ age_decade * sex * tissue_groups + ethnicity_groups_imputed,
                                new_data = grid |> select(-decade, -n_samples), number_of_draws = n,
                                mcmc_seed = ctx$seed, summary_instead_of_draws = TRUE))
  if (!is.null(cell_types)) p <- p |> filter(L3 %in% cell_types)
  p |> select(sample_id, L3, proportion_mean, proportion_lower, proportion_upper) |>
    left_join(grid |> select(sample_id, tissue_groups, decade, sex, n_samples), by = "sample_id") |>
    select(tissue_groups, decade, sex, L3, n_samples, starts_with("proportion")) |>
    mutate(n_draws = n)
}
f5_stage_plasma <- function(est, ctx) f5_predict_cells(est, ctx, 500L, "plasma")
f5_stage_pred_all <- function(est, ctx) f5_predict_cells(est, ctx, 200L)
