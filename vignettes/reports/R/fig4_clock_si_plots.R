# Plot builders for Figure 4E/F extension analyses (visual finalisation).

theme_multipanel <- ggplot2::theme_bw() +
  ggplot2::theme(
    panel.border = ggplot2::element_blank(),
    axis.line = ggplot2::element_line(linewidth = 0.25),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom",
    strip.background = ggplot2::element_blank(),
    axis.title = ggplot2::element_text(size = 7),
    axis.text = ggplot2::element_text(size = 6),
    strip.text = ggplot2::element_text(size = 7),
    legend.key.size = grid::unit(4, "mm"),
    legend.title = ggplot2::element_text(size = 7),
    legend.text = ggplot2::element_text(size = 5.5),
    plot.title = ggplot2::element_text(size = 8, face = "bold"),
    plot.subtitle = ggplot2::element_text(size = 6),
    plot.tag = ggplot2::element_text(size = 9, face = "bold"),
    axis.ticks = ggplot2::element_line(linewidth = 0.25)
  )

simple_tissue_labels <- function(TISSUE_ORDER, compact = FALSE) {
  label <- dplyr::if_else(TISSUE_ORDER == "blood", "external blood", TISSUE_ORDER)
  if (isTRUE(compact)) {
    abbrev <- c(
      "blood" = "blood",
      "external blood" = "blood",
      "bone marrow" = "bone marrow",
      "spleen" = "spleen",
      "lymphatic system" = "lymphatic",
      "respiratory system" = "respiratory",
      "trachea" = "trachea",
      "nasal, oral, and pharyngeal regions" = "nasal/oral/pharynx",
      "oesophagus" = "oesophagus",
      "stomach" = "stomach",
      "small intestine" = "small intestine",
      "large intestine" = "large intestine",
      "digestive system (general)" = "digestive (general)",
      "liver" = "liver",
      "pancreas" = "pancreas",
      "renal system" = "renal",
      "prostate" = "prostate",
      "female reproductive system" = "female reproductive",
      "breast" = "breast",
      "adipose tissue" = "adipose",
      "integumentary system (skin)" = "skin",
      "cardiovascular system" = "cardiovascular",
      "endocrine system" = "endocrine",
      "sensory-related structures" = "sensory-related",
      "cerebral lobes and cortical areas" = "cerebral cortex",
      "brainstem and cerebellar structures" = "brainstem/cerebellum"
    )
    label <- unname(dplyr::coalesce(abbrev[label], abbrev[TISSUE_ORDER], label))
  }
  tibble::tibble(tissue = TISSUE_ORDER, label = label)
}

tissue_levels_present <- function(tissues, TISSUE_ORDER) {
  intersect(TISSUE_ORDER, unique(as.character(tissues)))
}

# Explicit multi-column tissue key (avoids fragile guide-grob extraction in ggplot2 4.x).
# Column pitch is wide enough for compact labels; xlim includes label overhang.
build_tissue_legend_plot <- function(tissues, TISSUE_COLOURS, tissue_labels,
                                     ncol = 4, title = "Tissue",
                                     col_pitch = 3.35, label_size = 1.9) {
  tissues <- tissue_levels_present(tissues, names(TISSUE_COLOURS))
  labs_map <- tissue_labels |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::arrange(match(tissue, names(TISSUE_COLOURS)))
  ncol <- max(1L, as.integer(ncol))
  dd <- labs_map |>
    dplyr::mutate(
      idx = dplyr::row_number() - 1L,
      x = (idx %% ncol) * col_pitch,
      y = -(idx %/% ncol)
    )
  x_max <- max(dd$x) + col_pitch * 0.92
  title_df <- tibble::tibble(x = -0.05, y = max(dd$y) + 0.35, label = title)
  ggplot2::ggplot(dd, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_point(ggplot2::aes(colour = tissue), size = 1.9) +
    ggplot2::geom_text(
      ggplot2::aes(label = label),
      hjust = 0, nudge_x = 0.18, size = label_size, lineheight = 0.9
    ) +
    ggplot2::geom_text(
      data = title_df, ggplot2::aes(x = x, y = y, label = label),
      inherit.aes = FALSE, fontface = "bold", size = 2.3, hjust = 0
    ) +
    ggplot2::scale_colour_manual(values = TISSUE_COLOURS[dd$tissue], guide = "none") +
    ggplot2::coord_cartesian(
      xlim = c(-0.15, x_max),
      ylim = c(min(dd$y) - 0.30, max(dd$y) + 0.55),
      clip = "off"
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(0, 6, 0, 6))
}

plot_age_scatter <- function(d, by = "tissue", TISSUE_COLOURS, title = NULL,
                             legend_position = "right", legend_nrow = NULL,
                             xlab = "Actual age (years)",
                             ylab = "Predicted age (years)",
                             TISSUE_ORDER = names(TISSUE_COLOURS),
                             fixed_coords = TRUE,
                             legend_tissues = NULL) {
  # Legend / colour breaks: tissues with a drawable regression (≥2 ages), unless overridden
  fit_tissues <- d |>
    dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
    dplyr::filter(dplyr::n_distinct(age_years) >= 2) |>
    dplyr::ungroup() |>
    dplyr::pull(tissue) |>
    unique() |>
    as.character()
  tissues <- tissue_levels_present(
    if (is.null(legend_tissues)) fit_tissues else legend_tissues,
    TISSUE_ORDER
  )
  d <- d |>
    dplyr::mutate(tissue = factor(as.character(tissue), tissues))
  guide <- if (is.null(legend_nrow)) {
    ggplot2::guide_legend(ncol = 1, override.aes = list(linewidth = 1, alpha = 1))
  } else {
    ggplot2::guide_legend(
      nrow = legend_nrow, byrow = TRUE,
      override.aes = list(linewidth = 1, alpha = 1)
    )
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x = age_years, y = pred)) +
    ggplot2::geom_point(
      data = \(x) dplyr::filter(x, as.character(tissue) == "blood"),
      alpha = 0.15, size = 0.45, shape = 16, colour = "grey50"
    ) +
    ggplot2::geom_smooth(
      data = \(x) {
        x |>
          dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
          dplyr::filter(dplyr::n_distinct(age_years) >= 2) |>
          dplyr::ungroup()
      },
      ggplot2::aes(colour = tissue, linewidth = tissue == "blood"),
      method = "lm", formula = y ~ x, se = FALSE
    ) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.25) +
    ggplot2::scale_colour_manual(
      values = TISSUE_COLOURS[tissues], breaks = tissues, drop = FALSE
    ) +
    ggplot2::scale_linewidth_manual(values = c(`TRUE` = 1.0, `FALSE` = 0.35), guide = "none") +
    ggplot2::guides(colour = guide) +
    ggplot2::labs(
      x = xlab, y = ylab,
      colour = "Tissue", title = title
    ) +
    theme_multipanel +
    ggplot2::theme(
      legend.position = legend_position,
      legend.key.size = grid::unit(2.8, "mm")
    )
  if (isTRUE(fixed_coords)) {
    p <- p + ggplot2::coord_fixed()
  } else {
    p <- p + ggplot2::coord_cartesian(xlim = range(d$age_years, na.rm = TRUE), ylim = c(0, 100))
  }
  p
}

plot_strategy_c_bands <- function(fits_pooled, bands_pooled, TISSUE_COLOURS,
                                  show = c("iqr", "q95"), title = NULL,
                                  TISSUE_ORDER = names(TISSUE_COLOURS)) {
  show <- match.arg(show)
  tissues <- tissue_levels_present(bands_pooled$tissue, TISSUE_ORDER)
  line_data <- fits_pooled |>
    dplyr::filter(ok, tissue %in% tissues) |>
    dplyr::mutate(tissue = factor(tissue, tissues))
  band <- bands_pooled |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::mutate(tissue = factor(tissue, tissues))
  band$ymin <- if (show == "iqr") band$fitted_q25 else band$fitted_q025
  band$ymax <- if (show == "iqr") band$fitted_q75 else band$fitted_q975

  # Non-blood underneath; blood ribbon + line painted last with fixed colours
  band_other <- dplyr::filter(band, as.character(tissue) != "blood")
  band_blood <- dplyr::filter(band, as.character(tissue) == "blood")
  line_other <- dplyr::filter(line_data, as.character(tissue) != "blood")
  line_blood <- dplyr::filter(line_data, as.character(tissue) == "blood")
  age_rng <- range(band$age_years)
  blood_col <- unname(TISSUE_COLOURS[["blood"]])
  if (is.na(blood_col) || !nzchar(blood_col)) blood_col <- "grey40"

  # Legend seed first; other tissues visible but lighter; blood ribbon+line painted last
  legend_seed <- tibble::tibble(
    tissue = factor(tissues, tissues),
    x = NA_real_,
    y = NA_real_
  )

  ggplot2::ggplot() +
    ggplot2::geom_point(
      data = legend_seed,
      ggplot2::aes(x = x, y = y, colour = tissue),
      na.rm = TRUE, size = 0, show.legend = TRUE
    ) +
    # Other tissues: shallow ribbons + thin translucent medians (Panel E hierarchy)
    ggplot2::geom_segment(
      data = line_other,
      ggplot2::aes(
        x = age_rng[1], xend = age_rng[2],
        y = intercept + slope * age_rng[1],
        yend = intercept + slope * age_rng[2],
        colour = tissue
      ),
      alpha = 0.04, linewidth = 0.15, show.legend = FALSE
    ) +
    ggplot2::geom_ribbon(
      data = band_other,
      ggplot2::aes(x = age_years, ymin = ymin, ymax = ymax, fill = tissue),
      alpha = 0.2, colour = NA, show.legend = FALSE
    ) +
    ggplot2::geom_line(
      data = band_other,
      ggplot2::aes(x = age_years, y = fitted_median, colour = tissue),
      alpha = 0.45, linewidth = 0.35, show.legend = FALSE
    ) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.25) +
    # Blood on top only (z-order); keep ribbon moderate so others remain readable
    ggplot2::geom_ribbon(
      data = band_blood,
      ggplot2::aes(x = age_years, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE,
      fill = blood_col, alpha = 0.35, colour = NA, show.legend = FALSE
    ) +
    ggplot2::geom_segment(
      data = line_blood,
      ggplot2::aes(
        x = age_rng[1], xend = age_rng[2],
        y = intercept + slope * age_rng[1],
        yend = intercept + slope * age_rng[2]
      ),
      inherit.aes = FALSE,
      colour = blood_col, alpha = 0.12, linewidth = 0.30, show.legend = FALSE
    ) +
    ggplot2::geom_line(
      data = band_blood,
      ggplot2::aes(x = age_years, y = fitted_median),
      inherit.aes = FALSE,
      colour = blood_col, linewidth = 0.35, lineend = "round", show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(values = TISSUE_COLOURS, breaks = tissues, drop = FALSE) +
    ggplot2::scale_fill_manual(values = TISSUE_COLOURS, breaks = tissues, drop = FALSE, guide = "none") +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(linewidth = 1, alpha = 1, size = 2.2, shape = 16)
    )) +
    ggplot2::labs(
      x = "Actual age (years)", y = "Fitted predicted age (years)",
      colour = "Tissue",
      title = title,
      subtitle = if (show == "iqr") {
        "Shaded: IQR of fitted lines across repeats (blood on top)"
      } else {
        "Shaded: 2.5-97.5% across repeats (blood on top)"
      }
    ) +
    ggplot2::coord_cartesian(ylim = c(0, 100)) +
    theme_multipanel +
    ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(2.8, "mm"))
}

plot_predicted_age_per_donor <- function(d, TISSUE_COLOURS, TISSUE_ORDER = names(TISSUE_COLOURS)) {
  tissues <- tissue_levels_present(d$tissue, TISSUE_ORDER)
  d <- d |>
    dplyr::mutate(tissue = factor(as.character(tissue), levels = tissues))
  ggplot2::ggplot(d, ggplot2::aes(x = predicted_age, y = 0)) +
    ggplot2::geom_line(ggplot2::aes(group = donor), linewidth = 0.25) +
    ggplot2::geom_point(ggplot2::aes(colour = tissue), size = 1.2) +
    ggplot2::geom_point(
      data = dplyr::distinct(d, donor, age_years),
      ggplot2::aes(x = age_years), shape = 8, size = 1.2, stroke = 0.4
    ) +
    ggplot2::scale_colour_manual(
      values = TISSUE_COLOURS, breaks = tissues, drop = FALSE
    ) +
    ggplot2::facet_wrap(~donor, ncol = 1, strip.position = "left") +
    ggplot2::labs(x = "Predicted age (years)", y = NULL, colour = "Tissue") +
    theme_multipanel +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      strip.text.y.left = ggplot2::element_text(angle = 0, size = 6),
      panel.spacing.y = grid::unit(0.5, "mm"),
      legend.position = "right",
      legend.key.size = grid::unit(3, "mm")
    )
}

plot_tissue_box_metric <- function(d, y, ylab, TISSUE_COLOURS, tissue_labels,
                                   TISSUE_ORDER, href = NULL, blood_ref = NULL,
                                   title = NULL, show_y_axis = TRUE,
                                   zero_line = FALSE) {
  tissues <- tissue_levels_present(d$tissue, TISSUE_ORDER)
  order_lab <- tissue_labels |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::arrange(match(tissue, TISSUE_ORDER))
  lab_levels <- rev(order_lab$label)
  dd <- d |>
    dplyr::left_join(tissue_labels, by = "tissue") |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::mutate(
      label = factor(label, lab_levels),
      tissue = factor(tissue, tissues)
    )
  p <- ggplot2::ggplot(dd, ggplot2::aes(x = label, y = .data[[y]], fill = tissue)) +
    ggplot2::geom_boxplot(outlier.size = 0.25, linewidth = 0.25, na.rm = TRUE, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = TISSUE_COLOURS, breaks = tissues, drop = FALSE) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = ylab, title = title) +
    theme_multipanel +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 7, face = "bold", hjust = 0.5,
        margin = ggplot2::margin(b = 4)
      ),
      plot.margin = ggplot2::margin(4, 4, 2, 1)
    )
  # After coord_flip, geom_hline appears as a vertical reference line.
  if (isTRUE(zero_line)) {
    p <- p + ggplot2::geom_hline(
      yintercept = 0, linetype = "solid", linewidth = 0.25, colour = "grey20"
    )
  }
  if (!is.null(href)) {
    p <- p + ggplot2::geom_hline(yintercept = href, linetype = "dashed", linewidth = 0.3, colour = "grey20")
  }
  if (!is.null(blood_ref) && is.finite(blood_ref)) {
    p <- p + ggplot2::geom_hline(yintercept = blood_ref, linetype = "dotted", linewidth = 0.45, colour = "grey30")
  }
  if (!show_y_axis) {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  }
  p
}

plot_pearson_by_tissue <- function(perf_rep, tissue_labels, TISSUE_COLOURS, TISSUE_ORDER, LINEAGES) {
  tissues <- tissue_levels_present(perf_rep$tissue, TISSUE_ORDER)
  order_lab <- tissue_labels |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::arrange(match(tissue, TISSUE_ORDER))
  lab_levels <- rev(order_lab$label)
  perf_rep |>
    dplyr::filter(is.finite(pearson), tissue %in% tissues) |>
    dplyr::left_join(tissue_labels, by = "tissue") |>
    dplyr::mutate(
      label = factor(label, lab_levels),
      lineage = factor(lineage, LINEAGES),
      tissue = factor(tissue, tissues)
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = label, y = pearson, fill = tissue)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25) +
    ggplot2::geom_boxplot(outlier.size = 0.25, linewidth = 0.25, na.rm = TRUE, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = TISSUE_COLOURS, breaks = tissues, drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = c(-1, 0, 1), limits = c(-1, 1)) +
    ggplot2::facet_grid(. ~ lineage) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "Pearson r") +
    theme_multipanel +
    ggplot2::theme(
      panel.spacing.x = grid::unit(2, "mm"),
      strip.text = ggplot2::element_text(size = 7, face = "bold"),
      plot.margin = ggplot2::margin(1, 2, 2, 2)
    )
}

plot_fitted_line_variability <- function(band_summary_pooled, tissue_labels, TISSUE_COLOURS,
                                         TISSUE_ORDER, blood_ref = NULL, title = NULL,
                                         show_y_axis = TRUE, ylab = "years") {
  tissues <- tissue_levels_present(band_summary_pooled$tissue, TISSUE_ORDER)
  order_lab <- tissue_labels |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::arrange(match(tissue, TISSUE_ORDER))
  lab_levels <- rev(order_lab$label)
  dd <- band_summary_pooled |>
    dplyr::left_join(tissue_labels, by = "tissue") |>
    dplyr::filter(tissue %in% tissues) |>
    dplyr::mutate(
      label = factor(label, lab_levels),
      tissue = factor(tissue, tissues)
    )
  p <- ggplot2::ggplot(dd, ggplot2::aes(x = label, y = mean_band_width_iqr, colour = tissue)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = label, xend = label, y = 0, yend = mean_band_width_iqr),
      linewidth = 0.45, show.legend = FALSE
    ) +
    ggplot2::geom_point(size = 1.6, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = TISSUE_COLOURS, breaks = tissues, drop = FALSE) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08))) +
    ggplot2::labs(x = NULL, y = ylab, title = title) +
    theme_multipanel +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 7, face = "bold", hjust = 0.5,
                                         margin = ggplot2::margin(b = 4)),
      plot.margin = ggplot2::margin(4, 6, 2, 1)
    )
  if (!is.null(blood_ref) && is.finite(blood_ref)) {
    p <- p + ggplot2::geom_hline(yintercept = blood_ref, linetype = "dotted", linewidth = 0.45, colour = "grey30")
  }
  if (!show_y_axis) {
    p <- p + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  }
  p
}

# Tissues with no valid values for any of the five publication metrics.
empty_performance_tissues <- function(perf_rep_pooled, band_summary_pooled) {
  metric_ok <- perf_rep_pooled |>
    dplyr::group_by(tissue) |>
    dplyr::summarise(
      any_metric = any(is.finite(beta) | is.finite(alpha) | is.finite(MAE) | is.finite(residual_rms)),
      .groups = "drop"
    )
  band_ok <- band_summary_pooled |>
    dplyr::group_by(tissue) |>
    dplyr::summarise(any_band = any(is.finite(mean_band_width_iqr)), .groups = "drop")
  dplyr::full_join(metric_ok, band_ok, by = "tissue") |>
    dplyr::mutate(
      any_metric = dplyr::coalesce(any_metric, FALSE),
      any_band = dplyr::coalesce(any_band, FALSE)
    ) |>
    dplyr::filter(!any_metric & !any_band) |>
    dplyr::pull(tissue)
}

plot_performance_multipanel <- function(perf_rep_pooled, band_summary_pooled,
                                        tissue_labels, TISSUE_COLOURS, TISSUE_ORDER) {
  drop_tissues <- empty_performance_tissues(perf_rep_pooled, band_summary_pooled)
  if (length(drop_tissues)) {
    message(
      "Suppl II: excluding empty tissue rows with no valid estimates: ",
      paste(drop_tissues, collapse = ", ")
    )
  }
  perf_use <- perf_rep_pooled |> dplyr::filter(!tissue %in% drop_tissues)
  band_use <- band_summary_pooled |> dplyr::filter(!tissue %in% drop_tissues)
  order_use <- setdiff(TISSUE_ORDER, drop_tissues)

  blood_med <- perf_use |>
    dplyr::filter(tissue == "blood") |>
    dplyr::summarise(
      beta = stats::median(beta, na.rm = TRUE),
      alpha = stats::median(alpha, na.rm = TRUE),
      MAE = stats::median(MAE, na.rm = TRUE),
      residual_rms = stats::median(residual_rms, na.rm = TRUE)
    )
  blood_band <- band_use |>
    dplyr::filter(tissue == "blood") |>
    dplyr::pull(mean_band_width_iqr)
  blood_band <- if (length(blood_band)) blood_band[[1]] else NA_real_

  pA <- plot_tissue_box_metric(
    perf_use, "beta", "unitless", TISSUE_COLOURS, tissue_labels, order_use,
    href = 1, blood_ref = blood_med$beta, title = "Slope", show_y_axis = TRUE,
    zero_line = TRUE
  )
  pB <- plot_tissue_box_metric(
    perf_use, "alpha", "years", TISSUE_COLOURS, tissue_labels, order_use,
    href = 0, blood_ref = blood_med$alpha, title = "Intercept", show_y_axis = FALSE
  )
  pC <- plot_tissue_box_metric(
    perf_use, "MAE", "years", TISSUE_COLOURS, tissue_labels, order_use,
    blood_ref = blood_med$MAE, title = "MAE", show_y_axis = FALSE
  )
  pD <- plot_tissue_box_metric(
    perf_use, "residual_rms", "years", TISSUE_COLOURS, tissue_labels, order_use,
    blood_ref = blood_med$residual_rms, title = "Residual RMS", show_y_axis = FALSE
  )
  pE <- plot_fitted_line_variability(
    band_use, tissue_labels, TISSUE_COLOURS, order_use,
    blood_ref = blood_band, title = "Line IQR", show_y_axis = FALSE, ylab = "years"
  )

  # Tags placed above titles to avoid overlap with metric names
  list(pA, pB, pC, pD, pE) |>
    purrr::map2(LETTERS[1:5], \(p, tag) {
      p + ggplot2::labs(tag = tag) +
        ggplot2::theme(
          plot.tag = ggplot2::element_text(size = 9, face = "bold"),
          plot.tag.position = c(0, 1.02)
        )
    }) |>
    patchwork::wrap_plots(nrow = 1, widths = c(1.45, 1.05, 1.0, 1.05, 1.15)) &
    ggplot2::theme(plot.margin = ggplot2::margin(6, 4, 2, 2))
}

plot_vs_blood_forest <- function(rel_sum, TISSUE_COLOURS, TISSUE_ORDER, LINEAGES) {
  metrics_keep <- c("delta_E_beta", "delta_E_alpha", "delta_MAE", "delta_residual_rms", "log_ratio_residual_rms")
  dd <- rel_sum |>
    dplyr::filter(metric %in% metrics_keep) |>
    dplyr::mutate(
      tissue = factor(tissue, tissue_levels_present(tissue, TISSUE_ORDER)),
      lineage = factor(lineage, LINEAGES),
      metric = factor(metric, metrics_keep)
    )
  ggplot2::ggplot(dd, ggplot2::aes(x = median, y = tissue, colour = tissue)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = q25, xmax = q75), width = 0, linewidth = 0.6, alpha = 0.8) +
    ggplot2::geom_point(size = 1.2) +
    ggplot2::scale_colour_manual(values = TISSUE_COLOURS, guide = "none") +
    ggplot2::facet_grid(lineage ~ metric, scales = "free_x") +
    ggplot2::labs(
      x = "Tissue − blood (median across repeats; bars = IQR)",
      y = NULL,
      title = "Tissue versus external blood (internal supporting figure)"
    ) +
    theme_multipanel +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 5))
}

plot_rep_distance <- function(rep_sel, primary_scheme, rep_id) {
  sc <- rep_sel$scores |> dplyr::filter(scheme == primary_scheme)
  ggplot2::ggplot(sc, ggplot2::aes(x = repeat_id, y = distance)) +
    ggplot2::geom_point(ggplot2::aes(colour = repeat_id == rep_id | repeat_id == 1), size = 1.5) +
    ggplot2::geom_point(data = dplyr::filter(sc, repeat_id == rep_id), size = 2.5, shape = 1) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey50"), guide = "none") +
    ggplot2::labs(
      x = "Repeat", y = "Distance to median prediction profile (years)",
      title = "Strategy A: centrality of each repeat",
      subtitle = glue::glue("Open circle = selected repeat {rep_id}")
    ) +
    theme_multipanel
}

build_all_extension_plots <- function(panel_e_original, panel_e_A, panel_e_B,
                                      fits_pooled, bands_pooled, age_grid,
                                      panel_f_data, ensemble, perf_rep, perf_rep_pooled,
                                      donor_var, band_summary_lineage, band_summary_pooled,
                                      rel_sum, rep_sel, rep_id,
                                      tissue_labels, TISSUE_COLOURS, TISSUE_ORDER, LINEAGES,
                                      a0) {
  pub_labels <- simple_tissue_labels(TISSUE_ORDER, compact = FALSE)
  pub_labels_compact <- simple_tissue_labels(TISSUE_ORDER, compact = TRUE)

  p_orig <- plot_age_scatter(
    panel_e_original, TISSUE_COLOURS = TISSUE_COLOURS, TISSUE_ORDER = TISSUE_ORDER,
    title = "Original (repeat 1)"
  )
  p_A <- plot_age_scatter(
    panel_e_A, TISSUE_COLOURS = TISSUE_COLOURS, TISSUE_ORDER = TISSUE_ORDER,
    title = glue::glue("Strategy A (repeat {rep_id})")
  )
  p_B <- plot_age_scatter(
    panel_e_B, TISSUE_COLOURS = TISSUE_COLOURS, TISSUE_ORDER = TISSUE_ORDER,
    title = "Strategy B (median)"
  )
  p_C_iqr <- plot_strategy_c_bands(
    fits_pooled, bands_pooled, TISSUE_COLOURS, "iqr",
    title = "Strategy C (IQR of fitted lines across repeats)",
    TISSUE_ORDER = TISSUE_ORDER
  )
  p_C_95 <- plot_strategy_c_bands(
    fits_pooled, bands_pooled, TISSUE_COLOURS, "q95",
    title = "Strategy C (2.5–97.5% fitted-line band)",
    TISSUE_ORDER = TISSUE_ORDER
  )

  # Internal comparison: A/B/original only (Strategy C shown separately to avoid compression)
  p_compare <- (
    (p_orig + ggplot2::theme(legend.position = "none")) +
      (p_A + ggplot2::theme(legend.position = "none")) +
      (p_B + ggplot2::guides(
        colour = ggplot2::guide_legend(ncol = 1, override.aes = list(linewidth = 1))
      ) +
        ggplot2::theme(legend.position = "right", legend.key.size = grid::unit(2.5, "mm")))
  ) +
    patchwork::plot_layout(ncol = 3, guides = "collect") +
    patchwork::plot_annotation(title = "Panel E strategies A/B vs original (internal validation)") &
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 9, face = "bold"),
      legend.text = ggplot2::element_text(size = 5)
    )

  # Publication Panel E: Strategy B content, no methodological title
  p_E_main <- plot_age_scatter(
    panel_e_B, TISSUE_COLOURS = TISSUE_COLOURS, TISSUE_ORDER = TISSUE_ORDER,
    title = NULL
  )
  p_F <- plot_predicted_age_per_donor(panel_f_data, TISSUE_COLOURS, TISSUE_ORDER)

  # ---- Supplementary Figure I -------------------------------------------------
  # Shared tissue set: those with drawable fits or finite Pearson r (matches Panel B rows)
  tissues_fit <- ensemble |>
    dplyr::group_by(tissue, lineage) |>
    dplyr::filter(dplyr::n_distinct(age_years) >= 2) |>
    dplyr::ungroup() |>
    dplyr::pull(tissue) |>
    unique()
  tissues_pearson <- perf_rep |>
    dplyr::filter(is.finite(pearson)) |>
    dplyr::pull(tissue) |>
    unique()
  tissues_si <- tissue_levels_present(union(tissues_fit, tissues_pearson), TISSUE_ORDER)

  p_lineage_noleg <- plot_age_scatter(
    ensemble, by = c("tissue", "lineage"),
    TISSUE_COLOURS = TISSUE_COLOURS, TISSUE_ORDER = TISSUE_ORDER,
    legend_position = "none",
    xlab = "Actual age (years)",
    ylab = "Predicted age (years)",
    fixed_coords = FALSE,
    legend_tissues = tissues_si
  ) +
    ggplot2::facet_grid(~factor(lineage, LINEAGES), scales = "fixed") +
    ggplot2::theme(
      legend.position = "none",
      strip.text = ggplot2::element_text(
        size = 7, face = "bold", margin = ggplot2::margin(1, 1, 1, 1)
      ),
      plot.margin = ggplot2::margin(0, 2, 0, 2),
      axis.title = ggplot2::element_text(size = 7),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 2)),
      panel.spacing.x = grid::unit(1.2, "mm")
    )

  p_pearson <- plot_pearson_by_tissue(
    perf_rep |> dplyr::filter(tissue %in% tissues_si),
    pub_labels_compact, TISSUE_COLOURS, tissues_si, LINEAGES
  ) +
    # Lineage names already shown in Panel A strips; omit here to free vertical space
    # and prevent strip labels colliding with the shared legend.
    ggplot2::theme(
      strip.text = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, 2, 2, 2)
    )

  # 4 columns keeps compact labels fully inside a 180 mm canvas
  p_legend <- build_tissue_legend_plot(
    tissues_si, TISSUE_COLOURS, pub_labels_compact, ncol = 4L, title = "Tissue",
    col_pitch = 3.55, label_size = 1.95
  )

  p_lineage_tagged <- p_lineage_noleg +
    ggplot2::labs(tag = "A") +
    ggplot2::theme(
      plot.tag = ggplot2::element_text(size = 9, face = "bold"),
      plot.tag.position = c(0.01, 0.99),
      plot.margin = ggplot2::margin(2, 2, 0, 2)
    )
  p_pearson_tagged <- p_pearson +
    ggplot2::labs(tag = "B") +
    ggplot2::theme(
      plot.tag = ggplot2::element_text(size = 9, face = "bold"),
      plot.tag.position = c(0.01, 0.99),
      plot.margin = ggplot2::margin(1, 2, 2, 2)
    )

  p_supplI <- (p_lineage_tagged / p_legend / p_pearson_tagged) +
    patchwork::plot_layout(heights = c(1.55, 0.36, 1.35)) +
    patchwork::plot_annotation(
      theme = ggplot2::theme(plot.margin = ggplot2::margin(1, 4, 1, 2))
    )

  # Also keep a lineage-only export with bottom legend for internal use
  p_lineage <- p_lineage_noleg +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        nrow = 5, byrow = TRUE,
        override.aes = list(linewidth = 1, alpha = 1)
      )
    )

  # ---- Supplementary Figure II ------------------------------------------------
  p_perf <- plot_performance_multipanel(
    perf_rep_pooled, band_summary_pooled,
    pub_labels_compact, TISSUE_COLOURS, TISSUE_ORDER
  )

  p_mae_lin <- perf_rep |>
    dplyr::filter(is.finite(MAE)) |>
    dplyr::left_join(pub_labels_compact, by = "tissue") |>
    dplyr::mutate(
      label = factor(label, rev(pub_labels_compact$label[pub_labels_compact$tissue %in% unique(tissue)])),
      lineage = factor(lineage, LINEAGES),
      tissue = factor(tissue, tissue_levels_present(tissue, TISSUE_ORDER))
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = label, y = MAE, fill = tissue)) +
    ggplot2::geom_boxplot(outlier.size = 0.25, linewidth = 0.25, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = TISSUE_COLOURS) +
    ggplot2::facet_grid(. ~ lineage) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = "MAE (years)", title = "Lineage-resolved MAE across repeats (internal)") +
    theme_multipanel

  p_forest <- plot_vs_blood_forest(rel_sum, TISSUE_COLOURS, TISSUE_ORDER, LINEAGES)
  p_dist <- plot_rep_distance(rep_sel, rep_sel$primary_scheme, rep_id)

  list(
    plot_rds = list(
      Plot___fig4_panelE_predicted_vs_actual_age = p_E_main,
      Plot___fig4_panelF_predicted_age_per_donor = p_F,
      Plot___fig4_suppl_panelE_predicted_vs_actual_age_by_clock = p_lineage_noleg,
      Plot___fig4_suppl_panelE_pearson_by_tissue = p_pearson,
      Plot___fig4_suppl_panelE_cross_tissue_performance = p_perf,
      Plot___fig4_suppl_figure_I = p_supplI,
      Plot___fig4_suppl_panelE_vs_blood_forest = p_forest
    ),
    export = list(
      panelE_original_repeat1 = list(plot = p_orig, width = 120, height = 95),
      panelE_strategyA = list(plot = p_A, width = 120, height = 95),
      panelE_strategyB = list(plot = p_B, width = 120, height = 95),
      panelE_main_publication = list(plot = p_E_main, width = 120, height = 95),
      panelE_strategyC_iqr = list(plot = p_C_iqr, width = 140, height = 110),
      panelE_strategyC_q95 = list(plot = p_C_95, width = 140, height = 110),
      panelE_strategy_comparison = list(plot = p_compare, width = 210, height = 95),
      panelF_verified = list(plot = p_F, width = 120, height = 80),
      strategyA_repeat_distances = list(plot = p_dist, width = 160, height = 70),
      supplI_lineage_scatter_strategyB = list(plot = p_lineage, width = 180, height = 95),
      supplI_pearson_boxplots = list(plot = p_pearson, width = 180, height = 105),
      supplI_combined = list(plot = p_supplI, width = 180, height = 170),
      supplII_cross_tissue_performance = list(plot = p_perf, width = 185, height = 128),
      supplII_mae_by_lineage = list(plot = p_mae_lin, width = 180, height = 110),
      suppl_vs_blood_forest = list(plot = p_forest, width = 180, height = 200)
    ),
    meta = list(
      supplII_excluded_tissues = empty_performance_tissues(perf_rep_pooled, band_summary_pooled)
    )
  )
}
