# Figure helpers shared by the two plasma niche figure reports. Panels are drawn
# at print size (183 mm wide page), so text is 4-8 pt and lines are thin.

theme_niche <- function() {
  ggplot2::theme_bw() +
    ggplot2::theme(
      text = ggplot2::element_text(size = 6),
      axis.text = ggplot2::element_text(size = 6),
      axis.title = ggplot2::element_text(size = 7, margin = ggplot2::margin()),
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(linewidth = 0.2),
      axis.ticks = ggplot2::element_line(linewidth = 0.2),
      legend.position = "none",
      plot.margin = ggplot2::margin(0.5, 0.5, 0.5, 0.5)
    )
}

theme_map <- function() {
  ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "none",
      plot.margin = ggplot2::margin(0.5, 0.5, 0.5, 0.5),
      panel.spacing = grid::unit(0, "pt")
    )
}

legend_below <- function(ncol) {
  list(
    ggplot2::guides(colour = ggplot2::guide_legend(
      ncol = ncol, title = NULL, override.aes = list(size = 2, alpha = 1)
    )),
    ggplot2::theme(
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 5),
      legend.key.size = grid::unit(2.5, "mm")
    )
  )
}

# ---- UMAPs ---------------------------------------------------------------------

plot_subtype_map <- function(meta, colors, size = 0.1, alpha = 0.7) {
  ggplot2::ggplot(meta, ggplot2::aes(.data$UMAP_1, .data$UMAP_2, colour = .data$subtype)) +
    ggrastr::geom_point_rast(
      shape = 16, stroke = 0, size = size, alpha = alpha, raster.dpi = 600
    ) +
    ggplot2::scale_colour_manual(values = colors) +
    theme_map()
}

# One map per level of `split`. Cells outside the highlighted subtypes, and
# cells without an adjusted score, are grey. Colours are squished at the 2nd and
# 98th percentiles.
plot_score_maps <- function(meta, score, subtypes, split,
                            size = 0.25, background_size = 0.8 * size,
                            show_split = TRUE, gap = grid::unit(0, "pt")) {
  meta$score <- score
  meta$split <- split
  meta <- meta[!is.na(split), ]
  shown <- meta$subtype %in% subtypes
  limits <- stats::quantile(meta$score[shown], c(0.02, 0.98), na.rm = TRUE)
  ggplot2::ggplot(meta[shown, ], ggplot2::aes(.data$UMAP_1, .data$UMAP_2)) +
    ggrastr::geom_point_rast(
      data = meta[!shown, ], fill = "grey88", shape = 21, stroke = 0,
      size = background_size, alpha = 0.35, raster.dpi = 600
    ) +
    ggrastr::geom_point_rast(
      ggplot2::aes(fill = .data$score), shape = 21, stroke = 0,
      size = size, alpha = 0.9, raster.dpi = 600
    ) +
    ggplot2::scale_fill_gradientn(
      colours = rev(RColorBrewer::brewer.pal(11, "Spectral")),
      limits = unname(limits), oob = scales::squish, na.value = "grey75"
    ) +
    ggplot2::facet_wrap(~split, nrow = 1, drop = FALSE) +
    ggplot2::coord_cartesian(expand = FALSE) +
    theme_map() +
    ggplot2::theme(
      panel.spacing.x = gap,
      strip.text = if (show_split) {
        ggplot2::element_text(size = 6, colour = "grey20")
      } else {
        ggplot2::element_blank()
      }
    )
}

module_title <- function(title, subtitle) {
  list(
    ggplot2::labs(title = title, subtitle = subtitle),
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        size = 7, face = "bold", hjust = 0.5, margin = ggplot2::margin(b = 2)
      ),
      plot.subtitle = ggplot2::element_text(
        size = 6, hjust = 0.5, colour = "grey30", margin = ggplot2::margin(b = 2)
      )
    )
  )
}

# ---- Pseudobulk box plots --------------------------------------------------------

plot_score_boxes <- function(profile_scores, x, y, colors, labels = ggplot2::waiver()) {
  ggplot2::ggplot(
    profile_scores,
    ggplot2::aes(.data[[x]], .data[[y]], fill = .data$subtype)
  ) +
    ggplot2::geom_boxplot(
      position = ggplot2::position_dodge(width = 0.8),
      alpha = 0.9, outlier.shape = NA, linewidth = 0.1, median.linewidth = 0.1
    ) +
    ggplot2::geom_point(
      position = ggplot2::position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8, seed = 1),
      size = 0.4, alpha = 0.45, shape = 16, stroke = 0
    ) +
    ggplot2::scale_fill_manual(values = colors) +
    ggplot2::scale_x_discrete(name = NULL, labels = labels) +
    ggplot2::scale_y_continuous(
      name = "UCell",
      labels = function(v) sub("^(-?)0\\.", "\\1.", scales::label_number(drop0trailing = TRUE)(v))
    ) +
    theme_niche()
}

# ---- Enrichment curves -------------------------------------------------------------

plot_gsea_curve <- function(fit, pathway_id, label, nes) {
  index <- match(pathway_id, fit$ID)
  title <- paste0(label, " | NES=", round(nes, 2))
  enrichplot::gseaplot2(
    fit, index, title = title, base_size = 5, rel_heights = c(1.4, 0.4), subplots = 1:2
  ) |>
    purrr::map(function(panel) {
      panel$layers <- purrr::map(panel$layers, function(layer) {
        if (inherits(layer$geom, "GeomLinerange")) layer$aes_params$linewidth <- 0.1
        if (inherits(layer$geom, "GeomLine")) layer$aes_params$linewidth <- 0.25
        layer
      })
      panel + ggplot2::theme(
        axis.line = ggplot2::element_line(linewidth = 0.1),
        axis.ticks = ggplot2::element_blank(),
        axis.text = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_blank(),
        axis.title = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(size = 6)
      )
    }) |>
    patchwork::wrap_plots(ncol = 1)
}

# Curves of the pathways in the rows of `calls`, titled by its `label` column, two
# per line.
plot_gsea_grid <- function(gsea, calls, title) {
  purrr::pmap(
    dplyr::select(calls, "database", "subtype", "pathway_id", "label", "NES"),
    function(database, subtype, pathway_id, label, NES) {
      plot_gsea_curve(gsea[[database]][[subtype]], pathway_id, label, NES)
    }
  ) |>
    patchwork::wrap_plots(ncol = 2) |>
    panel_title(title)
}

# ---- Communication ---------------------------------------------------------------------

# Axes with plasma cells as sender or receiver at p < 0.05, counted per pathway.
# A pathway side is kept with at least three such axes or one at FDR < 0.05, up
# to nine per side. A black outline marks a tile holding an axis at FDR < 0.05.
# Arrows show the direction (into or out of plasma cells); a circle is autocrine.
plot_plasma_axes <- function(axes, cell_type_order, title, up_label, down_label) {
  axes <- axes |>
    dplyr::filter(
      .data$source == "plasma" | .data$target == "plasma", .data$p_value < 0.05
    ) |>
    dplyr::mutate(
      partner = dplyr::if_else(.data$source == "plasma", .data$target, .data$source),
      side = sign(.data$estimate),
      passes = .data$fdr < 0.05
    )
  kept <- axes |>
    dplyr::summarise(
      n = dplyr::n(), best_p = min(.data$p_value), passes = any(.data$passes),
      .by = c("pathway_name", "side")
    ) |>
    dplyr::filter(.data$n >= 3 | .data$passes) |>
    dplyr::slice_min(.data$best_p, n = 9, with_ties = FALSE, by = "side")
  axes <- axes |>
    dplyr::semi_join(kept, by = c("pathway_name", "side")) |>
    dplyr::mutate(partner = factor(.data$partner, intersect(cell_type_order, .data$partner)))

  pathway_order <- axes |>
    dplyr::summarise(
      n = dplyr::n(), best_p = min(.data$p_value),
      side = if (sum(.data$side) < 0) -1 else 1,
      .by = "pathway_name"
    ) |>
    dplyr::arrange(.data$side, .data$side * .data$n, .data$best_p) |>
    dplyr::pull("pathway_name")

  tiles <- axes |>
    dplyr::summarise(
      n = dplyr::n(), passes = any(.data$passes),
      incoming = any(.data$source != "plasma"),
      outgoing = any(.data$target != "plasma"),
      .by = c("pathway_name", "partner", "side")
    ) |>
    dplyr::arrange(.data$pathway_name, .data$side, .data$partner) |>
    dplyr::mutate(
      centre = .data$side * (cumsum(.data$n) - .data$n / 2), .by = c("pathway_name", "side")
    ) |>
    dplyr::mutate(
      pathway_name = factor(.data$pathway_name, pathway_order),
      y = as.numeric(.data$pathway_name)
    )
  arrows <- dplyr::bind_rows(
    dplyr::filter(tiles, .data$incoming) |> dplyr::mutate(tilt = 0.25),
    dplyr::filter(tiles, .data$outgoing) |> dplyr::mutate(tilt = -0.25)
  ) |>
    # Two arrows share a tile that holds both directions.
    dplyr::mutate(
      x = .data$centre - ifelse(.data$incoming & .data$outgoing, sign(.data$tilt) * 0.25, 0)
    )

  colors <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(
    nlevels(axes$partner)
  ) |>
    rlang::set_names(levels(axes$partner))
  colors[names(colors) == "plasma"] <- "grey75"
  extent <- tiles |>
    dplyr::summarise(n = sum(.data$n), .by = c("pathway_name", "side")) |>
    dplyr::summarise(n = max(.data$n), .by = "side")
  reach <- function(side) max(extent$n[extent$side == side], 0)

  ggplot2::ggplot(tiles, ggplot2::aes(.data$centre, .data$pathway_name)) +
    ggplot2::geom_tile(
      ggplot2::aes(
        width = .data$n, fill = .data$partner,
        colour = .data$passes, linewidth = .data$passes
      ),
      height = 0.8
    ) +
    ggplot2::geom_segment(
      data = arrows,
      ggplot2::aes(
        x = .data$x - 0.22, xend = .data$x + 0.22,
        y = .data$y + .data$tilt, yend = .data$y - .data$tilt
      ),
      inherit.aes = FALSE, linewidth = 0.25, colour = "grey10",
      arrow = grid::arrow(length = grid::unit(0.7, "mm"), type = "closed")
    ) +
    ggplot2::geom_point(
      data = dplyr::filter(tiles, !.data$incoming, !.data$outgoing),
      shape = 1, size = 1.1, stroke = 0.25, colour = "grey10"
    ) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey30") +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
    ggplot2::scale_linewidth_manual(values = c(`TRUE` = 0.375, `FALSE` = 0.15), guide = "none") +
    ggplot2::scale_fill_manual(values = colors, name = "Partner") +
    ggplot2::scale_x_continuous(
      labels = abs, breaks = scales::breaks_pretty(),
      limits = c(-reach(-1), max(reach(1), 1)),
      expand = ggplot2::expansion(mult = c(0.02, 0.05))
    ) +
    ggplot2::labs(
      title = title, y = NULL,
      x = paste0("Axes ", down_label, " (\u2190) / ", up_label, " (\u2192)")
    ) +
    ggplot2::theme_minimal(base_size = 5) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(linewidth = 0.15),
      axis.ticks.length = grid::unit(0.5, "mm"),
      axis.text.y = ggplot2::element_text(size = 4.2),
      axis.text.x = ggplot2::element_text(size = 4.5),
      axis.title.x = ggplot2::element_text(size = 4.5),
      legend.text = ggplot2::element_text(size = 4.5),
      legend.key.size = grid::unit(2.2, "mm"),
      plot.margin = ggplot2::margin(1, 1, 1, 1)
    )
}

# B lineage, epithelium, stroma, myeloid, then T and NK cells.
order_cell_types <- function(types, epithelial) {
  types <- sort(unique(types))
  lineage <- dplyr::case_when(
    types %in% c("b naive", "b memory", "plasma") ~ 1,
    types %in% epithelial ~ 2,
    types == "stromal" ~ 3,
    types %in% c("macrophage", "cd14 mono", "cd16 mono", "cdc", "pdc", "mast", "granulocyte") ~ 4,
    TRUE ~ 5
  )
  types[order(lineage)]
}

# ---- Page layout ----------------------------------------------------------------------------

# Each panel is wrapped, so a legend cannot take width from its neighbour.
figure_row <- function(..., widths) {
  patchwork::wrap_plots(
    purrr::map(list(...), function(panel) patchwork::wrap_elements(full = panel)),
    nrow = 1, widths = widths
  )
}

panel_title <- function(panel, title) {
  panel + patchwork::plot_annotation(
    title = title,
    theme = ggplot2::theme(
      plot.title = ggplot2::element_text(size = 8, face = "bold", hjust = 0.5)
    )
  )
}
