# Figure 4c supplementary tables: B-lineage Venn counts and ORA gene-term matrix.
# Reads a local cache when present; otherwise rebuilds from the gene-hypothesis
# table and the B-lineage brms stores.

FIG4C_POPULATIONS <- c(plasma = "V1_plasma", `b memory` = "V1_b.memory", `b naive` = "V1_b.naive")
FIG4C_POP_LABELS <- c(plasma = "Plasma", `b memory` = "Memory B", `b naive` = "Naïve B")
FIG4C_QUERIES <- list(
  plasma_memory = c("plasma", "b memory"),
  plasma_naive = c("plasma", "b naive"),
  memory_naive = c("b memory", "b naive"),
  plasma_memory_naive = c("plasma", "b memory", "b naive")
)
FIG4C_QUERY_LABELS <- c(
  plasma_memory = "Plasma ∩ Memory B",
  plasma_naive = "Plasma ∩ Naïve B",
  memory_naive = "Memory B ∩ Naïve B",
  plasma_memory_naive = "Plasma ∩ Memory B ∩ Naïve B"
)
FIG4C_PAIR_QUERIES <- names(FIG4C_QUERIES)[1:3]
FIG4C_FOCUS <- c("GO:BP", "CP:REACTOME")
FIG4C_FOCUS_LABELS <- c(`GO:BP` = "GO BP", `CP:REACTOME` = "Reactome")
FIG4C_ALPHA <- 0.05
FIG4C_MIN_GS <- 10L
FIG4C_MAX_GS <- 500L

fig4c_inclusive_overlap <- function(membership, pops) {
  membership |>
    dplyr::filter(vapply(ct_set, function(s) all(pops %in% s), logical(1))) |>
    dplyr::pull(.feature)
}

fig4c_direction_ok <- function(feature, pops, supported_rows) {
  rows <- supported_rows |> dplyr::filter(.feature == feature, cell_type %in% pops)
  if (!nrow(rows) || !setequal(unique(rows$cell_type), pops)) return(FALSE)
  if (any(!is.finite(rows$estimate) | rows$estimate == 0)) return(FALSE)
  length(unique(sign(rows$estimate))) == 1
}

fig4c_to_entrez <- function(ensembl, gene_map) {
  unique(stats::na.omit(gene_map$entrez[match(ensembl, gene_map$ensembl)]))
}

fig4c_gene_map <- function(ensembl) {
  cand <- AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db, keys = ensembl, keytype = "ENSEMBL",
    columns = c("ENTREZID", "SYMBOL")
  ) |>
    tibble::as_tibble() |>
    dplyr::rename(ensembl = ENSEMBL, entrez = ENTREZID, symbol = SYMBOL) |>
    dplyr::filter(!is.na(entrez))
  cand |>
    dplyr::group_by(ensembl) |>
    dplyr::slice_min(as.integer(entrez), n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
}

fig4c_term_label <- function(id) {
  x <- id |>
    stringr::str_remove("^(GOBP|REACTOME)_") |>
    stringr::str_replace_all("_", " ") |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("\\b(dna|rna|atr|ner|tc|cd4|g1|g2|s|m|t)\\b", toupper)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}

fig4c_tested_rosters <- function() {
  cache_path <- path_fig4_cache("panel_c", "tested_gene_rosters.rds")
  if (file.exists(cache_path)) return(readRDS(cache_path))
  root <- path_brms_model_root()
  if (is.null(root) || !requireNamespace("targets", quietly = TRUE)) {
    stop("Set BRMS_MODEL_ROOT to rebuild the B-lineage tested-gene rosters.", call. = FALSE)
  }
  rosters <- lapply(names(FIG4C_POPULATIONS), function(ct) {
    store <- file.path(root, FIG4C_POPULATIONS[[ct]], "_targets")
    tests <- targets::tar_read_raw("hypothesis_age_monotonic", store = store) |>
      tidyr::unnest(hypothesis_age_monotonic) |>
      dplyr::filter(component == "fixed", is.finite(estimate), is.finite(ci_lower), is.finite(ci_upper))
    unique(tests$.feature)
  })
  names(rosters) <- names(FIG4C_POPULATIONS)
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(rosters, cache_path)
  rosters
}

fig4c_ora <- function(query_entrez, gene_sets, universe = NULL) {
  purrr::map_dfr(c("C2", "C5"), function(collection) {
    sets <- gene_sets |> dplyr::filter(gs_collection == collection)
    background <- unique(as.character(sets$ncbi_gene))
    if (!is.null(universe)) background <- intersect(background, universe)
    query <- intersect(query_entrez, background)
    set_genes <- split(as.character(sets$ncbi_gene), sets$gs_name)
    set_genes <- lapply(set_genes, function(g) intersect(g, background))
    set_size <- lengths(set_genes)
    keep <- names(set_size)[set_size >= FIG4C_MIN_GS & set_size <= FIG4C_MAX_GS]
    n_eligible <- length(keep)
    hit <- keep[vapply(keep, function(id) any(query %in% set_genes[[id]]), logical(1))]
    if (!length(hit)) return(tibble::tibble())
    n <- length(query)
    M <- length(background)
    rows <- lapply(hit, function(id) {
      genes <- intersect(query, set_genes[[id]])
      k <- length(genes)
      K <- set_size[[id]]
      tibble::tibble(
        ID = id,
        gs_collection = collection,
        Count = k,
        GeneRatio = paste(k, n, sep = "/"),
        BgRatio = paste(K, M, sep = "/"),
        geneID = paste(genes, collapse = "/"),
        pvalue = stats::phyper(k - 1, K, M - K, n, lower.tail = FALSE),
        n_size_eligible = n_eligible
      )
    })
    dplyr::bind_rows(rows) |>
      dplyr::mutate(
        p.adjust = stats::p.adjust(pvalue, method = "BH"),
        p_adjust_all_eligible = stats::p.adjust(pvalue, method = "BH", n = dplyr::first(n_size_eligible))
      )
  })
}

compute_fig4c_si <- function() {
  gene_hyp_df <- load_gene_hypothesis_table()
  fixed_supported <- gene_hyp_df |>
    dplyr::filter(component == "fixed", !is.na(cell_type), cell_type != "cytotoxic")
  membership <- fixed_supported |>
    dplyr::group_by(.feature) |>
    dplyr::summarise(ct_set = list(sort(unique(cell_type))), .groups = "drop")

  b_lineage_sets <- lapply(names(FIG4C_POPULATIONS), function(ct) {
    fig4c_inclusive_overlap(membership, ct)
  })
  names(b_lineage_sets) <- unname(FIG4C_POP_LABELS[names(FIG4C_POPULATIONS)])
  plasma_set <- b_lineage_sets$Plasma
  memory_set <- b_lineage_sets$`Memory B`
  naive_set <- b_lineage_sets$`Naïve B`
  triple_n <- length(Reduce(intersect, b_lineage_sets))
  venn_counts <- tibble::tibble(
    region = c(
      "Plasma only", "Memory B only", "Naïve B only",
      "Plasma ∩ Memory B only", "Plasma ∩ Naïve B only", "Memory B ∩ Naïve B only",
      "Plasma ∩ Memory B ∩ Naïve B"
    ),
    n = c(
      length(setdiff(plasma_set, union(memory_set, naive_set))),
      length(setdiff(memory_set, union(plasma_set, naive_set))),
      length(setdiff(naive_set, union(plasma_set, memory_set))),
      length(setdiff(intersect(plasma_set, memory_set), naive_set)),
      length(setdiff(intersect(plasma_set, naive_set), memory_set)),
      length(setdiff(intersect(memory_set, naive_set), plasma_set)),
      triple_n
    )
  )

  query_genes <- lapply(FIG4C_QUERIES, function(pops) {
    genes <- fig4c_inclusive_overlap(membership, pops)
    genes[vapply(genes, fig4c_direction_ok, logical(1), pops = pops, supported_rows = fixed_supported)]
  })

  rosters <- fig4c_tested_rosters()
  backgrounds <- lapply(FIG4C_QUERIES, function(pops) Reduce(intersect, rosters[pops]))
  gene_map <- fig4c_gene_map(sort(unique(unlist(rosters))))
  entrez_symbol <- gene_map |> dplyr::distinct(entrez, symbol)

  gene_sets <- msigdbr::msigdbr(species = "Homo sapiens") |>
    dplyr::filter(gs_collection %in% c("C2", "C5")) |>
    dplyr::distinct(gs_collection, gs_subcollection, gs_name, ncbi_gene)
  term_info <- gene_sets |> dplyr::distinct(gs_collection, gs_subcollection, gs_name)

  ora_collection <- purrr::imap_dfr(query_genes, function(genes, q) {
    fig4c_ora(fig4c_to_entrez(genes, gene_map), gene_sets) |> dplyr::mutate(query = q, background = "collection")
  }) |>
    dplyr::left_join(term_info, by = c("gs_collection", "ID" = "gs_name"))
  ora_tested <- purrr::imap_dfr(query_genes, function(genes, q) {
    fig4c_ora(
      fig4c_to_entrez(genes, gene_map), gene_sets,
      universe = fig4c_to_entrez(backgrounds[[q]], gene_map)
    ) |> dplyr::mutate(query = q, background = "tested")
  }) |>
    dplyr::left_join(term_info, by = c("gs_collection", "ID" = "gs_name"))

  compare_focus <- dplyr::bind_rows(ora_collection, ora_tested) |>
    dplyr::filter(gs_subcollection %in% FIG4C_FOCUS) |>
    dplyr::select(background, query, gs_collection, gs_subcollection, ID, Count, GeneRatio, BgRatio,
                  pvalue, p.adjust, p_adjust_all_eligible, geneID) |>
    tidyr::pivot_wider(
      id_cols = c(query, gs_collection, gs_subcollection, ID),
      names_from = background,
      values_from = c(Count, GeneRatio, BgRatio, pvalue, p.adjust, p_adjust_all_eligible, geneID),
      names_glue = "{.value}_{background}"
    ) |>
    dplyr::rename(
      p_adjust_collection = p.adjust_collection,
      p_adjust_tested = p.adjust_tested,
      p_adjust_tested_all_eligible = p_adjust_all_eligible_tested
    ) |>
    dplyr::mutate(
      Count = dplyr::coalesce(Count_collection, Count_tested),
      geneID = dplyr::coalesce(geneID_collection, geneID_tested),
      support = dplyr::case_when(
        p_adjust_collection < FIG4C_ALPHA | p_adjust_tested < FIG4C_ALPHA ~ "significant",
        TRUE ~ "not significant"
      )
    )

  matrix_terms <- ora_collection |>
    dplyr::semi_join(
      compare_focus |> dplyr::filter(query %in% FIG4C_PAIR_QUERIES, support != "not significant"),
      by = c("query", "ID")
    ) |>
    dplyr::mutate(
      gene_key = vapply(strsplit(geneID, "/"), function(x) paste(sort(x), collapse = "/"), ""),
      set_size = as.integer(sub("/.*", "", BgRatio))
    ) |>
    dplyr::group_by(query, gene_key) |>
    dplyr::arrange(p.adjust, set_size, ID, .by_group = TRUE) |>
    dplyr::mutate(representative_ID = dplyr::first(ID), terms_with_same_genes = dplyr::n()) |>
    dplyr::ungroup() |>
    dplyr::left_join(compare_focus, by = c("query", "ID", "gs_collection", "gs_subcollection"))

  symbols_of <- function(entrez_ids) {
    paste(entrez_symbol$symbol[match(entrez_ids, entrez_symbol$entrez)], collapse = "/")
  }
  matrix_terms_out <- matrix_terms |>
    dplyr::filter(ID == representative_ID) |>
    dplyr::arrange(match(query, FIG4C_PAIR_QUERIES), p_adjust_collection) |>
    dplyr::transmute(
      overlap = FIG4C_QUERY_LABELS[query],
      query,
      query_genes = lengths(query_genes)[query],
      representative_ID = ID,
      term = vapply(ID, fig4c_term_label, ""),
      gs_collection, gs_subcollection,
      terms_with_same_genes,
      contributors = Count,
      genes = vapply(strsplit(geneID, "/"), symbols_of, ""),
      p_adjust_collection, p_adjust_tested, p_adjust_tested_all_eligible
    )

  list(
    b_lineage_sets = b_lineage_sets,
    venn_counts = venn_counts,
    matrix_terms = matrix_terms_out
  )
}

load_fig4c_si <- function() {
  cache_path <- path_fig4_cache("panel_c", "fig4c_si.rds")
  if (file.exists(cache_path)) return(readRDS(cache_path))
  message("Figure 4c SI cache missing; rebuilding Venn counts and ORA matrix")
  value <- compute_fig4c_si()
  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(value, cache_path)
  utils::write.csv(value$venn_counts, path_fig4_cache("panel_c", "b_lineage_venn_region_counts.csv"), row.names = FALSE)
  utils::write.csv(value$matrix_terms, path_fig4_cache("panel_c", "gene_term_matrix_terms.csv"), row.names = FALSE)
  value
}

plot_fig4c_venn <- function(b_lineage_sets) {
  futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
  venn_grob <- VennDiagram::venn.diagram(
    x = b_lineage_sets, filename = NULL, disable.logging = TRUE,
    fill = c("#1b9e77", "#d95f02", "#7570b3"), alpha = 0.45,
    col = "grey35", lwd = 1, cex = 0.95, cat.cex = 0.95,
    cat.fontface = "plain", cat.dist = c(0.055, 0.055, 0.045), margin = 0.05
  )
  ggplotify::as.ggplot(grid::grobTree(venn_grob)) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 1, "mm"))
}

plot_fig4c_matrix <- function(matrix_terms) {
  overlap_levels <- unique(matrix_terms$overlap)
  query_size_labels <- stats::setNames(
    paste0(overlap_levels, "\n(", matrix_terms$query_genes[match(overlap_levels, matrix_terms$overlap)], " genes)"),
    overlap_levels
  )
  matrix_rows <- matrix_terms |>
    dplyr::mutate(
      collection = unname(FIG4C_FOCUS_LABELS[gs_subcollection]),
      row_label = paste0(
        term, " (", collection, ") · ", contributors, " genes",
        ifelse(terms_with_same_genes > 1, paste0(" · ", terms_with_same_genes, " terms"), "")
      ),
      row_label = stringr::str_wrap(row_label, 45),
      row_label = factor(row_label, levels = rev(unique(row_label))),
      overlap = factor(query_size_labels[as.character(overlap)], levels = query_size_labels)
    )
  gene_order <- matrix_rows |>
    dplyr::transmute(overlap, gene = strsplit(genes, "/")) |>
    tidyr::unnest(gene) |>
    dplyr::summarise(
      rows = dplyr::n(),
      first_pair = min(match(as.character(overlap), levels(matrix_rows$overlap))),
      .by = gene
    ) |>
    dplyr::arrange(first_pair, dplyr::desc(rows), gene) |>
    dplyr::pull(gene)
  incidence <- matrix_rows |>
    dplyr::select(overlap, row_label, contributors, genes) |>
    tidyr::expand_grid(gene = gene_order) |>
    dplyr::mutate(
      member = mapply(function(g, s) g %in% strsplit(s, "/")[[1]], gene, genes),
      gene = factor(gene, levels = gene_order)
    )
  analysis_labels <- c(
    p_adjust_collection = "Collection\nhit-term",
    p_adjust_tested = "Tested\nhit-term",
    p_adjust_tested_all_eligible = "Tested\nall-eligible"
  )
  sig_labels <- c("adj. P < 0.05", "adj. P ≥ 0.05")
  p_cells <- matrix_rows |>
    dplyr::select(overlap, row_label, dplyr::all_of(names(analysis_labels))) |>
    tidyr::pivot_longer(dplyr::all_of(names(analysis_labels)), names_to = "analysis", values_to = "p_adjust") |>
    dplyr::mutate(
      column = factor(analysis_labels[analysis], levels = analysis_labels),
      significant = factor(ifelse(p_adjust < FIG4C_ALPHA, sig_labels[1], sig_labels[2]), levels = sig_labels),
      label = vapply(p_adjust, function(v) format(signif(v, 2), scientific = FALSE, drop0trailing = TRUE), "")
    )
  matrix_theme <- theme_multipanel +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      legend.position = "bottom", panel.spacing.y = grid::unit(1.5, "mm")
    )
  p_matrix <- ggplot2::ggplot(incidence, ggplot2::aes(gene, row_label)) +
    ggplot2::geom_tile(ggplot2::aes(fill = member), colour = "white", linewidth = 0.3) +
    ggplot2::scale_fill_manual(
      values = c(`TRUE` = "#2c5d7c", `FALSE` = "grey93"), breaks = "TRUE",
      labels = "Query gene annotated to term", name = NULL
    ) +
    ggplot2::facet_grid(overlap ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(x = NULL, y = NULL) +
    matrix_theme +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
      strip.text.y = ggplot2::element_blank()
    )
  p_significance <- ggplot2::ggplot(p_cells, ggplot2::aes(column, row_label)) +
    ggplot2::geom_tile(ggplot2::aes(fill = significant), colour = "white", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = label, colour = significant), size = 2) +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#c0392b", "grey93"), sig_labels), drop = FALSE, name = "BH-adjusted P") +
    ggplot2::scale_colour_manual(values = stats::setNames(c("white", "grey20"), sig_labels), guide = "none") +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::facet_grid(overlap ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(x = "Background, BH family", y = NULL) +
    matrix_theme +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), strip.text.y = ggplot2::element_text(angle = 0, hjust = 0))
  p_matrix + p_significance + patchwork::plot_layout(widths = c(length(gene_order), 11), guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}
