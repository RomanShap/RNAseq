# 09_de_as_overlap_plots.R
#
# Step 09: Compare DE genes vs AS genes per KO and draw Venn diagrams + AS event/gene stats plot.
#
# Requires:
#   - FILTERED_EVENTS (from step 01)
#   - cfg$de_as_overlap$enabled (TRUE/FALSE)
#   - cfg$de_as_overlap$de_results_rds (path to DE_results_list.rds)
#
# Optional config:
#   - cfg$de_as_overlap$de_padj_max (default 0.05)
#   - cfg$de_as_overlap$de_abs_lfc_min (default 0)
#   - cfg$de_as_overlap$de_gene_col (default NULL)
#   - cfg$de_as_overlap$map_ensembl_to_symbol (default FALSE)
#   - cfg$de_as_overlap$plot_venn (default TRUE)
#   - cfg$de_as_overlap$verbose (default FALSE)

.run_step09 <- function() {

  message("Step 09: DE vs AS gene overlap (Venn + stats)")

  # --- Guard: safe sourcing ---------------------------------------------------
  if (!exists("cfg", inherits = TRUE) || is.null(cfg$de_as_overlap) || !isTRUE(cfg$de_as_overlap$enabled)) {
    message("cfg$de_as_overlap$enabled is FALSE (or missing); skipping step 09")
    return(invisible(NULL))
  }

  if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
    stop("FILTERED_EVENTS is missing; run step 01 first")
  }
  filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

  # --- Output dir (local, avoids collisions with other steps) ----------------
  step09_output <- ensure_dir(PROJECT_ROOT, "output", "03_c_de_as_overlap")
  venn_dir <- ensure_dir(step09_output, "venn")

  # --- Config ----------------------------------------------------------------
  de_rds <- cfg$de_as_overlap$de_results_rds

  if (!is.character(de_rds) || length(de_rds) != 1L || !nzchar(de_rds) || !file.exists(de_rds)) {
    warning("DE results RDS not found/invalid at cfg$de_as_overlap$de_results_rds; skipping step 09")
    return(invisible(NULL))
  }

  padj_max    <- cfg$de_as_overlap$de_padj_max
  abs_lfc_min <- cfg$de_as_overlap$de_abs_lfc_min
  gene_col_de <- cfg$de_as_overlap$de_gene_col
  map_to_sym  <- isTRUE(cfg$de_as_overlap$map_ensembl_to_symbol)

  plot_venn <- if (is.null(cfg$de_as_overlap$plot_venn)) TRUE else isTRUE(cfg$de_as_overlap$plot_venn)
  verbose   <- isTRUE(cfg$de_as_overlap$verbose)

  if (is.null(padj_max)) padj_max <- 0.05
  if (is.null(abs_lfc_min)) abs_lfc_min <- 0
  if (is.null(gene_col_de) || identical(gene_col_de, "") || identical(gene_col_de, "null")) {
    gene_col_de <- NULL
  }

  # Use shared Venn helper from 99_utils.R

  # --- Helpers ---------------------------------------------------------------
  pick_first_col <- function(df, candidates) {
    hit <- intersect(candidates, names(df))
    if (length(hit)) hit[1L] else NA_character_
  }

  infer_event_type <- function(event_id) {
    et <- rep(NA_character_, length(event_id))
    et[grepl("^HsaEX",   event_id)] <- "EX"
    et[grepl("^HsaINT",  event_id)] <- "INT"
    et[grepl("^HsaALTA", event_id)] <- "ALTA"
    et[grepl("^HsaALTD", event_id)] <- "ALTD"
    et
  }

  get_as_genes <- function(df) {
    gene_col <- intersect(c("GENE", "GeneName", "GENEID"), names(df))
    if (!length(gene_col)) return(character(0))
    unique(stats::na.omit(as.character(df[[gene_col[1L]]])))
  }

  get_de_genes <- function(df,
                           padj_max = 0.05,
                           abs_lfc_min = 0,
                           gene_col_preferred = NULL,
                           map_ensembl_to_symbol = FALSE) {

    if (!is.data.frame(df)) return(character(0))

    padj_col <- intersect(c("padj", "FDR", "adj.P.Val"), names(df))
    lfc_col  <- intersect(c("log2FoldChange", "logFC"), names(df))

    gene_col <- character(0)
    if (!is.null(gene_col_preferred) && gene_col_preferred %in% names(df)) {
      gene_col <- gene_col_preferred
    } else {
      gene_col <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(df))
      if (length(gene_col)) gene_col <- gene_col[1L]
    }

    keep <- rep(TRUE, nrow(df))
    if (length(padj_col)) {
      keep <- keep & !is.na(df[[padj_col[1L]]]) & (df[[padj_col[1L]]] <= padj_max)
    }
    if (length(lfc_col) && is.finite(abs_lfc_min) && abs_lfc_min > 0) {
      keep <- keep & !is.na(df[[lfc_col[1L]]]) & (abs(df[[lfc_col[1L]]]) >= abs_lfc_min)
    }

    df2 <- df[keep, , drop = FALSE]

    if (length(gene_col) == 1L) {
      return(unique(stats::na.omit(as.character(df2[[gene_col]]))))
    }

    rn <- stats::na.omit(rownames(df2))
    if (!length(rn)) return(character(0))

    if (isTRUE(map_ensembl_to_symbol) && any(grepl("^ENSG", rn))) {

      rn_clean <- sub("\\..*$", "", rn)

      if (requireNamespace("AnnotationDbi", quietly = TRUE) &&
          requireNamespace("org.Hs.eg.db", quietly = TRUE)) {

        mapped <- AnnotationDbi::mapIds(
          x         = org.Hs.eg.db::org.Hs.eg.db,
          keys      = rn_clean,
          column    = "SYMBOL",
          keytype   = "ENSEMBL",
          multiVals = "first"
        )

        mapped <- unique(stats::na.omit(as.character(mapped)))
        return(mapped)
      } else {
        warning("Ensembl->SYMBOL mapping requested but org.Hs.eg.db / AnnotationDbi not available; using rownames as-is.")
      }
    }

    unique(as.character(rn))
  }

  # --- Load DE object --------------------------------------------------------
  de_obj <- readRDS(de_rds)

  # Filter a single DE table: padj < 0.05 and abs(log2FoldChange) >= 1
  filter_de_table <- function(df,
                              padj_max = 0.05,
                              abs_lfc_min = 1,
                              padj_col = "padj",
                              lfc_col  = "log2FoldChange") {
    if (!is.data.frame(df)) stop("filter_de_table(): input must be a data.frame.")

    if (!padj_col %in% colnames(df)) stop(sprintf("Missing column: '%s'", padj_col))
    if (!lfc_col  %in% colnames(df)) stop(sprintf("Missing column: '%s'", lfc_col))

    keep <- !is.na(df[[padj_col]]) &
            !is.na(df[[lfc_col]])  &
            df[[padj_col]] < padj_max &
            abs(df[[lfc_col]]) >= abs_lfc_min

    df[keep, , drop = FALSE]
  }

  # Filter a DE object while preserving its type (list stays list, df stays df)
  filter_de_obj <- function(de_obj,
                            padj_max = 0.05,
                            abs_lfc_min = 1,
                            padj_col = "padj",
                            lfc_col  = "log2FoldChange") {

    if (is.data.frame(de_obj)) {
      return(filter_de_table(de_obj,
                            padj_max = padj_max,
                            abs_lfc_min = abs_lfc_min,
                            padj_col = padj_col,
                            lfc_col  = lfc_col))
    }

    if (is.list(de_obj)) {
      # Apply only to data.frame elements; keep other elements unchanged (if any)
      out <- de_obj
      for (nm in names(out)) {
        if (is.data.frame(out[[nm]])) {
          out[[nm]] <- filter_de_table(out[[nm]],
                                      padj_max = padj_max,
                                      abs_lfc_min = abs_lfc_min,
                                      padj_col = padj_col,
                                      lfc_col  = lfc_col)
        }
      }
      return(out)
    }

    stop("filter_de_obj(): de_obj must be either a data.frame or a list of data.frames.")
  }

  # --- usage (overwrites the SAME object) ---
  de_obj <- filter_de_obj(de_obj, padj_max = 0.05, abs_lfc_min = 1)

  # --- Build gene sets -------------------------------------------------------
  as_genes <- lapply(filtered_tables, get_as_genes)

  if (is.list(de_obj) && !is.data.frame(de_obj) && !is.null(names(de_obj))) {
    de_genes <- lapply(
      de_obj,
      get_de_genes,
      padj_max = padj_max,
      abs_lfc_min = abs_lfc_min,
      gene_col_preferred = gene_col_de,
      map_ensembl_to_symbol = map_to_sym
    )
  } else if (is.data.frame(de_obj)) {
    warning("DE RDS is a single data.frame (not a named list). No per-KO split possible.")
    de_genes <- list(
      DE = get_de_genes(
        de_obj,
        padj_max = padj_max,
        abs_lfc_min = abs_lfc_min,
        gene_col_preferred = gene_col_de,
        map_ensembl_to_symbol = map_to_sym
      )
    )
  } else {
    stop("Unsupported DE object format in RDS: expected named list or data.frame.")
  }

  # Normalize DE condition names to canonical display names (e.g. EWSR1 -> EWS)
  if (exists("cfg_shared", envir = .GlobalEnv) &&
      !is.null(get("cfg_shared", envir = .GlobalEnv)$conditions)) {
    canon_names <- normalize_condition_names(
      names(de_genes),
      get("cfg_shared", envir = .GlobalEnv)$conditions
    )
    names(de_genes) <- canon_names
  }

  conds <- intersect(names(as_genes), names(de_genes))


  if (!length(conds)) {
    warning("No matching condition names between AS and DE objects; skipping step 09.")
    return(invisible(NULL))
  }

  # --- AS event/gene stats plot (written ONLY to step09_output) --------------
  as_stats_rows <- list()

  for (cond in names(filtered_tables)) {

    df <- filtered_tables[[cond]]
    if (!is.data.frame(df) || !nrow(df)) next

    gene_col  <- pick_first_col(df, c("GENE", "GeneName", "GENEID"))
    event_col <- pick_first_col(df, c("EVENT", "Event", "event"))
    dpsi_col  <- pick_first_col(df, c("E[dPsi]", "dPSI", "deltaPSI", "DeltaPSI", "E.dPsi"))

    if (is.na(gene_col) || is.na(event_col)) next

    tmp <- df[, c(gene_col, event_col, dpsi_col), drop = FALSE]
    names(tmp) <- c("GENE", "EVENT", "dPSI")

    tmp$event_type <- infer_event_type(as.character(tmp$EVENT))
    tmp <- tmp[!is.na(tmp$event_type), , drop = FALSE]

    if (!all(is.na(tmp$dPSI))) {
      tmp$direction <- ifelse(tmp$dPSI >= 0, "pos", "neg")
    } else {
      tmp$direction <- "all"
    }

    tmp$condition <- cond

    ev <- tmp |>
      dplyr::group_by(condition, event_type, direction) |>
      dplyr::summarise(n_events = dplyr::n_distinct(EVENT), .groups = "drop")

    gn <- tmp |>
      dplyr::group_by(condition, event_type) |>
      dplyr::summarise(n_genes = dplyr::n_distinct(GENE), .groups = "drop")

    as_stats_rows[[cond]] <- list(ev = ev, gn = gn)
  }

  as_events_df <- dplyr::bind_rows(lapply(as_stats_rows, `[[`, "ev"))
  as_genes_df  <- dplyr::bind_rows(lapply(as_stats_rows, `[[`, "gn"))

  if (nrow(as_events_df) && nrow(as_genes_df)) {

    as_stats_tsv <- file.path(step09_output, "AS_event_gene_stats.tsv")
    as_stats_out <- dplyr::full_join(as_events_df, as_genes_df, by = c("condition", "event_type"))
    readr::write_tsv(as_stats_out, as_stats_tsv)

    etype_levels <- c("EX", "INT", "ALTA", "ALTD")
    as_events_df$event_type <- factor(as_events_df$event_type, levels = etype_levels)
    as_genes_df$event_type  <- factor(as_genes_df$event_type,  levels = etype_levels)

    # Colorblind-friendly (Okabe–Ito): pos=orange, neg=blue
    dir_cols <- c(pos = "#E69F00", neg = "#0072B2", all = "grey70")

    # # Build the two plots with identical facet structure and margins
    # p_events_base <- ggplot(as_events_df, aes(x = n_events, y = event_type, fill = direction)) +
    #   geom_col(position = "stack", width = 0.75) +
    #   facet_wrap(~ condition, ncol = 1, scales = "fixed") +
    #   scale_fill_manual(values = dir_cols, name = "dPSI sign") +  # ASCII title -> no 'mbcsToSbcs' warnings
    #   labs(title = "Differential AS events", x = "Event number", y = NULL) +
    #   theme_minimal(base_size = 12) +
    #   theme(
    #     legend.position = "bottom",
    #     strip.text      = element_text(face = "bold"),
    #     plot.margin     = ggplot2::margin(5.5, 5.5, 5.5, 5.5)
    #   )

    # p_genes_base <- ggplot(as_genes_df, aes(x = n_genes, y = event_type)) +
    #   geom_col(fill = "grey70", width = 0.75) +
    #   facet_wrap(~ condition, ncol = 1, scales = "fixed") +
    #   labs(title = "Associated genes", x = "Gene number", y = NULL) +
    #   theme_minimal(base_size = 12) +
    #   theme(
    #     strip.text  = element_text(face = "bold"),
    #     plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 5.5)
    #   )

    # # Extract legend from the left plot and place it under the combined figure
    # extract_legend_grob <- function(p) {
    #   g <- ggplot2::ggplotGrob(p)
    #   idx <- which(vapply(g$grobs, function(x) x$name, character(1)) == "guide-box")
    #   if (!length(idx)) return(NULL)
    #   g$grobs[[idx[1L]]]
    # }

    # legend_grob <- extract_legend_grob(p_events_base)

    # # Remove legends inside panels so facet row heights match -> rows align
    # p_events <- p_events_base + theme(legend.position = "none")
    # p_genes  <- p_genes_base  + theme(legend.position = "none")

    # plot_out <- file.path(step_output, "AS_event_gene_stats.png")
    # n_cond   <- length(unique(as_events_df$condition))
    # fig_h    <- max(4, 1.8 * n_cond + 2)

    # if (requireNamespace("gridExtra", quietly = TRUE) && !is.null(legend_grob)) {
    #   top_row <- gridExtra::arrangeGrob(p_events, p_genes, ncol = 2, widths = c(2.2, 1))
    #   g <- gridExtra::arrangeGrob(top_row, legend_grob, ncol = 1, heights = c(1, 0.12))
    #   ggplot2::ggsave(plot_out, g, width = 11, height = fig_h + 0.8, dpi = 300)
    # } else if (requireNamespace("gridExtra", quietly = TRUE)) {
    #   # If no legend grob is present for some reason, still align by removing legends
    #   g <- gridExtra::arrangeGrob(p_events, p_genes, ncol = 2, widths = c(2.2, 1))
    #   ggplot2::ggsave(plot_out, g, width = 11, height = fig_h, dpi = 300)
    # } else {
    #   # Fallback: save two separate plots
    #   ggplot2::ggsave(sub("\\.png$", "_events.png", plot_out), p_events, width = 7, height = fig_h, dpi = 300)
    #   ggplot2::ggsave(sub("\\.png$", "_genes.png",  plot_out), p_genes,  width = 4, height = fig_h, dpi = 300)
    # }
    # --- Single aligned plot (one ggplot) ---------------------------------------
    # This guarantees row alignment because both columns share the same facet rows.

    etype_levels <- c("EX", "INT", "ALTA", "ALTD")

    # Keep stable ordering
    cond_levels <- unique(as_events_df$condition)
    as_events_df$condition <- factor(as_events_df$condition, levels = cond_levels)
    as_genes_df$condition  <- factor(as_genes_df$condition,  levels = cond_levels)

    as_events_df$event_type <- factor(as_events_df$event_type, levels = etype_levels)
    as_genes_df$event_type  <- factor(as_genes_df$event_type,  levels = etype_levels)

    # Ensure all event types exist in all facets (so y layout is identical)
    if (requireNamespace("tidyr", quietly = TRUE)) {
      as_events_df <- tidyr::complete(
        as_events_df,
        condition,
        event_type,
        direction,
        fill = list(n_events = 0)
      )
      as_genes_df <- tidyr::complete(
        as_genes_df,
        condition,
        event_type,
        fill = list(n_genes = 0)
      )
    }

    # Colorblind-friendly: neg=blue, pos=orange (Okabe–Ito)
    dir_cols <- c(neg = "#0072B2", pos = "#E69F00", all = "grey70")

    # Two columns in the same plot
    as_events_df$panel <- "Differential AS events"
    as_genes_df$panel  <- "Associated genes"
    panel_levels <- c("Differential AS events", "Associated genes")
    as_events_df$panel <- factor(as_events_df$panel, levels = panel_levels)
    as_genes_df$panel  <- factor(as_genes_df$panel,  levels = panel_levels)

    p_both <- ggplot2::ggplot() +
      # Left column: events (stacked by sign)
      ggplot2::geom_col(
        data = as_events_df,
        ggplot2::aes(x = n_events, y = event_type, fill = direction),
        width = 0.75
      ) +
      # Right column: genes (grey)
      ggplot2::geom_col(
        data = as_genes_df,
        ggplot2::aes(x = n_genes, y = event_type),
        fill = "grey70",
        width = 0.75
      ) +
      ggplot2::facet_grid(
        condition ~ panel,
        scales = "free_x",
        space  = "free_x"
      ) +
      ggplot2::scale_fill_manual(values = dir_cols, name = "dPSI sign", breaks = c("neg", "pos")) +
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        legend.position = "bottom",
        strip.text.x    = ggplot2::element_text(face = "bold", size = 16),
        strip.text.y    = ggplot2::element_text(face = "bold"),
        panel.spacing.x = grid::unit(2, "lines")
      )

    plot_out <- file.path(step09_output, "AS_event_gene_stats.png")

    n_cond   <- length(unique(as_events_df$condition))
    fig_h    <- max(4, 1.8 * n_cond + 2)

    ggplot2::ggsave(plot_out, p_both, width = 11, height = fig_h, dpi = 300)
    # message("Saved AS event/gene stats plot to: ", plot_out)

    message("Saved AS event/gene stats plot(s) to: ", plot_out)

  }
  # --- Venn + overlap stats --------------------------------------------------
  stats_rows <- list()

  for (cond in conds) {

    as_set <- unique(as_genes[[cond]])
    de_set <- unique(de_genes[[cond]])
    ov     <- intersect(as_set, de_set)

    stats_rows[[cond]] <- data.frame(
      condition   = cond,
      as_events   = nrow(filtered_tables[[cond]]),
      as_genes    = length(as_set),
      de_genes    = length(de_set),
      overlap     = length(ov),
      overlap_as  = if (length(as_set)) length(ov) / length(as_set) else NA_real_,
      overlap_de  = if (length(de_set)) length(ov) / length(de_set) else NA_real_,
      stringsAsFactors = FALSE
    )

    if (isTRUE(plot_venn)) {
      venn_out <- file.path(venn_dir, sprintf("Venn_DE_vs_AS_%s.png", cond))
      save_venn(
        sets = list(DE = de_set, AS = as_set),
        outfile = venn_out,
        fills = c("#0072B2", "#E69F00")  # Okabe–Ito: blue/orange
      )
      if (verbose) message("Saved Venn: ", venn_out)
    }
  }
  
  stats_df <- dplyr::bind_rows(stats_rows)
  stats_tsv <- file.path(step09_output, "DE_AS_overlap_stats.tsv")
  readr::write_tsv(stats_df, stats_tsv)

  message("Step 09 completed")
  invisible(NULL)
}

.run_step09()
rm(.run_step09)
# stop("Step 09 completed")