# 99_utils_as.R
#
# Splicing-specific helper functions for the alternative splicing pipeline.
# These functions complement the general utilities provided in shared/99_utils.R.
# They provide routines for reading VAST‑TOOLS output, filtering splicing events,
# splitting by event type and direction, computing summary metrics and building
# membership matrices for UpSet diagrams.  All functions are written in
# modular form and use tidyverse packages for ease of manipulation.

## Load required packages ------------------------------------------------------
suppressed_pkgs <- c("dplyr", "readr", "stringr", "purrr", "tidyr", "ggplot2")
suppressMessages(lapply(suppressed_pkgs, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required but not installed", pkg))
  }
  library(pkg, character.only = TRUE)
}))

## read_vast_tools_tables ------------------------------------------------------
#' Read VAST‑TOOLS splicing tables for each condition.
#'
#' This function expects that `vast_tools_dir` contains one diff_*.tab file per set containing differential 
#' splicing metrics. And one INCLUSION*.tab file with global PSI values per sample. The
#' function reads all tables into a named list of data frames.
#'
#' @param vast_dir Character.  Path to the directory with VAST‑TOOLS results.
#' @param sets A named list where names are conditions and values are sample IDs.
#' @return A named list of data frames keyed by condition.
read_vast_tools_tables <- function(vast_dir, sets) {
  # Read VAST-TOOLS diff_*.tab tables for each KO condition.
  # We assume files such as:
  #   diff_EWSR1KO_vs_WT.tab
  #   diff_FUSKO_vs_WT.tab
  #   diff_TAF15KO_vs_WT.tab
  # and condition names like "EWSR1", "FUS", "TAF15" in cfg$sets.

  vast_dir   <- normalizePath(vast_dir, mustWork = TRUE)
  cond_names <- names(sets)

  # Use only non-WT conditions (WT is the reference, no diff_WT_vs_WT)
  ko_conds <- setdiff(cond_names, c("WT", "Control", "CTRL"))
  if (!length(ko_conds)) {
    stop("No non-WT conditions found in cfg$sets; cannot map to diff_*.tab files.")
  }

  tab_files <- list.files(vast_dir, pattern = "\\.tab$", full.names = TRUE)
  if (!length(tab_files)) {
    stop("No .tab files found in VAST-TOOLS directory: ", vast_dir)
  }

  tables <- list()

  for (cond in ko_conds) {
    # Look for diff_* file that contains the condition name (e.g. EWSR1, FUS, TAF15)
    pattern <- paste0("^diff_.*", cond, ".*\\.tab$")
    matches <- tab_files[grepl(pattern, basename(tab_files), ignore.case = TRUE)]

    if (!length(matches)) {
      warning(
        "No diff_*.tab file found for condition ", cond,
        " in ", vast_dir, "; this condition will be skipped."
      )
      next
    }

    file <- matches[1L]
    message("Reading VAST-TOOLS diff table for ", cond, ": ", basename(file))
    df <- suppressMessages(readr::read_tsv(file, col_types = cols()))
    tables[[cond]] <- df
  }

  if (!length(tables)) {
    stop("Could not read any diff_*.tab files for the conditions in cfg$sets.")
  }

  return(tables)
}

read_vast_inclusion_table <- function(vast_dir) {
  # Minimal helper: ensure there are .tab files and one of them starts with "INCLUSION",
  # then read that one.

  vast_dir <- normalizePath(vast_dir, mustWork = TRUE)

  tab_files <- list.files(vast_dir, pattern = "\\.tab$", full.names = TRUE)
  if (!length(tab_files)) {
    stop("No .tab files found in VAST-TOOLS directory: ", vast_dir)
  }

  incl_idx   <- grepl("^INCLUSION", basename(tab_files), ignore.case = TRUE)
  incl_files <- tab_files[incl_idx]

  if (!length(incl_files)) {
    stop(
      "No .tab files starting with 'INCLUSION' found in: ", vast_dir,
      "\nCurrent .tab files: ", paste(basename(tab_files), collapse = ", ")
    )
  }

  file <- incl_files[1L]
  message("Reading VAST-TOOLS inclusion file: ", basename(file))

  df <- suppressMessages(readr::read_tsv(file, col_types = cols()))
  return(df)
}



## filter_splicing_events ------------------------------------------------------
#' Filter splicing events by MV and ΔPSI thresholds and expression status.
#'
#' Each event table is expected to contain at least the following columns:
#' * `MV[dPsi]_at_0.95` – the multi‑variate ΔPSI threshold at 95% confidence.
#' * `E[dPsi]` or `dPsi` – the observed ΔPSI.
#' * `EVENT` – the event identifier (e.g. HsaEX001234).
#' * Gene identifier (`GeneName` or `GENEID`).
#' Additional columns holding per‑sample PSI values are allowed and will be
#' retained.  Events are kept if they meet all of the following criteria:
#' 1. `MV[dPsi]_at_0.95 >= mv_threshold` (if the column exists).
#' 2. `abs(E[dPsi] or dPsi) >= dpsi_threshold` (if the column exists).
#' 3. At least `min_valid_calls` replicate PSI values are non‑NA.
#' 4. If `expressed_only` is TRUE and `expressed_genes` is supplied, the event's
#'    gene must be present in `expressed_genes`.
#'
#' @param df Data frame of events for a single condition.
#' @param mv_threshold Numeric.  Minimum MV.dPsi threshold.
#' @param dpsi_threshold Numeric.  Minimum absolute ΔPSI.
#' @param expressed_only Logical.  Whether to restrict to events in expressed genes.
#' @param expressed_genes Character vector of gene names that are reliably expressed.
#' @param min_valid_calls Integer.  Minimum number of non‑NA PSI calls across replicates.
#' @return Filtered data frame of splicing events.
filter_splicing_events <- function(df,
                                   mv_threshold,
                                   dpsi_threshold,
                                   expressed_only = FALSE,
                                   expressed_genes = NULL,
                                   min_valid_calls = 2L,
                                   gene_col = "GENE") {
  # Minimal filter tailored to VAST diff_*.tab format:
  #   GENE, EVENT, <KO_sample>, <WT_sample>, E[dPsi], MV[dPsi]_at_0.95
  # plus possibly a few extra columns.
  n <- nrow(df)
  if (!n) {
    return(df)
  }

  ## 1) Detect dPSI and MV columns -------------------------------------------

  # dPSI column (e.g. "E[dPsi]")
  dpsi_cols <- grep("dPsi", names(df), value = TRUE, ignore.case = TRUE)
  if (!length(dpsi_cols)) {
    warning("No dPSI column detected; skipping ΔPSI filtering")
    dpsi_col <- NULL
  } else {
    dpsi_col <- dpsi_cols[1L]
  }
  # MV column (e.g. "MV[dPsi]_at_0.95")
  mv_cols <- grep("^MV", names(df), value = TRUE, ignore.case = TRUE)
  if (!length(mv_cols)) {
    warning("No MV column detected; skipping MV filtering")
    mv_col <- NULL
  } else {
    mv_col <- mv_cols[1L]
  }

  ## 2) Determine PSI-like sample columns ------------------------------------

  numeric_cols <- names(df)[vapply(df, is.numeric, logical(1))]
  psi_cols <- setdiff(numeric_cols, c(dpsi_col, mv_col))

  if (length(psi_cols)) {
    non_na_calls <- rowSums(!is.na(dplyr::select(df, dplyr::all_of(psi_cols))))
  } else {
    non_na_calls <- rep(NA_integer_, n)
  }

  ## 3) Expression filter (symbols vs expressed_genes) -----------------------

  keep_expr <- rep(TRUE, n)
  if (expressed_only && !is.null(expressed_genes)) {
    if (!gene_col %in% names(df)) {
      stop("Column '", gene_col, "' not found in diff table.")
    }
    keep_expr <- df[[gene_col]] %in% expressed_genes
  }
  message("Total genes in table: ", length(unique(df[[gene_col]])))
  message("Genes after expression filter: ", length(unique(df[[gene_col]][keep_expr])))
  message(sprintf(
    "Expression filter: keeping %d out of %d events",
    sum(keep_expr), n
  ))
  
  ## 4) dPSI and MV filters ---------------------------------------------------

  if (is.null(dpsi_col)) {
    keep_dpsi <- rep(TRUE, n)
  } else {
    keep_dpsi <- abs(df[[dpsi_col]]) >= dpsi_threshold
  }

  if (is.null(mv_col)) {
    keep_mv <- rep(TRUE, n)
  } else {
    keep_mv <- df[[mv_col]] >= mv_threshold
  }

  ## 5) Minimum number of valid PSI calls ------------------------------------

  keep_calls <- is.na(non_na_calls) | (non_na_calls >= min_valid_calls)

  ## 6) Combine all filters (vectorised AND) ----------------------------------

  keep <- keep_expr & keep_dpsi & keep_mv & keep_calls

  df_filtered <- df[keep, , drop = FALSE]

  return(df_filtered)
}


## split_event_types -----------------------------------------------------------
#' Split a splicing table into categories by event type.
#'
#' Event identifiers typically begin with a prefix indicating the type (e.g.
#' "HsaEX" for exon skipping, "HsaINT" for intron retention, "HsaALTA" for
#' alternative acceptor and "HsaALTD" for alternative donor).  This function
#' uses regular expressions to classify events into EX, INT, ALTA, ALTD.  Any
#' event not matching these patterns is assigned to the "OTHER" category.
#'
#' @param df Data frame of splicing events.
#' @return A named list of data frames, one per event type.
split_event_types <- function(df) {
  df <- df %>% mutate(
    event_type = case_when(
      str_detect(EVENT, "EX") ~ "EX",
      str_detect(EVENT, "INT") ~ "INT",
      str_detect(EVENT, "ALTA") ~ "ALTA",
      str_detect(EVENT, "ALTD") ~ "ALTD",
      TRUE ~ "OTHER"
    )
  )
  split(df, df$event_type)
}

## split_by_direction ----------------------------------------------------------
#' Divide events into all, positive and negative ΔPSI subsets.
#'
#' Uses the first available ΔPSI column to determine the sign.  Events with
#' missing ΔPSI are included only in the "all" subset.
#'
#' @param df Data frame of splicing events.
#' @return A list with elements `all`, `pos` and `neg`.
split_by_direction <- function(df) {
  # dpsi_col <- intersect(c("E.dPsi.", "dPsi", "DeltaPSI"), names(df))
  dpsi_col <- intersect(
    c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"),
    names(df)
  )

  if (length(dpsi_col) == 0) {
    warning("No dPSI column detected; returning only 'all' subset")
    return(list(all = df, pos = df[0, ], neg = df[0, ]))
  }
  dcol <- dpsi_col[1]
  list(
    all = df,
    pos = df %>% filter(.data[[dcol]] > 0),
    neg = df %>% filter(.data[[dcol]] < 0)
  )
}

## compute_splicing_metrics -----------------------------------------------------
#' Compute summary metrics for a filtered splicing table.
#'
#' Produces a tibble with counts of events, counts of positive/negative
#' ΔPSI events, mean and median MV and |ΔPSI| values and any other simple
#' statistics that may be useful for QC.
#'
#' @param df Data frame of filtered splicing events.
#' @return A one‑row tibble of summary metrics.
compute_splicing_metrics <- function(df) {
  # dpsi_col <- intersect(c("E.dPsi.", "dPsi", "DeltaPSI"), names(df))
  # mv_col <- intersect(c("MV.dPsi._at_0.95", "MV"), names(df))
  dpsi_col <- intersect(
    c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"),
    names(df)
  )
  mv_col <- intersect(
    c("MV.dPsi._at_0.95", "MV[dPsi]_at_0.95", "MV"),
    names(df)
  )

  n_total <- nrow(df)
  n_pos <- if (length(dpsi_col) > 0) sum(df[[dpsi_col[1]]] > 0, na.rm = TRUE) else NA_integer_
  n_neg <- if (length(dpsi_col) > 0) sum(df[[dpsi_col[1]]] < 0, na.rm = TRUE) else NA_integer_
  mean_mv <- if (length(mv_col) > 0) mean(df[[mv_col[1]]], na.rm = TRUE) else NA_real_
  median_mv <- if (length(mv_col) > 0) median(df[[mv_col[1]]], na.rm = TRUE) else NA_real_
  mean_abs_dpsi <- if (length(dpsi_col) > 0) mean(abs(df[[dpsi_col[1]]]), na.rm = TRUE) else NA_real_
  median_abs_dpsi <- if (length(dpsi_col) > 0) median(abs(df[[dpsi_col[1]]]), na.rm = TRUE) else NA_real_
  tibble::tibble(
    total_events = n_total,
    positive_events = n_pos,
    negative_events = n_neg,
    mean_mv = mean_mv,
    median_mv = median_mv,
    mean_abs_dpsi = mean_abs_dpsi,
    median_abs_dpsi = median_abs_dpsi
  )
}

## build_event_membership_matrix ------------------------------------------------
#' Build a binary membership matrix from a list of event identifiers.
#'
#' Given a named list of event ID vectors (typically one per condition),
#' constructs a data frame with rows corresponding to all unique event IDs and
#' columns corresponding to conditions.  Values are 1 if the event is present
#' in that condition and 0 otherwise.  The resulting matrix can be passed to
#' plotting functions such as `plot_upset_complex()` from shared/99_utils.R.
#'
#' @param event_sets Named list of character vectors (event IDs).
#' @return A data frame of 0/1 membership (events × conditions).
build_event_membership_matrix <- function(event_sets) {
  all_events <- unique(unlist(event_sets))
  mat <- lapply(event_sets, function(ev) as.integer(all_events %in% ev)) %>%
    bind_cols() %>%
    setNames(names(event_sets))
  mat <- cbind(EVENT = all_events, mat)
  return(as.data.frame(mat))
}

# ## plot_event_upset -------------------------------------------------------------
# #' Create an UpSet plot for splicing events.
# #'
# #' This is a convenience wrapper around `plot_upset_complex()` defined in
# #' shared/99_utils.R.  It accepts a binary membership matrix (as produced by
# #' `build_event_membership_matrix()`) and constructs an UpSet plot with
# #' default options suitable for splicing events.
# #'
# #' @param membership_matrix Data frame with event IDs and binary membership.
# #' @param title Character.  Title for the plot.
# #' @param output_path Character.  File path to save the plot (PNG format).
# #' @param colors Named vector of colours for conditions.
# #' @return Invisibly returns the ggplot object.
# plot_event_upset <- function(membership_matrix,
#                              title = "Splicing event overlaps",
#                              output_path = NULL,
#                              colors = NULL) {
#   # Exclude the EVENT column for plotting
#   mat <- membership_matrix[, -1, drop = FALSE]
#   # Use colours if provided
#   if (!is.null(colors)) {
#     plot <- plot_upset_complex(mat, title = title, set_colors = colors)
#   } else {
#     plot <- plot_upset_complex(mat, title = title)
#   }
#   if (!is.null(output_path)) {
#     ggsave(output_path, plot = plot, width = 8, height = 6)
#   }
#   invisible(plot)
# }

## save_plot_png_pdf ------------------------------------------------------------
#' Save a ggplot object as both PNG and PDF files.
#'
#' @param plot ggplot object to save.
#' @param filepath Character. Base file path (will create .png and .pdf versions).
#' @param width Numeric. Plot width in inches.
#' @param height Numeric. Plot height in inches.
#' @param dpi Numeric. Resolution for PNG (default 300).
#' @return Invisibly returns the file paths created.
save_plot_png_pdf <- function(plot, filepath, width, height, dpi = 300) {
  # Ensure filepath doesn't have extension
  filepath <- sub("\\.(png|pdf)$", "", filepath)
  
  png_path <- paste0(filepath, ".png")
  pdf_path <- paste0(filepath, ".pdf")
  
  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = dpi)
  ggplot2::ggsave(pdf_path, plot, width = width, height = height)
  
  invisible(list(png = png_path, pdf = pdf_path))
}

## combine_pdfs ----------------------------------------------------------------
#' Combine multiple PDF files into a single PDF.
#'
#' @param pdf_files Character vector of PDF file paths.
#' @param output_file Character. Output PDF file path.
#' @return Invisibly returns the output file path.
combine_pdfs <- function(pdf_files, output_file) {
  pdf_files <- pdf_files[file.exists(pdf_files)]
  if (length(pdf_files) == 0) {
    warning("No valid PDF files to combine")
    return(invisible(NULL))
  }
  
  if (requireNamespace("pdftools", quietly = TRUE)) {
    pdftools::pdf_combine(pdf_files, output = output_file)
    message(sprintf("Combined %d PDFs into %s", length(pdf_files), output_file))
  } else {
    warning("Package 'pdftools' not available; cannot combine PDFs. Install with: install.packages('pdftools')")
  }
  
  invisible(output_file)
}

## Additional splicing utilities can be added below -----------------------------
# For example, functions to convert events to gene sets, to summarise GO terms
# across directions or to map event identifiers to gene symbols may be added
# here as needed.
