## 04_ismara_go_barplots.R
## Legacy GO barplots from ISMARA's own GO (parsed from report HTML).
## Superseded by 08_go_de_barplots.R which uses DE-filtered GO tables.
## Set cfg$go$legacy_barplots: true in config to re-enable this step.

if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Run from ISMARA_main.R after 03_diff_tfs_and_plots.R.")
}

legacy_enabled <- isTRUE(cfg$go$legacy_barplots)
if (!legacy_enabled) {
  message("04_ismara_go_barplots: Skipped (legacy). DE-based GO barplots are in step 08.")
  skip_ismara_go <- TRUE
} else {

if (!exists("TF_SETS_UP", envir = .GlobalEnv) || !exists("TF_SETS_ALL", envir = .GlobalEnv)) {
  stop("TF_SETS_UP / TF_SETS_ALL not found. Run 03_diff_tfs_and_plots.R first.")
}

go_tsv <- cfg$go$ismara_tsv
skip_ismara_go <- is.null(go_tsv) || !nzchar(go_tsv) || !file.exists(go_tsv)
if (skip_ismara_go) {
  if (is.null(go_tsv) || !nzchar(go_tsv)) {
    message("04_ismara_go_barplots: cfg$go$ismara_tsv not set – skipping ISMARA GO barplots.")
  } else {
    message("04_ismara_go_barplots: GO TSV not found at ", go_tsv, " – skipping.")
  }
}

if (!skip_ismara_go) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
  })

  out_dir   <- file.path(output_dir, "03_diff_TF")
  go_dir    <- ensure_dir(out_dir, "GO")
  tf_sets_up   <- get("TF_SETS_UP",   envir = .GlobalEnv)
  tf_sets_down <- get("TF_SETS_DOWN", envir = .GlobalEnv)
  tf_sets_all  <- get("TF_SETS_ALL",  envir = .GlobalEnv)
  ko_conditions <- names(tf_sets_all)
  if (is.null(ko_conditions) || length(ko_conditions) == 0L) {
    message("04_ismara_go_barplots: No conditions in TF_SETS_ALL – skipping.")
    skip_ismara_go <- TRUE
  }
}

if (!skip_ismara_go) {
  GO_TOP_N <- cfg$go$top_n %||% 10L
  `%||%` <- function(a, b) if (!is.null(a)) a else b

  go_ontology <- cfg$go$ontology %||% "BP"
  ismara_category <- switch(
    toupper(as.character(go_ontology)),
    BP   = "biological_process",
    MF   = "molecular_function",
    CC   = "cellular_component",
    ALL  = "biological_process",
    "biological_process"
  )

  get_go_fill_color <- function(label) {
    if (grepl("_down$", label)) return("#1E88E5")
    if (grepl("_up$", label))  return("#FFC107")
    return("#4CAF50")
  }

  message("04_ismara_go_barplots: Reading ", go_tsv, " ...")
  go_long <- as_tibble(read.delim(go_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE))
  if (!nrow(go_long) || !all(c("motif", "category", "term_id", "description", "total_log_likelihood") %in% names(go_long))) {
    message("04_ismara_go_barplots: TSV missing required columns or empty – skipping.")
    skip_ismara_go <- TRUE
  }
}

if (!skip_ismara_go) {
  go_long <- go_long %>%
    filter(category == ismara_category) %>%
    mutate(description_short = if_else(nchar(description) > 60, paste0(substr(description, 1L, 57L), "..."), description))

  plot_ismara_go_top <- function(agg_df, n_top, title, fill_color, outfile) {
    if (is.null(agg_df) || nrow(agg_df) == 0L) return(invisible(NULL))
    n_top <- min(as.integer(n_top), nrow(agg_df))
    if (!is.finite(n_top) || n_top < 1L) return(invisible(NULL))
    agg_df <- agg_df %>% slice_max(score, n = n_top, with_ties = FALSE)
    agg_df <- agg_df %>% mutate(term_label = factor(description_short, levels = rev(description_short)))
    max_x <- max(agg_df$score, na.rm = TRUE)
    if (!is.finite(max_x) || max_x <= 0) max_x <- 1
    if (exists("wrap_title_once", mode = "function")) {
      title <- wrap_title_once(title, width = 35L)
    }
    p <- ggplot(agg_df, aes(x = score, y = term_label)) +
      geom_col(fill = fill_color) +
      geom_text(aes(label = sprintf("n=%d", n_motifs)), hjust = -0.1, size = 3, na.rm = TRUE) +
      coord_cartesian(xlim = c(0, max_x * 1.15)) +
      labs(x = "Sum(total log-likelihood)", y = "GO term", title = title) +
      theme_minimal(base_size = 12) +
      theme(
        panel.grid = element_blank(),
        axis.text.y = element_text(size = 8),
        plot.title = element_text(size = rel(1.6), face = "bold")
      )
    ggsave(outfile, plot = p, width = 10, height = max(5, n_top * 0.35), units = "in", dpi = 300)
    invisible(outfile)
  }

  run_ismara_go_for_set <- function(motifs, label) {
    if (is.null(motifs) || length(motifs) == 0L) return(invisible(NULL))
    sub <- go_long %>% filter(motif %in% motifs)
    if (nrow(sub) == 0L) return(invisible(NULL))
    agg <- sub %>%
      group_by(term_id, description, description_short) %>%
      summarise(score = sum(total_log_likelihood, na.rm = TRUE), n_motifs = n(), .groups = "drop")
    out_tsv  <- file.path(go_dir, paste0("GO_ISMARA_", label, "_terms.tsv"))
    out_png  <- file.path(go_dir, paste0("GO_ISMARA_", label, "_top", GO_TOP_N, ".png"))
    write.table(agg, out_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
    plot_ismara_go_top(
      agg,
      n_top      = GO_TOP_N,
      title      = paste0("GO (", ismara_category, ") – ", label, " (from ISMARA targets)"),
      fill_color = get_go_fill_color(label),
      outfile    = out_png
    )
    invisible(list(agg = agg, label = label))
  }

  for (cond in ko_conditions) {
    run_ismara_go_for_set(tf_sets_up[[cond]],   paste0(cond, "_up"))
    run_ismara_go_for_set(tf_sets_down[[cond]], paste0(cond, "_down"))
    run_ismara_go_for_set(tf_sets_all[[cond]],  paste0(cond, "_all"))
  }

  if (length(tf_sets_all) >= 2L) {
    shared_all  <- Reduce(intersect, tf_sets_all)
    unique_all  <- unique(unlist(tf_sets_all, use.names = FALSE))
    nonshared    <- setdiff(unique_all, shared_all)
    run_ismara_go_for_set(shared_all, "shared_all_conditions")
    run_ismara_go_for_set(nonshared,  "nonshared_any_condition")
  }

  message("04_ismara_go_barplots: ISMARA GO barplots written to ", go_dir)
}
}
