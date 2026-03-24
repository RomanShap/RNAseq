## 00_wt1_zeros_summary.R
##
## Summarise WT1/SWT1 3'UTR isoform usage across datasets and
## quantify zero counts per sample from unfiltered pairs tables.
##
## This script runs before step 01 (filtering). Zero-count summary
## uses raw unfiltered data. WT1 usage requires output from step 02
## and will be skipped if run at step 00.
##
## Requires `cfg`, `PROJECT_ROOT`, and helper functions from
## `99_utils_3utr.R` already loaded in the global environment.

message("Step 00: WT1 isoform usage and zero-count summaries")

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("cfg not found in global environment; run the 3'UTR config/initialisation script first.")
}
if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found in global environment; run the 3'UTR config/initialisation script first.")
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# -------------------------------------------------------------------
# Helper: build sample info using existing utility
# -------------------------------------------------------------------

if (!exists("build_sample_info")) {
  stop("build_sample_info() not found; make sure 99_utils_3utr.R is sourced.")
}

sample_info <- build_sample_info(cfg)
sample_ids <- as.character(sample_info$sample)

datasets <- names(cfg$input_dirs)

wt1_symbols <- c("WT1", "SWT1")

out_dir <- ensure_dir(PROJECT_ROOT, "output", "00_wt1_analysis")

# -------------------------------------------------------------------
# 1) WT1/SWT1 isoform usage summary from usage_by_condition tables
# -------------------------------------------------------------------

usage_dir <- file.path(PROJECT_ROOT, "output", "02_usage_tables")

wt1_usage_list <- list()

for (dataset_name in datasets) {
  usage_path <- file.path(usage_dir, paste0("usage_by_condition_", dataset_name, ".csv"))
  if (!file.exists(usage_path)) {
    next
  }

  message("Reading usage table for dataset: ", dataset_name)
  usage_df <- readr::read_csv(usage_path, show_col_types = FALSE, progress = FALSE)

  if (!"gene_symbol" %in% names(usage_df) && "gene" %in% names(usage_df)) {
    # Add a gene_symbol column for consistency, using the 3UTR utils convention
    if (exists("add_gene_symbol_column")) {
      usage_df <- add_gene_symbol_column(usage_df, gene_col = c("gene"))
    } else {
      usage_df$gene_symbol <- usage_df$gene
    }
  }

  if (!"gene_symbol" %in% names(usage_df)) {
    warning("Skipping dataset ", dataset_name, " for WT1 usage: no gene_symbol column found.")
    next
  }

  wt1_df <- usage_df %>%
    dplyr::filter(.data$gene_symbol %in% wt1_symbols)

  if (!nrow(wt1_df)) {
    next
  }

  wt1_df <- wt1_df %>%
    dplyr::mutate(dataset = dataset_name) %>%
    dplyr::select(
      dataset,
      gene_symbol,
      gene,
      proximal_id,
      distal_id,
      dplyr::everything()
    )

  wt1_usage_list[[dataset_name]] <- wt1_df
}

if (length(wt1_usage_list)) {
  wt1_usage_all <- dplyr::bind_rows(wt1_usage_list)
  wt1_usage_path <- file.path(out_dir, "WT1_isoform_usage_by_condition_all_datasets.csv")
  readr::write_csv(wt1_usage_all, wt1_usage_path)
  message("Written WT1/SWT1 isoform usage summary to: ", wt1_usage_path)
} else {
  message("No WT1/SWT1 rows found in usage_by_condition tables; skipping WT1 usage summary.")
}

# -------------------------------------------------------------------
# 2) Zero-count summary per sample from unfiltered pairs tables
# -------------------------------------------------------------------

pairs_file_name <- cfg$input_files$pairs_table
if (is.null(pairs_file_name) || !nzchar(pairs_file_name)) {
  pairs_file_name <- "table_of_pairs.csv"
}

zeros_rows <- list()

for (dataset_name in datasets) {
  dataset_dir <- cfg$input_dirs[[dataset_name]]
  pairs_path <- file.path(dataset_dir, pairs_file_name)
  if (!file.exists(pairs_path)) {
    next
  }

  message("Reading unfiltered pairs table for dataset: ", dataset_name)
  pairs_df <- read_pairs_table(pairs_path)

  n_total <- nrow(pairs_df)
  if (!n_total || n_total <= 0L) {
    next
  }

  for (samp in sample_ids) {
    prox_col <- paste0(samp, "_prox")
    dist_col <- paste0(samp, "_dist")

    if (!prox_col %in% names(pairs_df) || !dist_col %in% names(pairs_df)) {
      next
    }

    prox_vals <- pairs_df[[prox_col]]
    dist_vals <- pairs_df[[dist_col]]

    zero_prox <- is.na(prox_vals) | prox_vals <= 0
    zero_dist <- is.na(dist_vals) | dist_vals <= 0
    zero_both <- zero_prox & zero_dist

    n_zero_prox <- sum(zero_prox, na.rm = TRUE)
    n_zero_dist <- sum(zero_dist, na.rm = TRUE)
    n_zero_both <- sum(zero_both, na.rm = TRUE)

    zeros_rows[[length(zeros_rows) + 1L]] <- tibble::tibble(
      dataset  = dataset_name,
      sample   = samp,
      count_type = "Proximal",
      n_zeros  = n_zero_prox,
      n_total  = n_total,
      pct_zeros = 100 * n_zero_prox / n_total
    )

    zeros_rows[[length(zeros_rows) + 1L]] <- tibble::tibble(
      dataset  = dataset_name,
      sample   = samp,
      count_type = "Distal",
      n_zeros  = n_zero_dist,
      n_total  = n_total,
      pct_zeros = 100 * n_zero_dist / n_total
    )

    zeros_rows[[length(zeros_rows) + 1L]] <- tibble::tibble(
      dataset  = dataset_name,
      sample   = samp,
      count_type = "Both",
      n_zeros  = n_zero_both,
      n_total  = n_total,
      pct_zeros = 100 * n_zero_both / n_total
    )
  }
}

if (length(zeros_rows)) {
  zeros_df <- dplyr::bind_rows(zeros_rows)
  zeros_out_path <- file.path(out_dir, "zeros_per_sample_all_conditions.csv")
  readr::write_csv(zeros_df, zeros_out_path)
  message("Written zero-count summary to: ", zeros_out_path)

  # Barplot of zero percentages per sample and dataset
  plot_df <- zeros_df %>%
    dplyr::filter(count_type %in% c("Proximal", "Distal"))

  if (nrow(plot_df) > 0L) {
    p <- ggplot(plot_df, aes(x = sample, y = pct_zeros, fill = count_type)) +
      geom_col(position = "dodge") +
      facet_wrap(~ dataset, scales = "free_x") +
      labs(
        x = "Sample",
        y = "Percentage of pairs with zero counts",
        fill = "Count type",
        title = "Zero-count 3'UTR pairs per sample and dataset"
      ) +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1)
      )

    zeros_plot_path <- file.path(out_dir, "zeros_percentage_barplot_by_sample.png")
    ggplot2::ggsave(filename = zeros_plot_path, plot = p, width = 10, height = 6, dpi = 300)
    message("Written zero-count barplot to: ", zeros_plot_path)
  } else {
    message("Zero-count summary table is empty after filtering; skipping barplot.")
  }
} else {
  message("No zero-count rows could be computed; check that unfiltered pairs tables exist.")
}
