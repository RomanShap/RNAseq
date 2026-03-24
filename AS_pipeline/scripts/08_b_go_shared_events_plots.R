# 08_a_go_shared_events_plots.R
#
# Post-step plotting for Step 08 outputs.
# - Reads: output/08_go_shared_events/go_shared_results.rds
# - Produces:
#     1) GO term barplots per exact membership group (top terms by adjusted p)
#     2) Summary barplots per event type/direction:
#          - number of GO terms per group (optionally by ontology)
#          - inferred input gene set size per group (from GeneRatio denominator)
#
# This script does NOT rerun enrichGO. It only consumes Step 08 output.

message("Step 08a: Plotting GO results from step 08 outputs")

## ----------------------------------------------------------------------
## Prerequisites and paths
## ----------------------------------------------------------------------

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("Config object 'cfg' not found. Run AS_main.R first (so cfg is loaded).")
}
if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found. Run AS_main.R first (so PROJECT_ROOT is set).")
}

cfg <- get("cfg", envir = .GlobalEnv)
PROJECT_ROOT <- get("PROJECT_ROOT", envir = .GlobalEnv)

step08_dir <- file.path(PROJECT_ROOT, "output", "08_go_shared_events")
rds_in <- file.path(step08_dir, "go_shared_results.rds")

if (!file.exists(rds_in)) {
  stop("Missing step 08 output RDS: ", rds_in, "\nRun step 08 first.")
}

## Output directory for plots and summaries
out_dir <- ensure_dir(step08_dir, "plots", "08_a_go_shared_events_plots")

go_plot_dir <- ensure_dir(out_dir, "go_barplots_by_group")
sum_plot_dir <- ensure_dir(out_dir, "summary_barplots")
tsv_dir <- ensure_dir(out_dir, "tsv")

## ----------------------------------------------------------------------
## Libraries
## ----------------------------------------------------------------------

suppressMessages({
  library(ggplot2)
  library(readr)
})

## ----------------------------------------------------------------------
## Helpers
## ----------------------------------------------------------------------

sanitize_filename <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9._-]+", "_", x)
  x <- gsub("_+", "_", x)
  x
}

get_etype_color <- function(etype) {
  if (!is.null(cfg$go$event_type_colors) && !is.null(cfg$go$event_type_colors[[etype]])) {
    col <- cfg$go$event_type_colors[[etype]]
    if (!is.null(col) && nzchar(col)) return(col)
  }
  "grey60"
}

get_input_n_from_gene_ratio_vec <- function(gene_ratio_vec) {
  # GeneRatio looks like "k/N". N is the input gene set size.
  # Return the maximum N observed (robust to any weirdness).
  gene_ratio_vec <- as.character(gene_ratio_vec)
  gene_ratio_vec <- gene_ratio_vec[!is.na(gene_ratio_vec) & nzchar(gene_ratio_vec)]
  if (!length(gene_ratio_vec)) return(NA_integer_)

  denoms <- suppressWarnings(as.integer(sub("^\\d+/(\\d+)$", "\\1", gene_ratio_vec)))
  denoms <- denoms[!is.na(denoms)]
  if (!length(denoms)) return(NA_integer_)

  max(denoms)
}

as_go_df <- function(go_obj) {
  # go_obj may be NULL or an enrichResult-like object.
  if (is.null(go_obj)) return(NULL)

  df <- tryCatch(
    as.data.frame(go_obj),
    error = function(e) NULL
  )

  if (is.null(df) || !nrow(df)) return(NULL)

  # Ensure expected columns exist (best-effort)
  if (!("p.adjust" %in% names(df)) && ("pvalue" %in% names(df))) df$p.adjust <- df$pvalue
  if (!("Description" %in% names(df))) df$Description <- df$ID

  df
}

plot_go_barplot_one <- function(df, title, fill_col, out_png, top_n = 5) {
  df <- df[order(df$p.adjust), , drop = FALSE]
  top_k <- min(top_n, nrow(df))
  df <- df[seq_len(top_k), , drop = FALSE]

  df$neglog10 <- -log10(pmax(df$p.adjust, .Machine$double.xmin))

  input_n <- NA_integer_
  if ("GeneRatio" %in% names(df)) input_n <- get_input_n_from_gene_ratio_vec(df$GeneRatio)

  if (is.na(input_n) || input_n <= 0) {
    df$label <- sprintf("n=%d", df$Count)
  } else {
    r_pct <- 100 * (df$Count / input_n)
    df$label <- sprintf("n=%d  r=%.1f%%", df$Count, r_pct)
  }

  df$Description <- factor(df$Description, levels = rev(df$Description))

  p <- ggplot(df, aes(x = neglog10, y = Description)) +
    geom_col(fill = fill_col) +
    geom_text(aes(label = label), hjust = -0.05, size = 5) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(
      title = title,
      x = expression(-log[10]("adjusted p")),
      y = "GO term"
    ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.title  = element_text(size = 18, face = "bold", hjust = 0.5),
      plot.margin = margin(10, 40, 10, 10)
    )

  ggsave(out_png, p, width = 16, height = 6, dpi = 150)
  out_pdf <- sub("\\.png$", ".pdf", out_png)
  ggsave(out_pdf, p, width = 16, height = 6)
}

plot_summary_bar <- function(df, metric_col, title, ylab, out_png) {
  if (is.null(df) || !nrow(df) || !(metric_col %in% names(df))) return(invisible(NULL))

  ord <- order(df[[metric_col]], decreasing = TRUE, na.last = TRUE)
  df <- df[ord, , drop = FALSE]
  df$group <- factor(df$group, levels = rev(df$group))

  p <- ggplot(df, aes(x = group, y = .data[[metric_col]])) +
    geom_col(fill = "grey70") +
    coord_flip() +
    labs(title = title, x = "Exact membership group", y = ylab) +
    theme_minimal(base_size = 12)

  h <- max(3.5, 0.35 * nrow(df) + 2)
  ggsave(out_png, p, width = 10, height = h, dpi = 200)
  out_pdf <- sub("\\.png$", ".pdf", out_png)
  ggsave(out_pdf, p, width = 10, height = h)
  invisible(NULL)
}

## ----------------------------------------------------------------------
## Load step 08 output
## ----------------------------------------------------------------------

go_shared_results <- readRDS(rds_in)

# Defaults
top_n <- 5
if (!is.null(cfg$go$top_n) && is.numeric(cfg$go$top_n) && cfg$go$top_n >= 1) top_n <- cfg$go$top_n

padj_thr <- 0.05
if (!is.null(cfg$go$padj_max) && is.numeric(cfg$go$padj_max) && cfg$go$padj_max > 0) {
  padj_thr <- cfg$go$padj_max
}

## ----------------------------------------------------------------------
## Main: per-group GO barplots + per etype/dirn summaries
## ----------------------------------------------------------------------

summary_rows <- list()

for (etype in names(go_shared_results)) {
  for (dirn in names(go_shared_results[[etype]])) {

    groups_list <- go_shared_results[[etype]][[dirn]]
    if (is.null(groups_list) || !length(groups_list)) next

    etype_col <- get_etype_color(etype)

    # Per etype/dirn summary accumulator
    s_df <- data.frame(
      etype = character(0),
      dirn  = character(0),
      group = character(0),
      input_genes_n = integer(0),
      n_terms_total = integer(0),
      n_terms_padj  = integer(0),
      n_BP = integer(0),
      n_CC = integer(0),
      n_MF = integer(0),
      stringsAsFactors = FALSE
    )

    for (grp_name in names(groups_list)) {
      go_obj <- groups_list[[grp_name]]
      df <- as_go_df(go_obj)
      if (is.null(df)) next

      # If ONTOLOGY missing, keep a single bucket
      if (!("ONTOLOGY" %in% names(df))) df$ONTOLOGY <- "ALL"

      input_n <- NA_integer_
      if ("GeneRatio" %in% names(df)) input_n <- get_input_n_from_gene_ratio_vec(df$GeneRatio)

      n_total <- nrow(df)
      n_padj  <- sum(df$p.adjust <= padj_thr, na.rm = TRUE)

      n_bp <- sum(df$ONTOLOGY == "BP", na.rm = TRUE)
      n_cc <- sum(df$ONTOLOGY == "CC", na.rm = TRUE)
      n_mf <- sum(df$ONTOLOGY == "MF", na.rm = TRUE)

      s_df <- rbind(
        s_df,
        data.frame(
          etype = etype,
          dirn  = dirn,
          group = grp_name,
          input_genes_n = input_n,
          n_terms_total = n_total,
          n_terms_padj  = n_padj,
          n_BP = n_bp,
          n_CC = n_cc,
          n_MF = n_mf,
          stringsAsFactors = FALSE
        )
      )

      # Per-group GO barplots:
      # - If ONTOLOGY has BP/CC/MF, plot separate panels (separate files)
      # - Else plot one "ALL" plot
      ont_levels <- intersect(c("BP", "CC", "MF"), unique(as.character(df$ONTOLOGY)))
      if (length(ont_levels)) {
        for (ont in ont_levels) {
          sub <- df[df$ONTOLOGY == ont, , drop = FALSE]
          if (!nrow(sub)) next

          out_png <- file.path(
            go_plot_dir,
            sprintf("GO_bar_%s_%s_%s_%s.png",
                    sanitize_filename(etype),
                    sanitize_filename(dirn),
                    sanitize_filename(grp_name),
                    ont)
          )

          plot_go_barplot_one(
            sub,
            title = sprintf("GO (%s) | %s | %s | Group: %s", ont, etype, dirn, grp_name),
            fill_col = etype_col,
            out_png = out_png,
            top_n = top_n
          )
        }
      } else {
        out_png <- file.path(
          go_plot_dir,
          sprintf("GO_bar_%s_%s_%s_ALL.png",
                  sanitize_filename(etype),
                  sanitize_filename(dirn),
                  sanitize_filename(grp_name))
        )

        plot_go_barplot_one(
          df,
          title = sprintf("GO (ALL) | %s | %s | Group: %s", etype, dirn, grp_name),
          fill_col = etype_col,
          out_png = out_png,
          top_n = top_n
        )
      }
    }

    # Save per etype/dirn summary TSV and plots
    if (nrow(s_df)) {
      out_tsv <- file.path(
        tsv_dir,
        sprintf("GO_shared_group_summary_%s_%s.tsv",
                sanitize_filename(etype),
                sanitize_filename(dirn))
      )
      readr::write_tsv(s_df, out_tsv)

      # Summary barplots (these are the "step 06-like" overview plots)
      plot_summary_bar(
        s_df, "n_terms_padj",
        title = sprintf("GO terms per group (padj<=%.3f) | %s | %s", padj_thr, etype, dirn),
        ylab  = sprintf("Number of GO terms (padj<=%.3f)", padj_thr),
        out_png = file.path(sum_plot_dir, sprintf("Summary_n_terms_padj_%s_%s.png",
                                                 sanitize_filename(etype),
                                                 sanitize_filename(dirn)))
      )

      plot_summary_bar(
        s_df, "input_genes_n",
        title = sprintf("Input gene set size per group | %s | %s", etype, dirn),
        ylab  = "Input gene set size (from GeneRatio denominator)",
        out_png = file.path(sum_plot_dir, sprintf("Summary_input_genes_n_%s_%s.png",
                                                 sanitize_filename(etype),
                                                 sanitize_filename(dirn)))
      )

      summary_rows[[paste(etype, dirn, sep = "_")]] <- s_df
    }
  }
}

# Global summary across all etypes/dirns
if (length(summary_rows)) {
  global_df <- do.call(rbind, summary_rows)
  out_tsv <- file.path(tsv_dir, "GO_shared_group_summary_ALL.tsv")
  readr::write_tsv(global_df, out_tsv)
  message("Wrote global summary: ", out_tsv)
} else {
  message("No GO results found in go_shared_results.rds (nothing to plot).")
}

message("Step 08a completed. Plots in: ", out_dir)
# stop("Step 08a completed. Plots in: ", out_dir)