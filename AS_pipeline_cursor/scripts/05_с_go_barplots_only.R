# 05b_go_barplots_only.R
#
# Generate GO barplots from existing GO TSV outputs produced by step 05.
# This script does not run enrichGO; it only reads TSV files and plots.
#
# Expected input folder:
#   output/05_go_fgsea/go/
#
# Output folder:
#   output/05_go_fgsea/go/barplots_by_event_type/

message("Step 05b: GO barplots (plot-only, from TSV)")

## ----------------------------------------------------------------------
## Guards / config
## ----------------------------------------------------------------------

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("Config object 'cfg' not found. Run AS_main.R first (so cfg is loaded).")
}
cfg <- get("cfg", envir = .GlobalEnv)

if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found. Run AS_main.R first (so PROJECT_ROOT is set).")
}
PROJECT_ROOT <- get("PROJECT_ROOT", envir = .GlobalEnv)

if (!requireNamespace("readr", quietly = TRUE)) stop("Package 'readr' is required.")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")

plot_dirns <- cfg$go$plot_directions
if (is.null(plot_dirns) || !length(plot_dirns)) plot_dirns <- "all"

top_n <- cfg$go$top_n
if (is.null(top_n) || !is.numeric(top_n) || top_n < 1) top_n <- 5

etype_colors <- cfg$go$event_type_colors
if (is.null(etype_colors)) etype_colors <- list()

get_etype_color <- function(etype) {
  col <- etype_colors[[etype]]
  if (is.null(col) || !nzchar(col)) col <- "grey60"
  col
}

## ----------------------------------------------------------------------
## Paths
## ----------------------------------------------------------------------

go_dir <- file.path(PROJECT_ROOT, "output", "05_go_fgsea", "go")
if (!dir.exists(go_dir)) stop(sprintf("GO directory not found: %s", go_dir))

out_dir <- ensure_dir(go_dir, "barplots_by_event_type")

log_file <- file.path(out_dir, "go_barplot_debug.log")
if (file.exists(log_file)) file.remove(log_file)

log_msg <- function(fmt, ...) {
  msg <- sprintf(fmt, ...)
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", stamp, msg), file = log_file, append = TRUE)
  message(msg)
}

log_msg("Input GO TSV dir: %s", go_dir)
log_msg("Output barplot dir: %s", out_dir)
log_msg("Directions to plot: %s", paste(plot_dirns, collapse = ","))

## ----------------------------------------------------------------------
## Helpers
## ----------------------------------------------------------------------

parse_go_filename <- function(path) {
  # Expected: GO_<COND>_<ETYPE>_<DIR>.tsv
  bn <- basename(path)
  bn <- sub("\\.tsv$", "", bn)
  parts <- strsplit(bn, "_", fixed = TRUE)[[1]]
  if (length(parts) < 4) return(NULL)
  if (parts[1] != "GO") return(NULL)

  cond <- parts[2]
  etype <- parts[3]
  dirn <- parts[4]

  list(cond = cond, etype = etype, dirn = dirn)
}

get_input_n_from_gene_ratio <- function(gene_ratio) {
  if (is.null(gene_ratio) || !length(gene_ratio)) return(NA_integer_)
  gr <- as.character(gene_ratio[1])
  if (!nzchar(gr) || !grepl("/", gr, fixed = TRUE)) return(NA_integer_)
  denom <- suppressWarnings(as.integer(sub("^\\d+/(\\d+)$", "\\1", gr)))
  if (is.na(denom)) return(NA_integer_)
  denom
}

plot_one <- function(df, cond, etype, dirn, ont, out_png, fill_col, top_n) {
  if (!nrow(df)) return(invisible(NULL))

  if (!("p.adjust" %in% names(df))) {
    log_msg("SKIP (no p.adjust): %s", out_png)
    return(invisible(NULL))
  }
  if (!("Description" %in% names(df)) || !("Count" %in% names(df))) {
    log_msg("SKIP (missing Description/Count): %s", out_png)
    return(invisible(NULL))
  }

  df <- df[order(df$p.adjust), , drop = FALSE]
  top_k <- min(top_n, nrow(df))
  df <- df[seq_len(top_k), , drop = FALSE]

  df$neglog10 <- -log10(pmax(df$p.adjust, .Machine$double.xmin))

  input_n <- if ("GeneRatio" %in% names(df)) get_input_n_from_gene_ratio(df$GeneRatio) else NA_integer_
  if (is.na(input_n) || input_n <= 0) {
    df$label <- sprintf("n=%d", df$Count)
  } else {
    r_pct <- 100 * (df$Count / input_n)
    df$label <- sprintf("n=%d  r=%.1f%%", df$Count, r_pct)
  }

  df$Description <- factor(df$Description, levels = rev(df$Description))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = neglog10, y = Description)) +
    ggplot2::geom_col(fill = fill_col) +
    ggplot2::geom_text(ggplot2::aes(label = label), hjust = -0.05, size = 5) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
    ggplot2::labs(
      title = sprintf("GO over-representation (%s, %s) -\n%s (%s)", toupper(dirn), ont, cond, etype),
      x = expression(-log[10]("adjusted p")),
      y = "GO term"
    ) +
    ggplot2::theme_minimal(base_size = 16) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 28, face = "bold", hjust = 0.5),
      plot.margin = ggplot2::margin(10, 40, 10, 10)
    )

  ggplot2::ggsave(out_png, p, width = 16, height = 6, dpi = 150)
  log_msg("WROTE: %s (terms=%d)", out_png, nrow(df))
  invisible(NULL)
}

## ----------------------------------------------------------------------
## Main: read GO TSVs and plot
## ----------------------------------------------------------------------

go_files <- list.files(go_dir, pattern = "^GO_.*\\.tsv$", full.names = TRUE)
if (!length(go_files)) {
  stop(sprintf("No GO TSV files found in: %s", go_dir))
}

for (f in go_files) {
  meta <- parse_go_filename(f)
  if (is.null(meta)) next

  cond <- meta$cond
  etype <- meta$etype
  dirn <- meta$dirn

  # Only plot for the directions requested
  if (!(dirn %in% plot_dirns)) next

  # Only plot per-event-type files
  if (!(etype %in% c("EX", "INT", "ALTA", "ALTD"))) next

  df <- tryCatch(readr::read_tsv(f, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) next

  # Split by ontology if available
  if ("ONTOLOGY" %in% names(df)) {
    for (ont in c("BP", "CC", "MF")) {
      sub <- df[df$ONTOLOGY == ont, , drop = FALSE]
      if (!nrow(sub)) next
      out_png <- file.path(out_dir, sprintf("GO_bar_%s_%s_%s_%s.png", cond, etype, dirn, ont))
      plot_one(sub, cond, etype, dirn, ont, out_png, get_etype_color(etype), top_n)
    }
  } else {
    # Fallback: cannot separate BP/CC/MF from TSV, produce a single plot
    out_png <- file.path(out_dir, sprintf("GO_bar_%s_%s_%s_ALL.png", cond, etype, dirn))
    plot_one(df, cond, etype, dirn, "ALL", out_png, get_etype_color(etype), top_n)
    log_msg("NOTE: ONTOLOGY column missing in %s; cannot split BP/CC/MF", basename(f))
  }
}

log_msg("Done.")
# stop("Step 05b completed")