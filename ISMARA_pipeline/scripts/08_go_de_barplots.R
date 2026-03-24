## 08_go_de_barplots.R
## GO barplots based on GO_ISMARA_DE_<FET>.tsv files (produced by step 05).
## Bars are ordered by summed total_log_likelihood across motifs per GO term.
## Annotations show the number of DE genes and their coverage of pathway genes.
##
## Requires: 05_go_gene_de_table.R (for GO_ISMARA_DE_<FET>.tsv files).

if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Run from ISMARA_main.R after step 05.")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

message("Step 08: GO barplots from DE-filtered ISMARA GO tables")

go_dir <- ensure_dir(file.path(output_dir, "03_diff_TF"), "GO")

fet_keys <- names(cfg$go$go_with_genes)
if (is.null(fet_keys) || !length(fet_keys)) {
  message("08_go_de_barplots: no FET keys in cfg$go$go_with_genes – skipping.")
} else {

GO_TOP_N <- cfg$go$top_n %||% 10L
`%||%` <- function(a, b) if (!is.null(a)) a else b

go_ontology <- cfg$go$ontology %||% "BP"
ismara_category <- switch(
  toupper(as.character(go_ontology)),
  BP   = "biological_process",
  MF   = "molecular_function",
  CC   = "cellular_component",
  ALL  = NULL,
  "biological_process"
)

get_go_fill_color <- function(fet) {
  cond <- normalize_condition_names(fet, cfg_shared$conditions)
  cond <- unname(cond)
  if (cond == fet) {
    if (cond %in% c("TAF15", "TAF15KO")) cond <- "TAF"
    if (cond %in% c("EWSR1", "EWSR1KO")) cond <- "EWS"
  }
  colors <- if (!is.null(cfg$colors)) cfg$colors else build_color_palette(cfg_shared)
  color <- colors[[cond]]
  if (!is.null(color)) return(color)
  color <- colors[[fet]]
  if (!is.null(color)) return(color)
  "#4CAF50"
}

for (fet in fet_keys) {
  tsv_path <- file.path(go_dir, paste0("GO_ISMARA_DE_", fet, ".tsv"))
  if (!file.exists(tsv_path)) {
    message("  Skipping ", fet, ": GO_ISMARA_DE_", fet, ".tsv not found")
    next
  }

  message("  Processing ", fet, " ...")
  go_raw <- as_tibble(read.delim(tsv_path, sep = "\t", stringsAsFactors = FALSE,
                                 check.names = FALSE))

  required_cols <- c("motif", "category", "term_id", "description",
                     "total_log_likelihood", "target_genes", "n_target_genes",
                     "DE_genes", "n_DE_genes")
  if (!all(required_cols %in% names(go_raw))) {
    message("  Skipping ", fet, ": missing required columns")
    next
  }

  if (!is.null(ismara_category)) {
    go_raw <- go_raw %>% filter(category == ismara_category)
  }
  if (nrow(go_raw) == 0L) {
    message("  Skipping ", fet, ": no rows after category filter")
    next
  }

  agg <- go_raw %>%
    group_by(term_id, description) %>%
    summarise(
      score = sum(total_log_likelihood, na.rm = TRUE),
      de_genes_all = paste(DE_genes, collapse = ";"),
      target_genes_all = paste(target_genes, collapse = ";"),
      .groups = "drop"
    ) %>%
    mutate(
      de_genes_unique = vapply(strsplit(de_genes_all, ";"),
        function(g) { g <- g[!is.na(g) & nzchar(g)]; length(unique(g)) },
        integer(1)),
      target_genes_unique = vapply(strsplit(target_genes_all, ";"),
        function(g) { g <- g[!is.na(g) & nzchar(g)]; length(unique(g)) },
        integer(1)),
      pct_de = ifelse(target_genes_unique > 0,
                      round(de_genes_unique / target_genes_unique * 100, 1),
                      0)
    ) %>%
    dplyr::select(term_id, description, score, de_genes_unique, target_genes_unique, pct_de)

  if (nrow(agg) == 0L) next

  n_top <- min(as.integer(GO_TOP_N), nrow(agg))
  agg <- agg %>%
    slice_max(score, n = n_top, with_ties = FALSE) %>%
    mutate(
      description_short = if_else(
        nchar(description) > 60,
        paste0(substr(description, 1L, 57L), "..."),
        description
      ),
      term_label = factor(description_short, levels = rev(description_short))
    )

  max_x <- max(agg$score, na.rm = TRUE)
  if (!is.finite(max_x) || max_x <= 0) max_x <- 1

  fill_color <- get_go_fill_color(fet)
  plot_title <- paste0("GO – ", fet, " (DE targets, ordered by total log-likelihood)")
  if (exists("wrap_title_once", mode = "function")) {
    plot_title <- wrap_title_once(plot_title, width = 45L)
  }

  p <- ggplot(agg, aes(x = score, y = term_label)) +
    geom_col(fill = fill_color) +
    geom_text(
      aes(label = sprintf("n=%d (%.1f%%)", de_genes_unique, pct_de)),
      hjust = -0.05, size = 3.2, na.rm = TRUE
    ) +
    coord_cartesian(xlim = c(0, max_x * 1.25)) +
    labs(
      x = "Sum(total log-likelihood)",
      y = "GO term",
      title = plot_title
    ) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 11),
      plot.title = element_text(size = rel(1.7), face = "bold")
    )

  out_png <- file.path(go_dir, paste0("GO_ISMARA_DE_barplot_", fet, ".png"))
  ggsave(out_png, plot = p,
         width = 10, height = max(5, n_top * 0.35),
         units = "in", dpi = 300)
  message("    Wrote ", out_png)
}

message("Step 08 complete. DE-based GO barplots written to: ", go_dir)

}
