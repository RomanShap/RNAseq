## 09_go_upset_heatmap.R
## GO UpSet plot (shared/unique terms across FUS/EWSR1/TAF15),
## GO heatmap (total log-likelihood, shared terms only),
## and Excel table with LL + gene columns per condition.
##
## Requires: 05_go_gene_de_table.R (for GO_ISMARA_DE_<FET>.tsv files).

if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Run from ISMARA_main.R after step 05.")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(openxlsx)
})

## #region agent log
debug_log <- function(hypothesisId, location, message, runId = "post-fix") {
  log_path <- "/hdd/home/roman/.cursor/debug-4860c4.log"
  ts <- as.integer(as.numeric(Sys.time()) * 1000)
  safe_message <- gsub("\"", "'", as.character(message))
  line <- paste0(
    "{\"sessionId\":\"4860c4\",\"runId\":\"", runId,
    "\",\"hypothesisId\":\"", hypothesisId,
    "\",\"location\":\"", location,
    "\",\"message\":\"", safe_message,
    "\",\"timestamp\":", ts, "}\n"
  )
  con <- file(log_path, open = "a")
  tryCatch(
    {
      writeLines(line, con = con, sep = "")
    },
    error = function(e) {},
    finally = close(con)
  )
}
## #endregion

message("Step 09: GO UpSet, heatmap, and Excel table")

go_dir <- ensure_dir(file.path(output_dir, "03_diff_TF"), "GO")

`%||%` <- function(a, b) if (!is.null(a)) a else b

fet_keys <- names(cfg$go$go_with_genes)
if (is.null(fet_keys) || !length(fet_keys)) {
  message("09_go_upset_heatmap: no FET keys in cfg$go$go_with_genes – skipping.")
} else {

go_ontology <- cfg$go$ontology %||% "BP"
ismara_category <- switch(
  toupper(as.character(go_ontology)),
  BP  = "biological_process",
  MF  = "molecular_function",
  CC  = "cellular_component",
  ALL = NULL,
  "biological_process"
)

## Map FET output key -> canonical condition name for display / UpSet
fet_to_cond <- c(FUS = "FUS", EWSR1 = "EWS", TAF15 = "TAF")
## Excel columns use FET key names as requested by the user
fet_to_excel <- c(FUS = "FUS", EWSR1 = "EWSR1", TAF15 = "TAF15")

## =====================================================================
## 1) Read all GO_ISMARA_DE_<FET>.tsv and aggregate per term per FET
## =====================================================================

all_go <- list()

for (fet in fet_keys) {
  tsv_path <- file.path(go_dir, paste0("GO_ISMARA_DE_", fet, ".tsv"))
  if (!file.exists(tsv_path)) {
    message("  Skipping ", fet, ": file not found")
    next
  }

  go_raw <- read.delim(tsv_path, sep = "\t", stringsAsFactors = FALSE,
                       check.names = FALSE)

  required_cols <- c("term_id", "description", "total_log_likelihood",
                     "category", "DE_genes")
  if (!all(required_cols %in% names(go_raw))) {
    message("  Skipping ", fet, ": missing columns")
    next
  }

  if (!is.null(ismara_category)) {
    go_raw <- go_raw[go_raw$category == ismara_category, , drop = FALSE]
  }
  if (nrow(go_raw) == 0L) next

  cond_label <- fet_to_cond[fet] %||% fet

  agg <- go_raw %>%
    dplyr::group_by(term_id, description) %>%
    dplyr::summarise(
      total_ll = sum(total_log_likelihood, na.rm = TRUE),
      de_genes_raw = paste(DE_genes, collapse = ";"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      de_genes = vapply(strsplit(de_genes_raw, ";"),
        function(g) paste(sort(unique(g[!is.na(g) & nzchar(g)])), collapse = ";"),
        character(1)),
      condition = cond_label
    ) %>%
    dplyr::select(term_id, description, condition, total_ll, de_genes)

  all_go[[cond_label]] <- agg
}

if (length(all_go) < 2L) {
  message("09_go_upset_heatmap: fewer than 2 conditions with GO data – skipping.")
} else {

combined <- dplyr::bind_rows(all_go)
cond_order <- c("FUS", "EWS", "TAF")
cond_order <- cond_order[cond_order %in% unique(combined$condition)]

## =====================================================================
## 2) GO UpSet plot
## =====================================================================

go_term_sets <- list()
for (cond in cond_order) {
  go_term_sets[[cond]] <- unique(combined$term_id[combined$condition == cond])
}

non_empty <- !vapply(go_term_sets, function(x) length(x) == 0L, logical(1))
if (sum(non_empty) >= 2L) {
  bm <- build_binary_matrix_from_sets(go_term_sets)

  term_labels <- stats::setNames(combined$description, combined$term_id)
  term_labels <- term_labels[!duplicated(names(term_labels))]
  new_rn <- ifelse(
    rownames(bm) %in% names(term_labels),
    term_labels[rownames(bm)],
    rownames(bm)
  )
  if (anyDuplicated(new_rn)) {
    try(
      debug_log(
        hypothesisId = "H_go_upset_rows",
        location     = "09_go_upset_heatmap.R:GO_UpSet_row_names",
        message      = paste0(
          "duplicate_descriptions_n=", sum(duplicated(new_rn)),
          "; n_rows=", length(new_rn)
        )
      ),
      silent = TRUE
    )
    new_rn <- make.unique(new_rn, sep = "_")
  }
  rownames(bm) <- new_rn

  plot_upset_complex(
    bm         = bm,
    outfile    = file.path(go_dir, "UpSet_GO_terms.png"),
    title      = "GO Terms UpSet (across conditions)",
    set_colors = if (exists("COLOR_KO")) COLOR_KO else cfg$colors
  )

  message("  GO UpSet plot saved.")
} else {
  message("  Skipping GO UpSet: fewer than 2 non-empty term sets.")
}

## =====================================================================
## 3) GO heatmap: only terms present in >= 2 conditions
## =====================================================================

term_cond_ll <- combined %>%
  dplyr::group_by(term_id, description, condition) %>%
  dplyr::summarise(total_ll = sum(total_ll, na.rm = TRUE), .groups = "drop")

term_presence <- term_cond_ll %>%
  dplyr::group_by(term_id) %>%
  dplyr::summarise(n_cond = dplyr::n_distinct(condition), .groups = "drop")

shared_terms <- term_presence$term_id[term_presence$n_cond >= 2L]

if (length(shared_terms) < 1L) {
  message("  No GO terms shared across >= 2 conditions – skipping heatmap.")
} else {

  heatmap_data <- term_cond_ll %>%
    dplyr::filter(term_id %in% shared_terms)

  ll_wide <- heatmap_data %>%
    tidyr::pivot_wider(
      id_cols     = c(term_id, description),
      names_from  = condition,
      values_from = total_ll,
      values_fill = 0
    )

  for (cc in cond_order) {
    if (!cc %in% names(ll_wide)) ll_wide[[cc]] <- 0
  }
  ll_wide <- ll_wide[, c("term_id", "description", cond_order), drop = FALSE]

  ll_wide$row_sum <- rowSums(ll_wide[, cond_order, drop = FALSE], na.rm = TRUE)
  ll_wide <- ll_wide[order(-ll_wide$row_sum), ]

  ## Limit to the top N terms (by total LL) for plotting,
  ## so that labels remain readable in the heatmap.
  max_heatmap_terms <- cfg$go$heatmap_max_terms %||% 60L
  if (!is.numeric(max_heatmap_terms) || length(max_heatmap_terms) != 1L || is.na(max_heatmap_terms)) {
    max_heatmap_terms <- 60L
  }
  max_heatmap_terms <- as.integer(max(5L, max_heatmap_terms))
  if (nrow(ll_wide) > max_heatmap_terms) {
    ll_wide <- ll_wide[seq_len(max_heatmap_terms), , drop = FALSE]
  }

  ll_wide$row_sum <- NULL

  hm_long <- ll_wide %>%
    tidyr::pivot_longer(
      cols      = dplyr::all_of(cond_order),
      names_to  = "condition",
      values_to = "LL"
    ) %>%
    dplyr::mutate(
      description_short = ifelse(
        nchar(description) > 55,
        paste0(substr(description, 1, 52), "..."),
        description
      ),
      condition = factor(condition, levels = cond_order),
      description_short = factor(description_short,
                                 levels = rev(unique(description_short))),
      is_absent = (LL == 0)
    )

  p_hm <- ggplot2::ggplot(
    hm_long,
    ggplot2::aes(x = condition, y = description_short, fill = LL)
  ) +
    ggplot2::geom_tile(color = "grey80", linewidth = 0.3) +
    ggplot2::geom_tile(
      data = hm_long[hm_long$is_absent, ],
      fill = "white", color = "grey80", linewidth = 0.3
    ) +
    ggplot2::scale_fill_gradientn(
      colours  = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
      name     = "Total\nlog-likelihood",
      na.value = "white"
    ) +
    ggplot2::labs(
      x     = NULL,
      y     = NULL,
      title = "GO Terms Heatmap (shared across \u2265 2 conditions)"
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(angle = 0, hjust = 0.5,
                                               face = "bold", size = 11),
      axis.text.y     = ggplot2::element_text(size = 7),
      plot.title       = ggplot2::element_text(face = "bold", size = 13),
      panel.grid       = ggplot2::element_blank(),
      legend.position  = "right"
    )

  n_terms <- length(shared_terms)
  raw_hm_height <- max(4, n_terms * 0.28 + 1.5)
  raw_hm_width  <- max(6, 4 + max(nchar(as.character(hm_long$description_short))) * 0.065)

  try(
    debug_log(
      hypothesisId = "H_go_heatmap_dims",
      location     = "09_go_upset_heatmap.R:GO_heatmap_sizes",
      message      = paste0(
        "n_terms=", n_terms,
        "; raw_h=", signif(raw_hm_height, 4),
        "; raw_w=", signif(raw_hm_width, 4)
      )
    ),
    silent = TRUE
  )

  ## Cap plot dimensions to avoid ggplot2 limitsize error (50-inch maximum)
  hm_height <- min(raw_hm_height, 20)
  hm_width  <- min(raw_hm_width, 16)

  ggplot2::ggsave(
    file.path(go_dir, "GO_heatmap_shared_terms.png"),
    p_hm, width = hm_width, height = hm_height, dpi = 300
  )
  ggplot2::ggsave(
    file.path(go_dir, "GO_heatmap_shared_terms.pdf"),
    p_hm, width = hm_width, height = hm_height, device = "pdf"
  )
  message("  GO heatmap saved (", n_terms, " shared terms).")

  ## ===================================================================
  ## 4) Excel table: GO_term, LL_FUS, LL_EWSR1, LL_TAF15,
  ##                 Genes_FUS, Genes_EWSR1, Genes_TAF15
  ## ===================================================================

  ## Build mapping from canonical condition -> user-requested Excel suffix
  cond_to_excel_name <- c(FUS = "FUS", EWS = "EWSR1", TAF = "TAF15")

  genes_wide <- combined %>%
    dplyr::filter(term_id %in% shared_terms) %>%
    dplyr::group_by(term_id, description, condition) %>%
    dplyr::summarise(
      de_genes = paste(sort(unique(unlist(strsplit(de_genes, ";")))), collapse = ";"),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      id_cols     = c(term_id, description),
      names_from  = condition,
      values_from = de_genes,
      values_fill = "",
      names_prefix = "Genes_"
    )

  excel_df <- as.data.frame(ll_wide)

  ## Rename LL columns: FUS -> LL_FUS, EWS -> LL_EWSR1, TAF -> LL_TAF15
  for (cc in cond_order) {
    xl_name <- cond_to_excel_name[cc] %||% cc
    if (cc %in% names(excel_df)) {
      names(excel_df)[names(excel_df) == cc] <- paste0("LL_", xl_name)
    }
  }
  names(excel_df)[names(excel_df) == "description"] <- "GO_term"

  ## Rename Genes columns similarly
  genes_wide <- as.data.frame(genes_wide)
  for (cc in cond_order) {
    old_gc <- paste0("Genes_", cc)
    xl_name <- cond_to_excel_name[cc] %||% cc
    new_gc <- paste0("Genes_", xl_name)
    if (old_gc %in% names(genes_wide)) {
      names(genes_wide)[names(genes_wide) == old_gc] <- new_gc
    }
  }

  excel_cond_names <- vapply(cond_order, function(c) cond_to_excel_name[c] %||% c, character(1))
  ll_cols   <- paste0("LL_",    excel_cond_names)
  gene_cols <- paste0("Genes_", excel_cond_names)

  for (gc in gene_cols) {
    if (!gc %in% names(genes_wide)) genes_wide[[gc]] <- ""
  }
  genes_wide <- genes_wide[, c("term_id", gene_cols[gene_cols %in% names(genes_wide)]), drop = FALSE]

  excel_df <- merge(excel_df, genes_wide, by = "term_id", all.x = TRUE)
  excel_df$term_id <- NULL

  col_order <- c("GO_term", ll_cols, gene_cols)
  col_order <- col_order[col_order %in% names(excel_df)]
  excel_df  <- excel_df[, col_order, drop = FALSE]

  excel_df$row_total <- rowSums(
    excel_df[, ll_cols[ll_cols %in% names(excel_df)], drop = FALSE],
    na.rm = TRUE
  )
  excel_df <- excel_df[order(-excel_df$row_total), ]
  excel_df$row_total <- NULL

  xlsx_path <- file.path(go_dir, "GO_shared_heatmap_table.xlsx")
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "GO_shared")
  openxlsx::writeData(wb, "GO_shared", excel_df)

  hs <- openxlsx::createStyle(textDecoration = "Bold", halign = "center")
  openxlsx::addStyle(wb, "GO_shared", hs, rows = 1, cols = seq_len(ncol(excel_df)))
  openxlsx::setColWidths(wb, "GO_shared", cols = 1, widths = 50)
  openxlsx::setColWidths(wb, "GO_shared", cols = 2:ncol(excel_df), widths = 18)

  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
  message("  GO shared heatmap Excel saved: ", xlsx_path)
}

}

message("Step 09 complete. GO UpSet, heatmap, and Excel in: ", go_dir)

}
