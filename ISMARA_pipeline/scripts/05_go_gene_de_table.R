## 05_go_gene_de_table.R
## Build per-FET tables: one row per motif-gene-pathway with ENSG and
## log2FoldChange from all three DE comparisons (FUS, EWS, TAF).
##
## Requires: 04_ismara_go_barplots.R (for go_dir output location).
## Reads:    cfg$go$go_with_genes, cfg$go$targets_dirs, cfg$go$de_files.
## Writes:   output/ISMARA/03_diff_TF/GO/GO_motif_gene_DE_<FET>.tsv

if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Run from ISMARA_main.R.")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

## #region agent log
debug_log <- function(hypothesisId, location, message, runId = "pre-fix") {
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

message("Step 05: GO-gene-DE integration tables")

go_dir <- ensure_dir(file.path(output_dir, "03_diff_TF"), "GO")

## ---------------------------------------------------------------------------
## 1) Validate config paths
## ---------------------------------------------------------------------------
go_with_genes_cfg <- cfg$go$go_with_genes
targets_dirs_cfg  <- cfg$go$targets_dirs
de_files_cfg      <- cfg$go$de_files

if (is.null(go_with_genes_cfg) || is.null(targets_dirs_cfg) || is.null(de_files_cfg)) {
  message("05_go_gene_de_table: go_with_genes / targets_dirs / de_files not set in config – skipping.")
} else {

## ---------------------------------------------------------------------------
## 2) Load DE tables (once) and build a combined ENSG-keyed lookup
## ---------------------------------------------------------------------------
de_label_map <- c(FUS = "log2FoldChange_FUS",
                  EWS = "log2FoldChange_EWS",
                  TAF = "log2FoldChange_TAF")
padj_label_map <- c(FUS = "padj_FUS",
                     EWS = "padj_EWS",
                     TAF = "padj_TAF")

de_lfc_threshold <- cfg_shared$de$de$lfc  %||% 1
de_padj_threshold <- cfg_shared$de$de$padj %||% 0.05

de_lookup <- NULL
for (de_name in names(de_files_cfg)) {
  de_path <- de_files_cfg[[de_name]]
  if (!file.exists(de_path)) {
    warning("DE file not found: ", de_path)
    next
  }
  lfc_col  <- de_label_map[de_name]
  padj_col <- padj_label_map[de_name]
  if (is.na(lfc_col)) {
    warning("No LFC column mapping for DE key '", de_name, "' – skipping.")
    next
  }
  message("  Reading DE: ", basename(de_path))
  de_df <- openxlsx::read.xlsx(de_path)
  de_df <- de_df[, c("ensembl_id", "log2FoldChange", "padj"), drop = FALSE]
  names(de_df)[2L] <- lfc_col
  names(de_df)[3L] <- padj_col
  if (is.null(de_lookup)) {
    de_lookup <- de_df
  } else {
    de_lookup <- merge(de_lookup, de_df, by = "ensembl_id", all = TRUE)
  }
}

## Map FET output key → matching DE condition label
fet_to_de_condition <- c(FUS = "FUS", EWSR1 = "EWS", TAF15 = "TAF")

if (is.null(de_lookup) || nrow(de_lookup) == 0L) {
  message("05_go_gene_de_table: No DE data loaded – skipping.")
} else {

## ---------------------------------------------------------------------------
## 3) Helper: parse targets_0.0 dir → data.frame(motif, gene_symbol, ENSG)
## ---------------------------------------------------------------------------
parse_targets_for_ensg <- function(targets_dir) {
  if (!dir.exists(targets_dir)) return(NULL)
  tfiles <- list.files(targets_dir, pattern = "\\.txt$", full.names = TRUE)
  if (!length(tfiles)) return(NULL)

  out <- vector("list", length(tfiles))
  for (i in seq_along(tfiles)) {
    mot <- sub("\\.txt$", "", basename(tfiles[i]))
    tab <- tryCatch(
      utils::read.delim(tfiles[i], header = FALSE, stringsAsFactors = FALSE,
                        quote = "", comment.char = "", fill = TRUE),
      error = function(e) NULL
    )
    if (is.null(tab) || nrow(tab) == 0L || ncol(tab) < 4L) next

    trans_mat <- as.matrix(tab[, 4:ncol(tab), drop = FALSE])
    vals <- as.character(trans_mat)
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (!length(vals)) next

    parts <- strsplit(vals, "\\|", fixed = FALSE)
    rows <- lapply(parts, function(x) {
      sym  <- if (length(x) >= 2L && nzchar(x[2L])) x[2L] else NA_character_
      ensg <- if (length(x) >= 3L && nzchar(x[3L])) x[3L] else NA_character_
      if (!is.na(ensg)) ensg <- sub("\\.\\d+$", "", ensg)
      c(sym, ensg)
    })
    mat <- do.call(rbind, rows)
    df <- data.frame(motif = mot, gene_symbol = mat[, 1L], ENSG = mat[, 2L],
                     stringsAsFactors = FALSE)
    df <- df[!is.na(df$gene_symbol) | !is.na(df$ENSG), , drop = FALSE]
    if (nrow(df)) {
      df <- df[!duplicated(df[, c("motif", "gene_symbol")]), , drop = FALSE]
      out[[i]] <- df
    }
  }
  do.call(rbind, out[!vapply(out, is.null, logical(1L))])
}

## ---------------------------------------------------------------------------
## 4) Loop over FET conditions
## ---------------------------------------------------------------------------
fet_keys <- names(go_with_genes_cfg)
message("  FET keys: ", paste(fet_keys, collapse = ", "))

for (fet in fet_keys) {
  go_path     <- go_with_genes_cfg[[fet]]
  targets_dir <- targets_dirs_cfg[[fet]]

  if (is.null(go_path) || !file.exists(go_path)) {
    message("  Skipping ", fet, ": GO-with-genes file not found (", go_path %||% "NULL", ")")
    next
  }
  if (is.null(targets_dir) || !dir.exists(targets_dir)) {
    message("  Skipping ", fet, ": targets dir not found (", targets_dir %||% "NULL", ")")
    next
  }

  message("  Processing ", fet, " ...")

  go_df <- read.delim(go_path, sep = "\t", stringsAsFactors = FALSE,
                      check.names = FALSE, na.strings = "")
  ## #region agent log
  try(
    debug_log(
      hypothesisId = "H4",
      location     = "05_go_gene_de_table.R:go_df_loaded",
      message      = paste0(
        "fet=", fet,
        "; cols=", paste(names(go_df), collapse = ","),
        "; has_genes=", "genes" %in% names(go_df),
        "; rename_env=", environmentName(environment(rename))
      )
    ),
    silent = TRUE
  )
  ## #endregion
  go_df <- go_df[!is.na(go_df$genes) & nzchar(go_df$genes), , drop = FALSE]
  if (nrow(go_df) == 0L) {
    message("    No rows with genes – skipping ", fet)
    next
  }

  exploded <- go_df %>%
    mutate(row_id = seq_len(n())) %>%
    tidyr::separate_rows(genes, sep = ";") %>%
    dplyr::rename(gene_symbol = genes)
  ## #region agent log
  try(
    debug_log(
      hypothesisId = "H5",
      location     = "05_go_gene_de_table.R:exploded_ready",
      message      = paste0(
        "fet=", fet,
        "; exploded_cols=", paste(names(exploded), collapse = ","),
        "; has_gene_symbol=", "gene_symbol" %in% names(exploded)
      )
    ),
    silent = TRUE
  )
  ## #endregion

  ensg_map <- parse_targets_for_ensg(targets_dir)

  if (!is.null(ensg_map) && nrow(ensg_map) > 0L) {
    exploded <- merge(exploded, ensg_map[, c("motif", "gene_symbol", "ENSG")],
                      by = c("motif", "gene_symbol"), all.x = TRUE)
  } else {
    exploded$ENSG <- NA_character_
  }

  exploded <- merge(exploded, de_lookup, by.x = "ENSG", by.y = "ensembl_id",
                    all.x = TRUE)

  de_cond <- fet_to_de_condition[fet]
  lfc_col_match  <- paste0("log2FoldChange_", de_cond)
  padj_col_match <- paste0("padj_", de_cond)

  exploded$is_de <- !is.na(exploded[[lfc_col_match]]) &
                    !is.na(exploded[[padj_col_match]]) &
                    abs(exploded[[lfc_col_match]]) >= de_lfc_threshold &
                    exploded[[padj_col_match]] < de_padj_threshold

  ## Restrict to DE targets only for the per-row gene output
  exploded_de <- exploded[exploded$is_de %in% TRUE, , drop = FALSE]
  if (nrow(exploded_de) == 0L) {
    message("    No DE targets for ", fet, " – skipping.")
    next
  }

  de_summary <- exploded_de %>%
    group_by(motif, description) %>%
    summarise(
      n_de_genes   = dplyr::n_distinct(gene_symbol),
      all_de_genes = paste(sort(unique(gene_symbol)), collapse = ";"),
      .groups = "drop"
    ) %>%
    mutate(all_de_genes = ifelse(n_de_genes == 0L, "", all_de_genes))

  exploded_de <- merge(exploded_de, de_summary, by = c("motif", "description"), all.x = TRUE)

  result <- exploded_de %>%
    transmute(
      motif   = motif,
      ENSG    = ENSG,
      gene    = gene_symbol,
      pathway = description,
      log2FoldChange_FUS = log2FoldChange_FUS,
      log2FoldChange_EWS = log2FoldChange_EWS,
      log2FoldChange_TAF = log2FoldChange_TAF,
      n_de_genes   = n_de_genes,
      all_de_genes = all_de_genes
    ) %>%
    dplyr::arrange(motif, pathway, gene)

  out_path <- file.path(go_dir, paste0("GO_motif_gene_DE_", fet, ".tsv"))
  write.table(result, out_path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
  message("    Wrote ", nrow(result), " rows to ", out_path)
}

message("Step 05 complete. Per-gene DE tables written to: ", go_dir)

## ---------------------------------------------------------------------------
## 5) Filtered GO tables: keep only motif-term rows with DE genes
## ---------------------------------------------------------------------------
message("  Building filtered GO-with-DE-genes tables ...")

## Build per-condition DE gene symbol sets (once)
de_gene_sets <- list()
for (de_name in names(de_files_cfg)) {
  de_path <- de_files_cfg[[de_name]]
  if (!file.exists(de_path)) next
  de_df <- openxlsx::read.xlsx(de_path)
  sig <- de_df[!is.na(de_df$padj) & de_df$padj < de_padj_threshold &
               !is.na(de_df$log2FoldChange) & abs(de_df$log2FoldChange) >= de_lfc_threshold, ]
  de_gene_sets[[de_name]] <- unique(sig$symbol[!is.na(sig$symbol) & nzchar(sig$symbol)])
  message("    ", de_name, ": ", length(de_gene_sets[[de_name]]), " DE gene symbols")
}

for (fet in fet_keys) {
  go_path <- go_with_genes_cfg[[fet]]
  if (is.null(go_path) || !file.exists(go_path)) next

  de_cond <- fet_to_de_condition[fet]
  de_syms <- de_gene_sets[[de_cond]]
  if (is.null(de_syms) || !length(de_syms)) {
    message("    No DE gene set for ", fet, " (condition ", de_cond, ") – skipping filtered table.")
    next
  }

  go_raw <- read.delim(go_path, sep = "\t", stringsAsFactors = FALSE,
                       check.names = FALSE, na.strings = "")
  go_raw <- go_raw[!is.na(go_raw$genes) & nzchar(go_raw$genes), , drop = FALSE]
  if (nrow(go_raw) == 0L) next

  gene_lists <- strsplit(go_raw$genes, ";", fixed = TRUE)
  de_intersect <- lapply(gene_lists, function(g) {
    hit <- intersect(g, de_syms)
    hit <- sort(unique(hit))
    hit
  })

  go_raw$DE_genes   <- vapply(de_intersect, paste, character(1L), collapse = ";")
  go_raw$n_DE_genes <- vapply(de_intersect, length, integer(1L))

  go_filtered <- go_raw[go_raw$n_DE_genes > 0L, , drop = FALSE]

  names(go_filtered)[names(go_filtered) == "genes"]   <- "target_genes"
  names(go_filtered)[names(go_filtered) == "n_genes"]  <- "n_target_genes"

  tsv_path  <- file.path(go_dir, paste0("GO_ISMARA_DE_", fet, ".tsv"))
  xlsx_path <- file.path(go_dir, paste0("GO_ISMARA_DE_", fet, ".xlsx"))

  write.table(go_filtered, tsv_path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, fet)
  openxlsx::writeData(wb, fet, go_filtered)
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)

  message("    GO_ISMARA_DE_", fet, ": ", nrow(go_filtered), " rows (TSV + XLSX)")
}

message("Step 05 fully complete. Output in: ", go_dir)

}
}
