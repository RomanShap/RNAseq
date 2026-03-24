## 06_tf_log2fc_tables.R
## Per-factor tables: one row per motif × constituent TF gene, with the TF
## gene's own DE log2FoldChange for FUS, EWSR1, TAF15.  Only TF genes that
## are DE in at least one condition are retained.
##
## Reads:  cfg$go$de_files  (same DE XLSX tables used by step 05)
##         output/ISMARA/03_diff_TF/GO/GO_motif_gene_DE_<FET>.tsv  (for motif list)
## Writes: output/ISMARA/03_diff_TF/GO/TF_log2FoldChange_<FET>.tsv  + .xlsx

if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Run from ISMARA_main.R.")
}

suppressPackageStartupMessages({
  library(rlang)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

message("Step 06: TF motif log2FoldChange summary tables")

go_dir <- ensure_dir(file.path(output_dir, "03_diff_TF"), "GO")

## -------------------------------------------------------------------------
## 1) Collect the union of motif names from step-05 outputs
## -------------------------------------------------------------------------
fet_keys <- names(cfg$go$go_with_genes)
if (is.null(fet_keys) || !length(fet_keys)) {
  message("06_tf_log2fc_tables: no FET keys in cfg$go$go_with_genes - skipping.")
} else {

de_tsv_files <- setNames(
  file.path(go_dir, paste0("GO_motif_gene_DE_", fet_keys, ".tsv")),
  fet_keys
)
existing <- file.exists(de_tsv_files)
if (!any(existing)) {
  message("06_tf_log2fc_tables: no GO_motif_gene_DE_*.tsv files found - skipping.")
} else {

motif_names <- character(0)
for (fet in fet_keys[existing]) {
  df <- read.delim(de_tsv_files[fet], sep = "\t", stringsAsFactors = FALSE,
                   check.names = FALSE, na.strings = "")
  motif_names <- union(motif_names, unique(df$motif))
}
message("  Found ", length(motif_names), " unique motifs across FET files")

## -------------------------------------------------------------------------
## 2) Split composite motif names into individual TF gene symbols
## -------------------------------------------------------------------------
motif_tf <- data.frame(motif = motif_names, stringsAsFactors = FALSE) %>%
  mutate(TF_gene_symbol = strsplit(motif, "_")) %>%
  tidyr::unnest(TF_gene_symbol)

message("  Expanded to ", nrow(motif_tf), " motif-TF pairs")

## -------------------------------------------------------------------------
## 3) Build a symbol-keyed DE lookup from the same DE files step 05 uses
## -------------------------------------------------------------------------
de_files_cfg <- cfg$go$de_files

de_lfc_threshold  <- cfg_shared$de$de$lfc  %||% 1
de_padj_threshold <- cfg_shared$de$de$padj %||% 0.05

cond_label_map <- c(FUS = "FUS", EWS = "EWSR1", TAF = "TAF15")

sym_lookup <- NULL
for (de_name in names(de_files_cfg)) {
  de_path <- de_files_cfg[[de_name]]
  if (!file.exists(de_path)) {
    warning("DE file not found: ", de_path)
    next
  }
  out_label <- cond_label_map[de_name]
  if (is.na(out_label)) {
    warning("No label mapping for DE key '", de_name, "' - skipping.")
    next
  }
  lfc_col  <- paste0("log2FoldChange_", out_label)
  padj_col <- paste0("padj_", out_label)

  message("  Reading DE: ", basename(de_path))
  de_df <- openxlsx::read.xlsx(de_path)
  de_df <- de_df[!is.na(de_df$symbol) & nzchar(de_df$symbol), , drop = FALSE]
  de_df <- de_df[, c("symbol", "log2FoldChange", "padj"), drop = FALSE]
  de_df <- de_df[order(de_df$padj, na.last = TRUE), , drop = FALSE]
  de_df <- de_df[!duplicated(de_df$symbol), , drop = FALSE]
  names(de_df) <- c("symbol", lfc_col, padj_col)

  if (is.null(sym_lookup)) {
    sym_lookup <- de_df
  } else {
    sym_lookup <- merge(sym_lookup, de_df, by = "symbol", all = TRUE)
  }
}

if (is.null(sym_lookup) || nrow(sym_lookup) == 0L) {
  message("06_tf_log2fc_tables: No DE data loaded - skipping.")
} else {

## -------------------------------------------------------------------------
## 4) Join TF genes with their own DE values and filter to DE genes
## -------------------------------------------------------------------------
motif_de <- merge(motif_tf, sym_lookup, by.x = "TF_gene_symbol", by.y = "symbol",
                  all.x = FALSE)

lfc_cols  <- paste0("log2FoldChange_", c("FUS", "EWSR1", "TAF15"))
padj_cols <- paste0("padj_", c("FUS", "EWSR1", "TAF15"))

is_de_any <- rep(FALSE, nrow(motif_de))
for (i in seq_along(lfc_cols)) {
  lfc_vals  <- motif_de[[lfc_cols[i]]]
  padj_vals <- motif_de[[padj_cols[i]]]
  is_de_any <- is_de_any | (
    !is.na(lfc_vals) & !is.na(padj_vals) &
    abs(lfc_vals) >= de_lfc_threshold &
    padj_vals < de_padj_threshold
  )
}

motif_de <- motif_de[is_de_any, , drop = FALSE]
message("  After DE filter: ", nrow(motif_de), " motif-TF rows")

result <- motif_de %>%
  dplyr::select(motif, TF_gene_symbol, all_of(lfc_cols)) %>%
  dplyr::arrange(motif, TF_gene_symbol)

## -------------------------------------------------------------------------
## 5) Write three per-factor tables (sorted by |log2FC| of that factor)
## -------------------------------------------------------------------------
factor_col_map <- c(
  FUS   = "log2FoldChange_FUS",
  EWSR1 = "log2FoldChange_EWSR1",
  TAF15 = "log2FoldChange_TAF15"
)

for (factor_name in names(factor_col_map)) {
  sort_col <- factor_col_map[factor_name]

  tbl <- result %>%
    dplyr::arrange(desc(abs(.data[[sort_col]])))

  tsv_path  <- file.path(go_dir, paste0("TF_log2FoldChange_", factor_name, ".tsv"))
  xlsx_path <- file.path(go_dir, paste0("TF_log2FoldChange_", factor_name, ".xlsx"))

  write.table(tbl, tsv_path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, factor_name)
  openxlsx::writeData(wb, factor_name, tbl)
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)

  message("    TF_log2FoldChange_", factor_name, ": ", nrow(tbl), " rows (TSV + XLSX)")
}

message("Step 06 complete. TF log2FoldChange tables written to: ", go_dir)

}
}
}
