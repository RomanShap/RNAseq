## 07_tf_as_tables.R
## Per-factor tables: one row per motif x constituent TF gene x AS event,
## with the TF gene's own dPSI and MV[dPSI] for FUS, EWSR1, TAF15, plus
## genomic coordinates.  Only TF-event pairs that pass the AS pipeline
## filters in at least one condition are retained, but dPSI/MV values are
## filled from the full vast-tools diff tables for all conditions.
##
## Reads:  cfg$go$as_files            (filtered events, for the spliced set)
##         vast-tools diff_*_vs_WT.tab (full dPSI + MV values)
##         vast-tools INCLUSION_LEVELS (for COORD)
##         output/ISMARA/03_diff_TF/GO/GO_motif_gene_DE_<FET>.tsv (motif list)
## Writes: output/ISMARA/03_diff_TF/GO/TF_dPSI_<FET>.tsv  + .xlsx

if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Run from ISMARA_main.R.")
}

suppressPackageStartupMessages({
  library(rlang)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

message("Step 07: TF motif alternative-splicing (dPSI) summary tables")

go_dir <- ensure_dir(file.path(output_dir, "03_diff_TF"), "GO")

## -------------------------------------------------------------------------
## 1) Validate config
## -------------------------------------------------------------------------
fet_keys     <- names(cfg$go$go_with_genes)
as_files_cfg <- cfg$go$as_files

if (is.null(fet_keys) || !length(fet_keys)) {
  message("07_tf_as_tables: no FET keys in cfg$go$go_with_genes - skipping.")
} else if (is.null(as_files_cfg) || !length(as_files_cfg)) {
  message("07_tf_as_tables: no as_files in cfg$go - skipping.")
} else {

## -------------------------------------------------------------------------
## 2) Collect the union of motif names from step-05 outputs
## -------------------------------------------------------------------------
de_tsv_files <- setNames(
  file.path(go_dir, paste0("GO_motif_gene_DE_", fet_keys, ".tsv")),
  fet_keys
)
existing <- file.exists(de_tsv_files)
if (!any(existing)) {
  message("07_tf_as_tables: no GO_motif_gene_DE_*.tsv files found - skipping.")
} else {

motif_names <- character(0)
for (fet in fet_keys[existing]) {
  df <- read.delim(de_tsv_files[fet], sep = "\t", stringsAsFactors = FALSE,
                   check.names = FALSE, na.strings = "")
  motif_names <- union(motif_names, unique(df$motif))
}
message("  Found ", length(motif_names), " unique motifs across FET files")

## -------------------------------------------------------------------------
## 3) Split composite motif names into individual TF gene symbols
## -------------------------------------------------------------------------
motif_tf <- data.frame(motif = motif_names, stringsAsFactors = FALSE) %>%
  mutate(TF_gene_symbol = strsplit(motif, "_")) %>%
  tidyr::unnest(TF_gene_symbol)

message("  Expanded to ", nrow(motif_tf), " motif-TF pairs")

## -------------------------------------------------------------------------
## 4a) Build the "spliced" set from filtered_events (defines which events
##     passed the AS pipeline thresholds in each condition)
## -------------------------------------------------------------------------
dpsi_threshold   <- cfg_shared$as$splicing_filter$dpsi_threshold %||% 0
cond_label_map   <- c(FUS = "FUS", EWS = "EWSR1", TAF = "TAF15")

spliced_frames <- list()
for (as_name in names(as_files_cfg)) {
  as_path <- as_files_cfg[[as_name]]
  if (!file.exists(as_path)) { warning("AS file not found: ", as_path); next }
  out_label <- cond_label_map[as_name]
  if (is.na(out_label)) { warning("No label mapping for '", as_name, "'"); next }

  message("  Reading filtered events: ", basename(as_path))
  as_df <- read.delim(as_path, sep = "\t", stringsAsFactors = FALSE,
                      check.names = FALSE, na.strings = "")
  as_df <- as_df[, c("GENE", "EVENT", "E[dPsi]"), drop = FALSE]
  names(as_df) <- c("symbol", "event", "dpsi")
  as_df <- as_df[!is.na(as_df$symbol) & nzchar(as_df$symbol), , drop = FALSE]

  if (dpsi_threshold > 0) {
    as_df <- as_df[!is.na(as_df$dpsi) & abs(as_df$dpsi) >= dpsi_threshold, , drop = FALSE]
  }

  spliced_frames[[as_name]] <- as_df[, c("symbol", "event"), drop = FALSE]
}

if (!length(spliced_frames)) {
  message("07_tf_as_tables: No AS filtered events loaded - skipping.")
} else {

spliced_all <- do.call(rbind, spliced_frames)
spliced_all <- spliced_all[!duplicated(spliced_all[, c("symbol", "event")]), , drop = FALSE]

## -------------------------------------------------------------------------
## 4b) Read full dPSI + MV from vast-tools diff_*_vs_WT.tab for ALL events
## -------------------------------------------------------------------------
vt_dir <- cfg_shared$as$vast_tools_dir
diff_label_map <- c(FUSKO = "FUS", EWSR1KO = "EWSR1", TAF15KO = "TAF15")

diff_frames <- list()
if (!is.null(vt_dir) && dir.exists(vt_dir)) {
  for (raw_cond in names(diff_label_map)) {
    diff_path <- file.path(vt_dir, paste0("diff_", raw_cond, "_vs_WT.tab"))
    if (!file.exists(diff_path)) next
    out_label <- diff_label_map[raw_cond]

    message("  Reading diff table: ", basename(diff_path))
    ddf <- read.delim(diff_path, sep = "\t", stringsAsFactors = FALSE,
                      check.names = FALSE, na.strings = "")
    needed <- c("GENE", "EVENT", "E[dPsi]", "MV[dPsi]_at_0.95")
    if (!all(needed %in% names(ddf))) {
      warning("diff table missing expected columns: ", diff_path)
      next
    }
    ddf <- ddf[, needed, drop = FALSE]
    names(ddf) <- c("symbol", "event", "dpsi", "mv")
    ddf <- ddf[!is.na(ddf$symbol) & nzchar(ddf$symbol), , drop = FALSE]
    ddf$condition <- out_label
    diff_frames[[out_label]] <- ddf
  }
}

if (!length(diff_frames)) {
  message("07_tf_as_tables: No diff_* tables found - skipping.")
} else {

all_events <- do.call(rbind, diff_frames)

## -------------------------------------------------------------------------
## 5) Look up coordinates from the vast-tools inclusion table
## -------------------------------------------------------------------------
incl_file <- NULL
if (!is.null(vt_dir) && dir.exists(vt_dir)) {
  candidates <- list.files(vt_dir, pattern = "^INCLUSION_LEVELS.*\\.tab$", full.names = TRUE)
  if (length(candidates)) incl_file <- candidates[1]
}

if (!is.null(incl_file)) {
  message("  Reading coordinates from: ", basename(incl_file))
  incl <- read.delim(incl_file, sep = "\t", stringsAsFactors = FALSE,
                     check.names = FALSE, na.strings = "", nrows = -1L)
  coord_map <- incl[, c("EVENT", "COORD"), drop = FALSE]
  coord_map <- coord_map[!duplicated(coord_map$EVENT), , drop = FALSE]
  all_events <- merge(all_events, coord_map, by.x = "event", by.y = "EVENT", all.x = TRUE)
  names(all_events)[names(all_events) == "COORD"] <- "coord"
} else {
  message("  Warning: vast-tools inclusion table not found - coord will be NA.")
  all_events$coord <- NA_character_
}

## -------------------------------------------------------------------------
## 6) Pivot to wide: dPSI and MVdPSI columns per condition
## -------------------------------------------------------------------------
wide_dpsi <- all_events %>%
  dplyr::select(symbol, event, coord, condition, dpsi) %>%
  tidyr::pivot_wider(id_cols = c(symbol, event, coord),
                     names_from = condition, values_from = dpsi,
                     names_prefix = "dPSI_")

wide_mv <- all_events %>%
  dplyr::select(symbol, event, coord, condition, mv) %>%
  tidyr::pivot_wider(id_cols = c(symbol, event, coord),
                     names_from = condition, values_from = mv,
                     names_prefix = "MVdPSI_")

wide <- merge(wide_dpsi, wide_mv, by = c("symbol", "event", "coord"), all = TRUE)

dpsi_cols <- paste0("dPSI_",   c("FUS", "EWSR1", "TAF15"))
mv_cols   <- paste0("MVdPSI_", c("FUS", "EWSR1", "TAF15"))
for (col in c(dpsi_cols, mv_cols)) {
  if (!col %in% names(wide)) wide[[col]] <- NA_real_
}

## -------------------------------------------------------------------------
## 7) Join with motif-TF pairs, restrict to spliced TF-event pairs
## -------------------------------------------------------------------------
motif_as <- merge(motif_tf, wide, by.x = "TF_gene_symbol", by.y = "symbol",
                  all.x = FALSE)

key_all     <- paste(motif_as$TF_gene_symbol, motif_as$event, sep = "__")
key_spliced <- paste(spliced_all$symbol, spliced_all$event, sep = "__")
motif_as <- motif_as[key_all %in% key_spliced, , drop = FALSE]
message("  After AS filter: ", nrow(motif_as), " motif-TF-event rows")

result <- motif_as %>%
  dplyr::select(motif, TF_gene_symbol, event, coord,
         all_of(dpsi_cols), all_of(mv_cols)) %>%
  dplyr::arrange(motif, TF_gene_symbol, event)

## -------------------------------------------------------------------------
## 8) Write three per-factor tables (sorted by |dPSI| of that factor)
## -------------------------------------------------------------------------
factor_col_map <- c(
  FUS   = "dPSI_FUS",
  EWSR1 = "dPSI_EWSR1",
  TAF15 = "dPSI_TAF15"
)

for (factor_name in names(factor_col_map)) {
  sort_col <- factor_col_map[factor_name]

  tbl <- result %>%
    dplyr::arrange(desc(abs(.data[[sort_col]])))

  tsv_path  <- file.path(go_dir, paste0("TF_dPSI_", factor_name, ".tsv"))
  xlsx_path <- file.path(go_dir, paste0("TF_dPSI_", factor_name, ".xlsx"))

  write.table(tbl, tsv_path, sep = "\t", row.names = FALSE, quote = FALSE, na = "")

  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, factor_name)
  openxlsx::writeData(wb, factor_name, tbl)
  openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)

  message("    TF_dPSI_", factor_name, ": ", nrow(tbl), " rows (TSV + XLSX)")
}

message("Step 07 complete. TF dPSI tables written to: ", go_dir)

}
}
}
}
