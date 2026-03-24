## scripts/02_deseq_bimodal_filter.R
## DESeq2 + bimodal expression filter for all conditions vs reference.

if (!exists("COUNT_DATA_GENE")) stop("'COUNT_DATA_GENE' not found.")
if (!exists("SAMPLE_INFO"))   stop("'SAMPLE_INFO' not found.")
if (!exists("DE_LFC"))        stop("'DE_LFC' not found.")
if (!exists("DE_PADJ"))       stop("'DE_PADJ' not found.")
if (!exists("output_dir"))    stop("'output_dir' not found.")

out_dir_de <- ensure_dir(output_dir, "02_deseq")

## Choose reference condition
all_conditions <- unique(SAMPLE_INFO$condition)

ref_level <- if (!is.null(cfg$de$reference)) {
  cfg$de$reference
} else if ("NT" %in% all_conditions) {
  "NT"
} else if ("WT" %in% all_conditions) {
  "WT"
} else {
  all_conditions[1]
}

if (!ref_level %in% all_conditions) {
  stop("Reference level '", ref_level, "' not found in SAMPLE_INFO$condition.")
}

message("DESeq2 reference condition: ", ref_level)
## Run DESeq2 with bimodal filter
de_obj <- run_deseq_bimodal(
  counts         = COUNT_DATA_GENE,
  sample_info    = SAMPLE_INFO,
  ref_level      = ref_level,
  padj_threshold = DE_PADJ
)
# print(head(de_obj))
DESEQ_DDS <- de_obj$dds
DE_RESULTS <- de_obj$results
FILTERED_COUNTS <- de_obj$filtered_counts

## Save per-contrast results
for (cond in names(DE_RESULTS)) {
  res_df <- DE_RESULTS[[cond]]
  fname_xlsx <- file.path(out_dir_de, paste0("DE_", cond, "_vs_", ref_level, ".xlsx"))
  fname_rds  <- file.path(out_dir_de, paste0("DE_", cond, "_vs_", ref_level, ".rds"))
  openxlsx::write.xlsx(res_df, fname_xlsx, rowNames = FALSE)
  saveRDS(res_df, fname_rds)
  message("Saved DE result for ", cond, " vs ", ref_level, " to: ", fname_xlsx)
}

## Save combined list for downstream scripts
saveRDS(DE_RESULTS, file.path(out_dir_de, "DE_results_list.rds"))

## Save filtered counts matrix
saveRDS(FILTERED_COUNTS, file.path(out_dir_de, "filtered_counts_matrix.rds"))
fname_xlsx <- file.path(out_dir_de, "filtered_counts_matrix.xlsx")
openxlsx::write.xlsx(FILTERED_COUNTS, fname_xlsx, rowNames = TRUE)
message("Saved filtered counts matrix to: ", fname_xlsx)

## Also save a plain-text, shareable version (compressed TSV)
## - First column is gene_id (ENSG)
## - Remaining columns are samples (raw integer counts)
tsv_gz_path <- file.path(out_dir_de, "filtered_counts_matrix.tsv.gz")
filtered_counts_df <- data.frame(
  gene_id = rownames(FILTERED_COUNTS),
  FILTERED_COUNTS,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
con <- gzfile(tsv_gz_path, open = "wt")
utils::write.table(
  filtered_counts_df,
  file      = con,
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE,
  col.names = TRUE
)
close(con)
message("Saved filtered counts matrix (TSV.GZ) to: ", tsv_gz_path)

## Save the sample info aligned to the filtered counts columns
sample_info_out <- SAMPLE_INFO
if (!all(colnames(FILTERED_COUNTS) %in% rownames(sample_info_out))) {
  stop("Filtered counts columns do not all exist in SAMPLE_INFO rownames; cannot export sample info.")
}
sample_info_out <- sample_info_out[colnames(FILTERED_COUNTS), , drop = FALSE]
sample_info_path <- file.path(out_dir_de, "filtered_counts_sample_info.tsv")
utils::write.table(
  data.frame(sample = rownames(sample_info_out), sample_info_out, check.names = FALSE),
  file      = sample_info_path,
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE,
  col.names = TRUE
)
message("Saved sample info for filtered counts to: ", sample_info_path)

## Save bimodal filter thresholds (per sample; on log2(1+counts) scale)
## This helps others reproduce the "reliably expressed" gene set.
if (!is.null(de_obj$filters) && !is.null(de_obj$filters$thresholds)) {
  thr <- de_obj$filters$thresholds
  # region agent log
  try({
    log_path <- "/hdd/home/roman/.cursor/debug.log"
    log_entry <- list(
      id          = paste0("log_", as.integer(as.numeric(Sys.time()) * 1000)),
      timestamp   = as.numeric(Sys.time()) * 1000,
      location    = "02_deseq_bimodal_filter.R:thr",
      message     = "bimodal thresholds vector before data.frame",
      data        = list(
        thr_length        = length(thr),
        thr_names_present = !is.null(names(thr)),
        thr_names_length  = if (is.null(names(thr))) 0L else length(names(thr))
      ),
      runId       = "pre-fix",
      hypothesisId = "H1"
    )
    cat(jsonlite::toJSON(log_entry, auto_unbox = TRUE), "\n",
        file = log_path, append = TRUE)
  }, silent = TRUE)
  # endregion

  ## Ensure thresholds are named per-sample so data.frame() rows align
  if (is.null(names(thr)) || length(names(thr)) == 0L) {
    # Prefer the filtered counts column names if lengths match
    if (length(thr) == ncol(FILTERED_COUNTS)) {
      names(thr) <- colnames(FILTERED_COUNTS)
    } else if (length(thr) == nrow(SAMPLE_INFO)) {
      # Fallback: use SAMPLE_INFO rownames if those lengths match
      names(thr) <- rownames(SAMPLE_INFO)
    }

    # region agent log
    try({
      log_path <- "/hdd/home/roman/.cursor/debug.log"
      log_entry <- list(
        id        = paste0("log_", as.integer(as.numeric(Sys.time()) * 1000)),
        timestamp = as.numeric(Sys.time()) * 1000,
        location  = "02_deseq_bimodal_filter.R:thr_names_fix",
        message   = "applied names(thr) fix before data.frame",
        data      = list(
          thr_length        = length(thr),
          thr_names_present = !is.null(names(thr)),
          thr_names_length  = if (is.null(names(thr))) 0L else length(names(thr))
        ),
        runId       = "fix1",
        hypothesisId = "H1"
      )
      cat(jsonlite::toJSON(log_entry, auto_unbox = TRUE), "\n",
          file = log_path, append = TRUE)
    }, silent = TRUE)
    # endregion
  }

  thr_df <- data.frame(
    sample = names(thr),
    threshold_log2_1p = as.numeric(thr),
    threshold_counts  = pmax(0, (2^as.numeric(thr)) - 1),
    stringsAsFactors  = FALSE
  )
  thr_path <- file.path(out_dir_de, "bimodal_thresholds_per_sample.tsv")
  utils::write.table(
    thr_df,
    file      = thr_path,
    sep       = "\t",
    quote     = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )
  message("Saved bimodal thresholds to: ", thr_path)
}

## Save the list of kept genes (reliably expressed by the bimodal rule)
kept_genes_path <- file.path(out_dir_de, "filtered_genes.tsv")
utils::write.table(
  data.frame(gene_id = rownames(FILTERED_COUNTS), stringsAsFactors = FALSE),
  file      = kept_genes_path,
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE,
  col.names = TRUE
)
message("Saved filtered gene IDs to: ", kept_genes_path)

## Combined DE table: one row per gene, ensembl_id + symbol/gene_symbol + log2FoldChange/padj per condition
conds <- names(DE_RESULTS)
sel_cols <- c("ensembl_id", "symbol", "log2FoldChange", "padj")
res_pieces <- lapply(conds, function(cn) {
  df <- DE_RESULTS[[cn]][, sel_cols]
  names(df)[names(df) == "log2FoldChange"] <- paste0("log2FoldChange_", cn)
  names(df)[names(df) == "padj"]           <- paste0("padj_", cn)
  df
})
combined_all <- Reduce(
  function(x, y) dplyr::full_join(x, y, by = "ensembl_id"),
  res_pieces
)
## Ensure we have a single symbol column:
## 1) Coalesce any symbol-like columns created by joins
## 2) Fall back to re-annotating from Ensembl IDs if needed
sym_cols <- names(combined_all)[grepl("^symbol", names(combined_all))]
if (length(sym_cols) > 0L) {
  combined_all$symbol <- do.call(dplyr::coalesce, as.list(combined_all[, sym_cols, drop = FALSE]))
  combined_all <- combined_all[, setdiff(names(combined_all), sym_cols)]
}
if (!"symbol" %in% names(combined_all)) {
  combined_all <- add_gene_symbols(combined_all, keycol = "ensembl_id", new_col = "symbol")
}
## Also provide an explicit 'gene_symbol' alias column for convenience
combined_all$gene_symbol <- combined_all$symbol
## Drop the intermediate 'symbol' column from the exported tables;
## keep only 'ensembl_id' and 'gene_symbol' as identifiers.
combined_all$symbol <- NULL
col_order <- c("ensembl_id", "gene_symbol",
  as.vector(rbind(paste0("log2FoldChange_", conds), paste0("padj_", conds))))
combined_all <- combined_all[, intersect(col_order, names(combined_all))]
fname_combined <- file.path(out_dir_de, "DE_combined_all.xlsx")
openxlsx::write.xlsx(combined_all, fname_combined, rowNames = FALSE)
message("Saved combined DE table (all genes) to: ", fname_combined)

## Filtered combined: genes that in at least one condition pass |log2FoldChange| > DE_LFC and padj < DE_PADJ
lfc_cols  <- paste0("log2FoldChange_", conds)
padj_cols <- paste0("padj_", conds)
lfc_mat   <- as.matrix(combined_all[, lfc_cols, drop = FALSE])
padj_mat  <- as.matrix(combined_all[, padj_cols, drop = FALSE])
pass_mat  <- (padj_mat < DE_PADJ) & (abs(lfc_mat) > DE_LFC)
keep      <- rowSums(pass_mat, na.rm = TRUE) > 0
combined_filtered <- combined_all[keep, ]
fname_filtered <- file.path(out_dir_de, "DE_combined_filtered.xlsx")
openxlsx::write.xlsx(combined_filtered, fname_filtered, rowNames = FALSE)
message("Saved combined DE table (filtered: |log2FC| > ", DE_LFC, ", padj < ", DE_PADJ,
        " in >= 1 sample) to: ", fname_filtered)

# create Venn diagrams (up / down) from DE .rds results in the FET DE output folder
create_DE_venn_rds <- function(
  de_dir = "/hdd/home/roman/FETseq/DE_output_cursor/output/02_deseq",
  file_pattern = "^DE_.*_vs_WT\\.rds$",
  padj_col = "padj",
  lfc_col = "log2FoldChange",
  padj_cutoff = 0.05,
  lfc_cutoff = 1,
  outdir = file.path(de_dir, "venn_plots")
) {
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

  files <- list.files(de_dir, pattern = file_pattern, full.names = TRUE)
  if (length(files) == 0) {
    message("No DE .rds files found in ", de_dir)
    return(invisible(NULL))
  }

  Up <- list(); Down <- list()
  for (f in files) {
    res <- tryCatch(readRDS(f), error = function(e) { message("Failed to read ", f); NULL })
    if (is.null(res)) next
    # coerce to data.frame if possible
    df <- tryCatch(as.data.frame(res), error = function(e) NULL)
    if (is.null(df)) next

    # get gene ids from rownames or common columns
    genes <- if (!is.null(rownames(df)) && !any(rownames(df) == "")) rownames(df) else {
      gcol <- intersect(c("gene", "GENE", "gene_id", "geneID"), colnames(df))
      if (length(gcol)) df[[gcol[1]]] else stop("No gene identifiers found in ", f)
    }

    if (!(padj_col %in% colnames(df)) || !(lfc_col %in% colnames(df))) {
      message("Skipping ", basename(f), ": missing required columns ", padj_col, " or ", lfc_col)
      next
    }

    padj <- df[[padj_col]]
    lfc <- df[[lfc_col]]
    sig <- !is.na(padj) & padj < padj_cutoff
    upg <- unique(genes[sig & lfc >= lfc_cutoff])
    downg <- unique(genes[sig & lfc <= -lfc_cutoff])
    label <- sub("^DE_", "", sub("_vs_WT\\.rds$", "", basename(f)))
    Up[[label]] <- upg
    Down[[label]] <- downg
  }

  plot_sets <- function(sets, name) {
    sets <- sets[lengths(sets) > 0]
    if (length(sets) < 2 || length(sets) > 5) {
      message("Skipping ", name, ": need 2–5 non-empty sets (found ", length(sets), ").")
      return(invisible(NULL))
    }
    if (!requireNamespace("eulerr", quietly = TRUE)) stop("Install package 'eulerr' (install.packages('eulerr'))")
    cols <- if (requireNamespace("RColorBrewer", quietly = TRUE)) RColorBrewer::brewer.pal(max(3, length(sets)), "Set2") else rep("#999999", length(sets))
    fit <- eulerr::euler(sets)
    outpdf <- file.path(outdir, paste0("venn_", name, ".pdf"))
    pdf(outpdf, width = 7, height = 7)
    plot(fit, fills = list(fill = cols, alpha = 0.6), labels = list(font = 2), quantities = TRUE)
    dev.off()
    message("Wrote: ", outpdf)
  }

  plot_sets(Up, "upregulated")
  plot_sets(Down, "downregulated")
  invisible(list(up = Up, down = Down))
}

# Example: run with defaults (uncomment to execute)
# create_DE_venn_rds()

# stop("Finished 02_deseq")