## scripts/99_utils_3utr.R
## Helpers specific to the 3'UTR pipeline.

read_pairs_table <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    stop("Pairs table not found: ", path)
  }
  df <- readr::read_csv(path, show_col_types = FALSE, progress = FALSE)
  if ("...1" %in% names(df)) {
    df <- df[, setdiff(names(df), "...1"), drop = FALSE]
  }
  df
}

add_gene_symbol_column <- function(
    df,
    gene_col = c(
      "gene", "Gene", "GENE",
      "proximal_id", "Proximal_ID", "PROXIMAL_ID"
    )
) {
  gene_col <- intersect(gene_col, names(df))
  if (!length(gene_col)) {
    stop(paste0(
      "Could not find a gene-like column. ",
      "Expected one of: gene/Gene/GENE/proximal_id/Proximal_ID/PROXIMAL_ID."
    ))
  }
  gene_col <- gene_col[1L]
  g <- as.character(df[[gene_col]])
  g <- ifelse(is.na(g), NA_character_, g)
  # Strip everything after the first dot, e.g. GENE.SOMETHING -> GENE
  df$gene_symbol <- sub("\\..*$", "", g)
  df
}

extract_counts_matrix <- function(obj) {
  if (is.matrix(obj) || is.data.frame(obj)) {
    return(as.matrix(obj))
  }
  if (inherits(obj, "DESeqDataSet")) {
    return(DESeq2::counts(obj))
  }
  if (is.list(obj)) {
    for (nm in c("filtered_counts", "counts", "count_matrix", "count_data",
                 "countData", "matrix", "mat", "data")) {
      if (!is.null(obj[[nm]])) {
        return(as.matrix(obj[[nm]]))
      }
    }
  }
  stop("Unsupported expression counts format in expression_counts_rds.")
}

load_expression_genes <- function(expr_rds, id_type_out = "SYMBOL") {
  if (is.null(expr_rds) || !file.exists(expr_rds)) {
    warning("expression_counts_rds not found; expression filtering will be skipped.")
    return(NULL)
  }
  expr_obj <- readRDS(expr_rds)
  counts <- extract_counts_matrix(expr_obj)
  if (is.null(rownames(counts))) {
    stop("Expression counts matrix has no rownames (gene IDs).")
  }

  genes <- unique(na.omit(rownames(counts)))
  in_type <- guess_gene_id_type(genes)
  if (!is.na(in_type) && !is.na(id_type_out) && in_type != id_type_out) {
    genes <- map_gene_ids_vec(genes, from = in_type, to = id_type_out)
  }
  unique(na.omit(as.character(genes)))
}

build_sample_info <- function(cfg) {
  if (is.null(cfg$conditions$sets)) {
    stop("cfg$conditions$sets is required.")
  }
  sets <- cfg$conditions$sets
  cond_order <- cfg$conditions$order
  if (is.null(cond_order) || !length(cond_order)) {
    cond_order <- names(sets)
  }
  samples <- unlist(sets[cond_order], use.names = FALSE)
  conditions <- rep(cond_order, lengths(sets[cond_order]))
  sample_info <- data.frame(
    sample    = samples,
    condition = conditions,
    stringsAsFactors = FALSE
  )
  rownames(sample_info) <- sample_info$sample
  sample_info$condition <- factor(sample_info$condition, levels = cond_order)
  sample_info
}

match_metric_columns <- function(colnames_vec, expected_cols, context = "metric") {
  match_sample_columns(colnames_vec = colnames_vec,
                       sample_ids   = expected_cols,
                       context      = context)
}

metric_matrix_from_pairs <- function(df, metric, sample_ids) {
  if (is.null(df$gene_symbol)) {
    stop("df must contain 'gene_symbol' column.")
  }
  if (metric %in% c("prox", "dist")) {
    expected <- paste0(sample_ids, "_", metric)
  } else {
    expected <- paste0(metric, "_", sample_ids)
  }

  cols <- match_metric_columns(
    colnames_vec = colnames(df),
    expected_cols = expected,
    context = paste0("metric_matrix_from_pairs(", metric, ")")
  )

  mat <- as.matrix(df[, cols, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- df$gene_symbol
  colnames(mat) <- sample_ids
  mat
}

get_condition_prefix <- function(cfg, cond) {
  if (is.null(cfg$conditions$table_prefix) ||
      is.null(cfg$conditions$table_prefix[[cond]])) {
    stop("Missing table_prefix for condition: ", cond)
  }
  cfg$conditions$table_prefix[[cond]]
}

# Filter out outlier samples (e.g., wt1) from sample_info and metric matrices
filter_outlier_samples <- function(sample_info, metric_matrices, pairs_tables, outlier_samples) {
  if (is.null(outlier_samples) || length(outlier_samples) == 0) {
    return(list(sample_info = sample_info, metric_matrices = metric_matrices, pairs_tables = pairs_tables))
  }
  
  # Filter sample_info
  keep_samples <- !sample_info$sample %in% outlier_samples
  sample_info_filtered <- sample_info[keep_samples, , drop = FALSE]
  sample_info_filtered$condition <- factor(sample_info_filtered$condition, 
                                           levels = levels(sample_info$condition))
  
  # Filter metric matrices
  metric_matrices_filtered <- metric_matrices
  for (dataset_name in names(metric_matrices)) {
    for (metric_name in names(metric_matrices[[dataset_name]])) {
      mat <- metric_matrices[[dataset_name]][[metric_name]]
      # Remove columns corresponding to outlier samples
      keep_cols <- !colnames(mat) %in% outlier_samples
      metric_matrices_filtered[[dataset_name]][[metric_name]] <- mat[, keep_cols, drop = FALSE]
    }
  }
  
  # Filter pairs_tables (remove columns for outlier samples)
  pairs_tables_filtered <- pairs_tables
  for (dataset_name in names(pairs_tables)) {
    df <- pairs_tables[[dataset_name]]
    # Remove columns that match outlier samples (prox, dist, and metric columns)
    cols_to_remove <- c()
    for (outlier in outlier_samples) {
      # Remove _prox, _dist, and metric columns for this outlier
      pattern <- paste0("^", gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", outlier), "(_prox|_dist)$")
      cols_to_remove <- c(cols_to_remove, grep(pattern, colnames(df), value = TRUE))
      # Also remove metric columns (e.g., RUD_wt1, PUD_wt1, DUD_wt1)
      for (metric in c("RUD", "PUD", "DUD")) {
        pattern2 <- paste0("^", metric, "_", gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", outlier), "$")
        cols_to_remove <- c(cols_to_remove, grep(pattern2, colnames(df), value = TRUE))
      }
    }
    cols_to_remove <- unique(cols_to_remove)
    cols_to_keep <- setdiff(colnames(df), cols_to_remove)
    pairs_tables_filtered[[dataset_name]] <- df[, cols_to_keep, drop = FALSE]
  }
  
  list(
    sample_info = sample_info_filtered,
    metric_matrices = metric_matrices_filtered,
    pairs_tables = pairs_tables_filtered
  )
}
