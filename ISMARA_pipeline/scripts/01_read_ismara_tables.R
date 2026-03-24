## 01_read_ismara_tables.R
## Read ISMARA activity tables and build sample_info.
##
## UPDATED: Prefers per-condition activity_table + delta_table files
## (like legacy scripts). Falls back to active_matrices (replicates) or
## averaged_report if not available.

if (!exists("cfg"))        stop("'cfg' not found (configuration list).")
if (!exists("output_dir")) stop("'output_dir' not found.")

out_dir_step <- ensure_dir(output_dir, "01_input")

ismara_cfg <- if (!is.null(cfg$ismara)) cfg$ismara else list()

## ----------------------------------------------------------------------
## Helper: read activity_table or delta_table (samples x motifs format)
## ----------------------------------------------------------------------

read_activity_or_delta_table <- function(path) {
  path_norm <- normalizePath(path, mustWork = TRUE)
  message("Reading ISMARA table: ", path_norm)
  df <- read.delim(path_norm, header = TRUE, sep = "\t", check.names = FALSE)
  
  if (ncol(df) < 2L) {
    stop("File '", path_norm, "' must have at least 2 columns (sample + features).")
  }
  
  # First column is sample/condition, rest are motifs
  sample_col <- df[[1]]
  feature_names <- colnames(df)[-1]
  
  # Convert numeric columns first (handle comma as decimal separator)
  df_numeric <- df[, -1, drop = FALSE]
  for (j in seq_len(ncol(df_numeric))) {
    if (is.character(df_numeric[, j])) {
      df_numeric[, j] <- as.numeric(gsub(",", ".", df_numeric[, j]))
    }
  }
  
  mat <- as.matrix(df_numeric)
  
  # Ensure unique rownames (handle duplicates within file if any)
  sample_col_char <- as.character(sample_col)
  if (any(duplicated(sample_col_char))) {
    sample_col_char <- make.unique(sample_col_char, sep = "_dup")
    message("Warning: Duplicate sample names found in file, made unique: ", path_norm)
  }
  rownames(mat) <- sample_col_char
  colnames(mat) <- feature_names
  
  mat
}

## ----------------------------------------------------------------------
## Helper: read one active_matrices file (motifs x samples)
## ----------------------------------------------------------------------

read_active_matrices <- function(path) {
  path_norm <- normalizePath(path, mustWork = TRUE)
  message("Reading ISMARA active_matrices: ", path_norm)
  df <- read.delim(path_norm, header = TRUE, sep = "\t", check.names = FALSE)

  if (ncol(df) < 3L) {
    stop("File '", path_norm, "' must have at least 3 columns (#motif, significance, samples...).")
  }

  motif_col       <- df[[1]]
  sample_columns  <- colnames(df)[-(1:2)]   # drop #motif + significance
  if (!length(sample_columns)) {
    stop("No sample columns found in '", path_norm, "'.")
  }

  mat <- as.matrix(df[, sample_columns, drop = FALSE])
  rownames(mat) <- motif_col
  colnames(mat) <- sample_columns
  mat
}

## ----------------------------------------------------------------------
## Strategy (in priority order):
## 1) If per-condition activity_table + delta_table are configured, use them (legacy style)
## 2) If per-condition active_matrices are configured, use replicates
## 3) Otherwise, fall back to averaged_report tables
## ----------------------------------------------------------------------

per_condition_activity_paths <- list(
  EWS   = ismara_cfg$ews_activity_table,
  FUS   = ismara_cfg$fus_activity_table,
  TAF15 = ismara_cfg$taf15_activity_table
)

per_condition_delta_paths <- list(
  EWS   = ismara_cfg$ews_delta_table,
  FUS   = ismara_cfg$fus_delta_table,
  TAF15 = ismara_cfg$taf15_delta_table
)

has_activity_tables <- any(vapply(per_condition_activity_paths, 
                                  function(x) !is.null(x) && nzchar(x), logical(1)))

per_condition_active_matrices_paths <- list(
  EWS   = ismara_cfg$ews_active_matrices,
  FUS   = ismara_cfg$fus_active_matrices,
  TAF15 = ismara_cfg$taf15_active_matrices
)

has_active_matrices <- any(vapply(per_condition_active_matrices_paths,
                                  function(x) !is.null(x) && nzchar(x), logical(1)))

if (has_activity_tables) {
  message("Using per-condition ISMARA activity_table + delta_table (legacy style).")
  
  activity_mats <- list()
  delta_mats <- list()
  
  for (nm in names(per_condition_activity_paths)) {
    act_path <- per_condition_activity_paths[[nm]]
    del_path <- per_condition_delta_paths[[nm]]
    
    if (is.null(act_path) || !nzchar(act_path)) next
    if (is.null(del_path) || !nzchar(del_path)) {
      message("Warning: activity_table found for ", nm, " but no delta_table. Skipping.")
      next
    }
    
    activity_mats[[nm]] <- read_activity_or_delta_table(act_path)
    delta_mats[[nm]]    <- read_activity_or_delta_table(del_path)
    
    # Verify they have same dimensions and features
    if (!identical(dim(activity_mats[[nm]]), dim(delta_mats[[nm]]))) {
      stop("activity_table and delta_table for ", nm, " have different dimensions.")
    }
    if (!identical(colnames(activity_mats[[nm]]), colnames(delta_mats[[nm]]))) {
      stop("activity_table and delta_table for ", nm, " have different motif names.")
    }
  }
  
  if (length(activity_mats) == 0L) {
    stop("No valid activity_table + delta_table pairs found.")
  }
  
  # Align by motif names (features)
  motif_sets <- lapply(activity_mats, colnames)
  motif_intersect <- Reduce(intersect, motif_sets)
  
  if (length(motif_intersect) == 0L) {
    stop("No common motifs found across activity_table files.")
  }
  
  motif_union <- Reduce(union, motif_sets)
  if (length(motif_intersect) < length(motif_union)) {
    missing <- setdiff(motif_union, motif_intersect)
    message("Warning: Some motifs are missing in some files. Using intersection of ",
            length(motif_intersect), " motifs (dropping ", length(missing), " motifs).")
  }
  
  # Sort motifs consistently and align all matrices
  motif_sorted <- sort(motif_intersect)
  activity_mats_aligned <- lapply(activity_mats, function(m) {
    m[, motif_sorted, drop = FALSE]
  })
  delta_mats_aligned <- lapply(delta_mats, function(m) {
    m[, motif_sorted, drop = FALSE]
  })
  
  # Merge activity and delta matrices (rbind since rows are samples/conditions)
  # Note: WT samples may appear in multiple files, so we need to deduplicate
  # First, collect all row names to identify duplicates
  all_rownames <- unlist(lapply(activity_mats_aligned, rownames))
  
  # Deduplicate: keep first occurrence of each sample name
  # This handles cases where WT samples appear in multiple condition files
  unique_rownames <- unique(all_rownames)
  dup_samples <- all_rownames[duplicated(all_rownames)]
  
  if (length(dup_samples) > 0L) {
    message("Dropping duplicate sample rows (keeping first occurrence): ",
            paste(unique(dup_samples), collapse = ", "))
  }
  
  # Build merged matrices, keeping only first occurrence of each sample
  activity_rows <- list()
  delta_rows <- list()
  seen_samples <- character(0)
  
  for (i in seq_along(activity_mats_aligned)) {
    mat_act <- activity_mats_aligned[[i]]
    mat_del <- delta_mats_aligned[[i]]
    sample_names <- rownames(mat_act)
    
    # Keep only samples we haven't seen yet
    keep_idx <- !(sample_names %in% seen_samples)
    if (any(keep_idx)) {
      activity_rows[[length(activity_rows) + 1L]] <- mat_act[keep_idx, , drop = FALSE]
      delta_rows[[length(delta_rows) + 1L]] <- mat_del[keep_idx, , drop = FALSE]
      seen_samples <- c(seen_samples, sample_names[keep_idx])
    }
  }
  
  # Combine all unique rows
  if (length(activity_rows) > 0L) {
    activity_mat <- do.call(rbind, activity_rows)
    delta_mat    <- do.call(rbind, delta_rows)
  } else {
    stop("No unique samples found after deduplication.")
  }
  
  # Build sample_info from row names (condition names)
  sample_ids <- rownames(activity_mat)
  infer_condition <- function(s) {
    s_upper <- toupper(s)
    if (grepl("EWSR1", s_upper, ignore.case = FALSE)) return("EWSR1KO")
    if (grepl("FUS",   s_upper, ignore.case = FALSE) && !grepl("FUSION", s_upper)) return("FUSKO")
    if (grepl("TAF15", s_upper, ignore.case = FALSE)) return("TAF15KO")
    if (grepl("WT",    s_upper, ignore.case = FALSE)) return("WT")
    s
  }
  cond_vec <- vapply(sample_ids, infer_condition, character(1))
  
  sample_info <- data.frame(
    sample    = sample_ids,
    condition = cond_vec,
    stringsAsFactors = FALSE
  )
  rownames(sample_info) <- sample_info$sample
  
} else if (has_active_matrices) {
  message("Using per-condition ISMARA active_matrices (EWS/FUS/TAF15) with replicates.")

  mats <- list()
  for (nm in names(per_condition_active_matrices_paths)) {
    p <- per_condition_active_matrices_paths[[nm]]
    if (is.null(p) || !nzchar(p)) next
    mats[[nm]] <- read_active_matrices(p)
  }

  if (!length(mats)) {
    stop("Per-condition active_matrices are configured but none could be read.")
  }

  ## Align matrices by motif name (they may be in different orders)
  motif_sets <- lapply(mats, rownames)
  motif_intersect <- Reduce(intersect, motif_sets)
  
  if (length(motif_intersect) == 0L) {
    stop("No common motifs found across active_matrices files.")
  }
  
  motif_union <- Reduce(union, motif_sets)
  if (length(motif_intersect) < length(motif_union)) {
    missing <- setdiff(motif_union, motif_intersect)
    message("Warning: Some motifs are missing in some files. Using intersection of ",
            length(motif_intersect), " motifs (dropping ", length(missing), " motifs).")
  }
  
  ## Sort motifs consistently and align all matrices
  motif_sorted <- sort(motif_intersect)
  mats_aligned <- lapply(mats, function(m) {
    m[motif_sorted, , drop = FALSE]
  })

  ## Merge on samples, de-duplicating columns that appear in multiple files
  merged_mat <- do.call(cbind, mats_aligned)
  rownames(merged_mat) <- motif_sorted  # Ensure consistent row names
  
  dedup_idx  <- !duplicated(colnames(merged_mat))
  if (!all(dedup_idx)) {
    dup_samples <- unique(colnames(merged_mat)[!dedup_idx])
    message("Dropping duplicated sample columns (keeping first occurrence): ",
            paste(dup_samples, collapse = ", "))
    merged_mat <- merged_mat[, dedup_idx, drop = FALSE]
  }

  activity_mat <- t(merged_mat)    # samples x motifs (like original ACTIVITY_MAT)
  feature_names <- colnames(activity_mat)

  ## Build sample_info with explicit KO labels inferred from sample name
  sample_ids <- rownames(activity_mat)
  infer_condition <- function(s) {
    if (grepl("EWSR1KO", s, ignore.case = FALSE)) return("EWSR1KO")
    if (grepl("FUSKO",   s, ignore.case = FALSE)) return("FUSKO")
    if (grepl("TAF15KO", s, ignore.case = FALSE)) return("TAF15KO")
    if (grepl("WT",      s, ignore.case = FALSE)) return("WT")
    s
  }
  cond_vec <- vapply(sample_ids, infer_condition, character(1))

  sample_info <- data.frame(
    sample    = sample_ids,
    condition = cond_vec,
    stringsAsFactors = FALSE
  )
  rownames(sample_info) <- sample_info$sample

  ## No reliable per-condition delta_table when using replicates; we will
  ## compute differential statistics in step 03 directly from replicates.
  delta_mat <- NULL

} else {
  message("Per-condition files not configured – falling back to averaged_report tables.")

  activity_path <- normalizePath(ISMARA_ACTIVITY_TABLE, mustWork = TRUE)
  delta_path    <- normalizePath(ISMARA_DELTA_TABLE,    mustWork = TRUE)

  message("Reading ISMARA activity table: ", activity_path)
  message("Reading ISMARA delta table   : ", delta_path)

  activity_raw <- read.delim(activity_path, header = TRUE, sep = "\t", check.names = FALSE)
  delta_raw    <- read.delim(delta_path,    header = TRUE, sep = "\t", check.names = FALSE)

  ## First column is sample / condition label, remaining are motifs / TFs
  if (ncol(activity_raw) < 2L) stop("activity_table must have at least 2 columns (sample + features).")
  if (!identical(colnames(activity_raw), colnames(delta_raw))) {
    stop("activity_table and delta_table must have identical column names.")
  }

  sample_col    <- activity_raw[[1]]
  feature_names <- colnames(activity_raw)[-1]

  ## Convert to numeric (handle comma as decimal separator if needed)
  activity_numeric <- activity_raw[, -1, drop = FALSE]
  delta_numeric    <- delta_raw[,    -1, drop = FALSE]
  
  for (j in seq_len(ncol(activity_numeric))) {
    if (is.character(activity_numeric[, j])) {
      activity_numeric[, j] <- as.numeric(gsub(",", ".", activity_numeric[, j]))
    }
    if (is.character(delta_numeric[, j])) {
      delta_numeric[, j] <- as.numeric(gsub(",", ".", delta_numeric[, j]))
    }
  }
  
  activity_mat <- as.matrix(activity_numeric)
  delta_mat    <- as.matrix(delta_numeric)
  rownames(activity_mat) <- as.character(sample_col)
  rownames(delta_mat)    <- as.character(sample_col)
  colnames(activity_mat) <- feature_names
  colnames(delta_mat)    <- feature_names

  ## Build sample_info: infer condition from sample names
  ## Sample names may be like "SHSY5Y_EWSR1KO_1" or just "EWSR1KO"
  condition_names <- as.character(sample_col)
  
  infer_condition <- function(s) {
    s_upper <- toupper(s)
    if (grepl("EWSR1", s_upper, ignore.case = FALSE)) return("EWSR1KO")
    if (grepl("FUS",   s_upper, ignore.case = FALSE) && !grepl("FUSION", s_upper)) return("FUSKO")
    if (grepl("TAF15", s_upper, ignore.case = FALSE)) return("TAF15KO")
    if (grepl("WT",    s_upper, ignore.case = FALSE)) return("WT")
    s
  }
  
  cond_vec <- vapply(condition_names, infer_condition, character(1), USE.NAMES = FALSE)
  
  message("Sample names: ", paste(head(condition_names, 3), collapse = ", "), "...")
  message("Inferred conditions: ", paste(unique(cond_vec), collapse = ", "))
  message("Number of samples per condition: ", 
          paste(paste(names(table(cond_vec)), "=", table(cond_vec)), collapse = ", "))
  
  sample_info <- data.frame(
    sample    = condition_names,
    condition = cond_vec,
    stringsAsFactors = FALSE
  )
  rownames(sample_info) <- sample_info$sample
}

## Color palette – use shared palette (with raw-name aliases) from cfg$colors
COLOR_KO <- if (!is.null(cfg$colors)) {
  cfg$colors
} else {
  conds <- unique(sample_info$condition)
  pal <- scales::hue_pal()(length(conds))
  as.list(stats::setNames(pal, conds))
}

## Normalize condition names to canonical form (FUS, EWS, TAF, WT)
sample_info$condition <- normalize_condition_names(
  sample_info$condition, cfg_shared$conditions
)
rownames(sample_info) <- sample_info$sample

saveRDS(activity_mat, file.path(out_dir_step, "ISMARA_activity_matrix.rds"))
saveRDS(delta_mat,    file.path(out_dir_step, "ISMARA_delta_matrix.rds"))
saveRDS(sample_info,  file.path(out_dir_step, "ISMARA_sample_info.rds"))

assign("ACTIVITY_MAT", activity_mat, envir = .GlobalEnv)
assign("DELTA_MAT",    delta_mat,    envir = .GlobalEnv)
assign("SAMPLE_INFO",  sample_info,  envir = .GlobalEnv)
assign("COLOR_KO",     COLOR_KO,     envir = .GlobalEnv)

message("Saved ISMARA input matrices and sample_info to: ", out_dir_step)

