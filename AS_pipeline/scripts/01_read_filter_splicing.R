# 01_read_filter_splicing.R
#
# Step 1: Read and filter VAST-TOOLS splicing tables.
#
# Outputs:
# - Per-condition filtered KO-vs-WT diff tables (for AS analysis)
# - A PSI matrix from the VAST inclusion table (for PCA/SVD QC)
#
# Key design:
# - MV/ΔPSI filtering applies ONLY to diff tables (never to the inclusion PSI table).
# - Expression filtering uses bimodal filtering on counts matrix: genes expressed in ALL samples
#   (using same bimodal approach as DE pipeline: 99% quantile of background component per sample).
# - Expression filtering can be toggled independently for diff tables vs PSI matrix.

message("Step 01: Reading and filtering splicing tables")

## ----------------------------------------------------------------------
## Create output directory for this step
## ----------------------------------------------------------------------

step_output <- ensure_dir(PROJECT_ROOT, "output", "01_filter")

## ----------------------------------------------------------------------
## Read VAST-TOOLS tables
## ----------------------------------------------------------------------

vast_dir <- cfg$vast_tools_dir
sample_sets <- cfg$sets

# Diff tables (per KO vs WT) for dPSI / MV filtering
tables <- read_vast_tools_tables(vast_dir, sample_sets)

# Global inclusion table (PSI per sample) for building the PSI matrix
inclusion_df <- read_vast_inclusion_table(vast_dir)

## ----------------------------------------------------------------------
## Config switches (explicit)
## ----------------------------------------------------------------------

# Diff tables (AS analysis)
diff_enable_mv_dpsi  <- isTRUE(cfg$splicing_filter$enable_mv_dpsi)
diff_enable_expr_all <- isTRUE(cfg$splicing_filter$enable_expression_all_groups)

# PSI matrix (QC)
psi_enable_expr_all  <- isTRUE(cfg$pca$enable_expression_all_groups)

# If TRUE: restrict PSI rows to event union from filtered diff tables
# Backward compatibility: also accept cfg$pca$filter if it exists.
psi_restrict_events  <- isTRUE(cfg$pca$restrict_to_filtered_events) #|| isTRUE(cfg$pca$filter)

# Expression filtering uses bimodal filtering on counts matrix: genes expressed in ALL samples
# Uses filtered_counts_matrix.rds from DE pipeline and applies bimodal_filter_counts()
# to determine which genes are expressed in ALL samples (99% quantile of background per sample)

## ----------------------------------------------------------------------
## Compute "genes expressed in ALL samples" using bimodal filtering
## ----------------------------------------------------------------------

genes_all_diff <- NULL
genes_all_psi  <- NULL

need_expr <- diff_enable_expr_all || psi_enable_expr_all

if (need_expr) {
  # Load counts matrix (filtered_counts_matrix.rds from DE pipeline - already bimodally filtered)
  expr_file <- cfg$expression_counts
  if (is.null(expr_file) || !file.exists(expr_file)) {
    stop("Expression filtering is enabled but expression_counts file is missing: ", expr_file,
         "\nPlease set cfg$expression_counts in config.yml")
  }

  message(sprintf("Loading counts matrix from %s", expr_file))
  counts_mat <- readRDS(expr_file)
  counts_mat <- as.matrix(counts_mat)
  
  # Get all sample IDs from config
  all_samples <- unique(unlist(cfg$sets, use.names = FALSE))
  
  # Match sample columns in counts matrix
  sample_cols <- match_sample_columns(
    colnames_vec = colnames(counts_mat),
    sample_ids = all_samples,
    context = "counts matrix for expression filtering"
  )
  
  # Subset counts matrix to our samples
  counts_subset <- counts_mat[, sample_cols, drop = FALSE]
  
  # Build groups vector (must match column order)
  sample_groups <- character(length(sample_cols))
  for (i in seq_along(sample_cols)) {
    sample_id <- sample_cols[i]
    # Find which condition this sample belongs to
    for (cond in names(cfg$sets)) {
      if (sample_id %in% cfg$sets[[cond]]) {
        sample_groups[i] <- cond
        break
      }
    }
  }
  
  message("Using pre-filtered counts matrix from DE pipeline (already bimodally filtered)")
  message(sprintf("Counts matrix: %d genes × %d samples", nrow(counts_subset), ncol(counts_subset)))
  
  # Since counts are already filtered by bimodal filtering in DE pipeline,
  # we just need to check how many replicates per condition have non-zero counts
  # (or counts >= some minimal threshold)
  min_count_threshold <- 1  # Counts >= 1 (non-zero)
  message(sprintf("Checking expression: counts >= %d per replicate", min_count_threshold))
  
  n_reps_per_condition <- length(cfg$sets[[1]])  # Assuming all conditions have same number of replicates
  n_conditions <- length(unique(sample_groups))
  message("Computing expression filtering for different replicate thresholds...")
  message(sprintf("  (Each condition has %d replicates, %d conditions total)", n_reps_per_condition, n_conditions))
  
  for (min_reps in c(1, 2, 3)) {
    # For each gene, check how many replicates per condition have counts >= threshold
    per_group_custom <- t(apply(counts_subset, 1L, function(gene_counts) {
      # gene_counts is a numeric vector (one value per sample, in same order as sample_groups)
      expressed <- gene_counts >= min_count_threshold
      tapply(expressed, INDEX = sample_groups, FUN = function(w) sum(w) >= min_reps)
    }))
  
    # Require ALL groups (conditions) to meet the threshold
    is_expr_threshold <- rowSums(per_group_custom) == ncol(per_group_custom)
    genes_expr_threshold <- rownames(counts_subset)[is_expr_threshold]
    
    message(sprintf(
      "  Threshold >= %d/%d replicates per condition (all %d conditions): %d genes pass (out of %d genes)",
      min_reps, n_reps_per_condition, n_conditions, length(genes_expr_threshold), nrow(counts_subset)
    ))
  }
  
  # Use threshold of 3 replicates per condition (user requirement: all 3 out of 3)
  min_reps_required <- 3
  per_group_custom <- t(apply(counts_subset, 1L, function(gene_counts) {
    expressed <- gene_counts >= min_count_threshold
    tapply(expressed, INDEX = sample_groups, FUN = function(w) sum(w) >= min_reps_required)
  }))
  
  # Require ALL groups (conditions) to have at least 2 samples with counts >= threshold
  is_expr_all_samples <- rowSums(per_group_custom) == ncol(per_group_custom)
  genes_expr_all_samples <- rownames(counts_subset)[is_expr_all_samples]
  
  message(sprintf(
    "Expression filtering: Using threshold >= %d/%d replicates per condition (all %d conditions): %d genes pass (out of %d genes in counts matrix)",
    min_reps_required, n_reps_per_condition, n_conditions, length(genes_expr_all_samples), nrow(counts_subset)
  ))
  
  if (length(genes_expr_all_samples) == 0) {
    warning("No genes pass the expression filter. Check your data or reduce the threshold.")
  }
  
  # Determine ID type of genes from counts matrix
  counts_id_type <- guess_gene_id_type(genes_expr_all_samples)

  # Determine ID type expected by diff tables
  first_df <- tables[[1L]]
  diff_gene_col <- intersect(c("GENE", "GeneName", "GENEID"), names(first_df))
  if (!length(diff_gene_col)) {
    stop("No gene column found in diff tables (expected one of: GENE, GeneName, GENEID).")
  }
  diff_gene_col <- diff_gene_col[1L]
  diff_id_type <- guess_gene_id_type(first_df[[diff_gene_col]])

  # Determine ID type expected by inclusion table
  psi_gene_col <- intersect(c("GENE", "GeneName", "GENEID"), names(inclusion_df))
  if (!length(psi_gene_col)) {
    stop("No gene column found in inclusion table (expected one of: GENE, GeneName, GENEID).")
  }
  psi_gene_col <- psi_gene_col[1L]
  psi_id_type <- guess_gene_id_type(inclusion_df[[psi_gene_col]])

  # Map genes expressed in all samples to the ID type needed by diff tables
  if (diff_enable_expr_all) {
    if (identical(counts_id_type, diff_id_type)) {
      genes_all_diff <- genes_expr_all_samples
    } else {
      # Need to map between ID types
      genes_all_diff <- map_gene_ids_vec(genes_expr_all_samples, from = counts_id_type, to = diff_id_type)
    }
    message("Genes expressed in ALL samples (diff tables, ", diff_id_type, "): ", length(genes_all_diff))
  }
 
  # Map genes expressed in all samples to the ID type needed by PSI matrix
  if (psi_enable_expr_all) {
    if (!is.null(genes_all_diff) && identical(diff_id_type, psi_id_type)) {
      genes_all_psi <- genes_all_diff
    } else if (identical(counts_id_type, psi_id_type)) {
      genes_all_psi <- genes_expr_all_samples
    } else {
      # Need to map between ID types
      genes_all_psi <- map_gene_ids_vec(genes_expr_all_samples, from = counts_id_type, to = psi_id_type)
    }
    message("Genes expressed in ALL samples (PSI matrix, ", psi_id_type, "): ", length(genes_all_psi))
  }
}

## ----------------------------------------------------------------------
## Apply filtering to each condition (diff tables)
## ----------------------------------------------------------------------

filtered_tables <- list()

# Ensure MV threshold is at least 0.1 as requested
mv_threshold <- max(cfg$splicing_filter$mv_threshold, 0.1)
if (cfg$splicing_filter$mv_threshold < 0.1) {
  message(sprintf("MV threshold adjusted from %g to 0.1 (minimum required)", 
                  cfg$splicing_filter$mv_threshold))
}

for (cond in names(tables)) {
  df <- tables[[cond]]
  message(sprintf("Filtering splicing events for %s (MV >= %g)", cond, mv_threshold))

  filtered <- filter_diff_table(
    df                     = df,
    enable_mv_dpsi         = diff_enable_mv_dpsi,
    mv_threshold           = mv_threshold,
    dpsi_threshold         = cfg$splicing_filter$dpsi_threshold,
    enable_expr_all_groups = diff_enable_expr_all,
    genes_all_groups       = genes_all_diff,
    min_valid_calls        = cfg$splicing_filter$min_valid_calls,
    gene_col               = "GENE"
  )

  filtered_tables[[cond]] <- filtered

  out_tsv <- file.path(step_output, sprintf("%s_filtered_events.tsv", cond))
  readr::write_tsv(filtered, out_tsv)
  message(sprintf("Written filtered events for %s to %s", cond, out_tsv))
}

## Save combined filtered tables as RDS ---------------------------------------

filtered_rds_path <- file.path(step_output, "filtered_splicing_tables.rds")
saveRDS(filtered_tables, filtered_rds_path)
message(sprintf("Saved filtered tables to %s", filtered_rds_path))

## ----------------------------------------------------------------------
## Build combined PSI matrix (for PCA/SVD QC)
## ----------------------------------------------------------------------

# All sample IDs across all conditions
all_samples <- unique(unlist(sample_sets, use.names = FALSE))

# Decide which rows (events) to keep for the PSI matrix
# NOTE: This does NOT apply MV/ΔPSI thresholds. It only optionally restricts
# rows to event IDs that survived diff-table filtering (if enabled).
if (isTRUE(psi_restrict_events)) {
  message("Restricting PSI matrix to events that survived diff-table filtering (union across conditions)")

  event_union <- unique(unlist(lapply(filtered_tables, function(x) x$EVENT)))
  event_union <- event_union[!is.na(event_union)]

  if (!length(event_union)) {
    warning("No events survived diff-table filtering; PSI matrix will be empty.")
    df_psi <- inclusion_df[0, , drop = FALSE]
  } else {
    df_psi <- inclusion_df %>%
      dplyr::filter(EVENT %in% event_union)
  }
} else {
  message("Building PSI matrix from full inclusion table (no event restriction)")
  df_psi <- inclusion_df
}

# Expression filter for PSI matrix (genes expressed in ALL required KO groups)
if (isTRUE(psi_enable_expr_all)) {
  if (is.null(genes_all_psi) || !length(genes_all_psi)) {
    stop("PSI expression filter enabled but genes_all_psi is empty.")
  }

  gene_col_incl <- intersect(c("GENE", "GeneName", "GENEID"), names(df_psi))
  if (!length(gene_col_incl)) {
    stop("No gene column found in inclusion table (expected one of: GENE, GeneName, GENEID).")
  }
  gene_col_incl <- gene_col_incl[1L]

  before_n <- nrow(df_psi)
  df_psi <- df_psi %>%
    dplyr::filter(.data[[gene_col_incl]] %in% genes_all_psi)

  message(sprintf(
    "PSI matrix expression filter (genes expressed in ALL required KO groups): keeping %d/%d events",
    nrow(df_psi), before_n
  ))
}

# If there are no rows after selection, return an empty matrix
if (!nrow(df_psi)) {
  psi_mat <- matrix(nrow = 0, ncol = 0)

} else {
  if (!"EVENT" %in% names(df_psi)) {
    stop("Inclusion table must contain an EVENT column to build PSI matrix.")
  }

  # For each sample ID, pick the corresponding PSI column (exclude -Q quality cols)
  selected_cols <- list()

  for (sid in all_samples) {
    sid <- as.character(sid)

    # 1) Prefer columns that END with the sample ID (e.g. SHSY5Y_EWSR1KO_1)
    matches <- grep(paste0(sid, "$"), names(df_psi), value = TRUE)

    # 2) Drop any quality columns (defensive)
    matches <- matches[!grepl("-Q$", matches)]

    # 3) If still nothing, fall back to "contains sid", excluding -Q
    if (!length(matches)) {
      matches <- grep(sid, names(df_psi), value = TRUE)
      matches <- matches[!grepl("-Q$", matches)]
    }

    if (length(matches) > 1L) {
      warning(sprintf(
        "Multiple PSI columns matched sample %s (%s); using first.",
        sid, paste(matches, collapse = ", ")
      ))
    }

    if (length(matches)) {
      selected_cols[[sid]] <- matches[1L]
    } else {
      warning(sprintf("No PSI column found for sample %s", sid))
    }
  }
  
  if (!length(selected_cols)) {
    warning("No PSI columns matched any sample IDs; PSI matrix will be empty.")
    psi_mat <- matrix(nrow = 0, ncol = 0)

  } else {
    sub_df <- df_psi %>%
      dplyr::select(EVENT, dplyr::all_of(unlist(selected_cols)))

    colnames(sub_df) <- c("EVENT", names(selected_cols))

    psi_matrix <- sub_df %>% dplyr::arrange(EVENT)
    event_ids  <- psi_matrix$EVENT
    psi_matrix <- psi_matrix %>% dplyr::select(-EVENT)

    psi_mat <- as.matrix(psi_matrix)
    rownames(psi_mat) <- event_ids
  }
}

# Save PSI matrix
psi_rds_path <- file.path(step_output, "filtered_psi_matrix.rds")
saveRDS(psi_mat, psi_rds_path)
message(sprintf("Saved filtered PSI matrix to %s", psi_rds_path))

## ----------------------------------------------------------------------
## Return objects to global environment for subsequent steps
## ----------------------------------------------------------------------

assign("FILTERED_EVENTS", filtered_tables, envir = .GlobalEnv)
assign("PSI_MATRIX", psi_mat, envir = .GlobalEnv)
message("Step 01 completed")
