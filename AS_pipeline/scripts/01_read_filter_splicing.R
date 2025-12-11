# 01_read_filter_splicing.R
#
# Step 1: Read and filter VAST‑TOOLS splicing tables.
#
# This script reads splicing tables for each condition defined in the
# configuration, applies MV and ΔPSI filtering, optionally restricts to
# events in reliably expressed genes and retains events with sufficient
# replicate calls.  It then writes the filtered tables and a combined PSI
# matrix to the output directory `01_filter/` under the project root.

message("Step 01: Reading and filtering splicing tables")

## Create output directory for this step --------------------------------------
step_output <- file.path(PROJECT_ROOT, "output", "01_filter")
if (!dir.exists(step_output)) dir.create(step_output, recursive = TRUE)

## Read VAST‑TOOLS tables ------------------------------------------------------
vast_dir <- cfg$vast_tools_dir
sample_sets <- cfg$sets

# Diff tables (per KO vs WT) for dPSI / MV filtering
tables <- read_vast_tools_tables(vast_dir, sample_sets)

# Global inclusion table (PSI per sample) for building the PSI matrix
inclusion_df <- read_vast_inclusion_table(vast_dir)

## Load expressed gene list based on bimodal distribuition from DE pipeline ----------------------------------------
expressed_genes <- NULL
if (isTRUE(cfg$splicing_filter$expressed_only)) {
  expr_file <- cfg$expression_counts
  if (!is.null(expr_file) && file.exists(expr_file)) {
    message(sprintf("Loading expressed genes from %s", expr_file))
    expr_obj <- readRDS(expr_file)

    if (is.matrix(expr_obj) || is.data.frame(expr_obj)) {
      expressed_genes <- rownames(expr_obj)
    } else if (is.list(expr_obj) && !is.null(names(expr_obj))) {
      expressed_genes <- names(expr_obj)
    } else {
      stop("expression_counts file must be a matrix/data.frame with row names or a named object")
    }

    ## If these look like Ensembl IDs, convert to gene symbols
    if (!is.null(expressed_genes) && length(expressed_genes)) {
      if (all(grepl("^ENSG", expressed_genes))) {
        message("Detected Ensembl gene IDs in expression_counts; mapping to SYMBOL via org.Hs.eg.db")

        ens_to_symbol <- AnnotationDbi::mapIds(
          org.Hs.eg.db,
          keys     = expressed_genes,
          keytype  = "ENSEMBL",
          column   = "SYMBOL",
          multiVals = "first"
        )

        expressed_genes <- unique(stats::na.omit(unname(ens_to_symbol)))
        message("Number of expressed gene symbols: ", length(expressed_genes))
      }
    }
  } else {
    warning("expressed_only is TRUE but expression_counts file is missing; skipping expression filter")
  }
}

## Apply filtering to each condition ------------------------------------------
filtered_tables <- list()
for (cond in names(tables)) {
  df <- tables[[cond]]
  message(sprintf("Filtering splicing events for %s", cond))
  filtered <- filter_splicing_events(
    df,
    mv_threshold = cfg$splicing_filter$mv_threshold,
    dpsi_threshold = cfg$splicing_filter$dpsi_threshold,
    expressed_only = isTRUE(cfg$splicing_filter$expressed_only),
    expressed_genes = expressed_genes,
    min_valid_calls = cfg$splicing_filter$min_valid_calls
  )
  filtered_tables[[cond]] <- filtered
  # Save individual condition table as TSV
  out_tsv <- file.path(step_output, sprintf("%s_filtered_events.tsv", cond))
  readr::write_tsv(filtered, out_tsv)
  message(sprintf("Written filtered events for %s to %s", cond, out_tsv))
}

## Save combined filtered tables as RDS ---------------------------------------
filtered_rds_path <- file.path(step_output, "filtered_splicing_tables.rds")
saveRDS(filtered_tables, filtered_rds_path)
message(sprintf("Saved filtered tables to %s", filtered_rds_path))

## Build combined PSI matrix ---------------------------------------------------
# We build a PSI matrix using the global inclusion table. Rows are events,
# columns are all samples listed in cfg$sets.
# If cfg$pca$filter is TRUE, we restrict rows to events that passed filtering
# in at least one condition (event_union).
# If cfg$pca$filter is FALSE, we keep all events from the inclusion table.

# All sample IDs across all conditions
all_samples <- unique(unlist(sample_sets, use.names = FALSE))

print(head(all_samples))

# Decide which rows (events) to keep for the PCA/SVD PSI matrix
if (isTRUE(cfg$pca$filter)) {
  message("Filtering PSI matrix to events that passed splicing filters in at least one condition")

  event_union <- unique(unlist(lapply(filtered_tables, function(x) x$EVENT)))
  event_union <- event_union[!is.na(event_union)]

  if (!length(event_union)) {
    warning("No events passed filtering in any condition; PSI matrix will be empty.")
    df_psi <- inclusion_df[0, , drop = FALSE]
  } else {
    df_psi <- inclusion_df %>%
      dplyr::filter(EVENT %in% event_union)
  }
} else {
  message("Building PSI matrix from full inclusion table (no event filtering for PCA)")
  df_psi <- inclusion_df
}

# If there are no rows after the above selection, return an empty matrix
if (!nrow(df_psi)) {
  psi_mat <- matrix(nrow = 0, ncol = 0)
} else {
  # For each sample ID, pick the corresponding PSI column (exclude -Q quality cols)
selected_cols <- list()
for (sid in all_samples) {

  # 1) Prefer columns that END with the sample ID (e.g. SHSY5Y_EWSR1KO_1)
  matches <- grep(paste0(sid, "$"), names(df_psi), value = TRUE)

  # 2) Drop any quality columns just in case (defensive)
  matches <- matches[!grepl("-Q$", matches)]

  # 3) Optional: if still nothing, fall back to "contains sid", excluding -Q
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
    psi_mat    <- as.matrix(psi_matrix)
    rownames(psi_mat) <- event_ids
  }
}

# Save PSI matrix
psi_rds_path <- file.path(step_output, "filtered_psi_matrix.rds")
saveRDS(psi_mat, psi_rds_path)
message(sprintf("Saved filtered PSI matrix to %s", psi_rds_path))

## Return objects to global environment for subsequent steps --------------------
assign("FILTERED_EVENTS", filtered_tables, envir = .GlobalEnv)
assign("PSI_MATRIX", psi_mat, envir = .GlobalEnv)
message("Step 01 completed")

# stop("test stop after 01")