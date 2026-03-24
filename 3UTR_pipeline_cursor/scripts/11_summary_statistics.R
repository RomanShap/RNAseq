# 11_summary_statistics.R
#
# Step 11: Generate summary statistics table for 3'UTR shifts
# This creates a summary table similar to DE and AS pipelines for inclusion in HTML reports

message("Step 11: Generating 3'UTR summary statistics")

# Get current metric
current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  if (!is.null(cfg$shift$usage_metric)) cfg$shift$usage_metric else "RUD"
}

# Get conditions
cond_order <- cfg$conditions$order
if (is.null(cond_order) || !length(cond_order)) {
  cond_order <- names(cfg$conditions$sets)
}
ref_cond <- cfg$shift$reference_condition
ko_conditions <- setdiff(cond_order, ref_cond)

# Output directory
summary_dir <- ensure_dir(PROJECT_ROOT, "output", "11_summary_statistics", current_metric)

# Input directory (membership files from step 04)
overlap_dir <- file.path(PROJECT_ROOT, "output", "04_overlap", current_metric)

# Process each dataset
summary_stats_list <- list()

# Get all dataset directories
if (dir.exists(overlap_dir)) {
  dataset_dirs <- list.dirs(overlap_dir, recursive = FALSE, full.names = FALSE)
  
  for (dataset_name in dataset_dirs) {
    ds_dir <- file.path(overlap_dir, dataset_name)
    
    # Read membership files for each shift type
    summary_rows <- list()
    
    for (dirn in c("Proximal_shift", "Distal_shift", "Mixed_shift")) {
      membership_file <- file.path(ds_dir, paste0("membership_", dirn, ".csv"))
      
      if (file.exists(membership_file)) {
        membership <- readr::read_csv(membership_file, show_col_types = FALSE)
        
        # Count genes per condition (where value is 1)
        for (cond in ko_conditions) {
          if (cond %in% names(membership)) {
            n_genes <- sum(membership[[cond]] == 1, na.rm = TRUE)
            summary_rows[[length(summary_rows) + 1]] <- data.frame(
              dataset = dataset_name,
              condition = cond,
              shift_type = dirn,
              n_genes = n_genes,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    
    if (length(summary_rows) > 0) {
      summary_stats_list[[dataset_name]] <- do.call(rbind, summary_rows)
    }
  }
}

# Combine all datasets
if (length(summary_stats_list) > 0) {
  summary_stats_all <- do.call(rbind, summary_stats_list)
  
  # Reshape to wide format: condition x shift_type
  summary_wide <- summary_stats_all %>%
    tidyr::pivot_wider(
      id_cols = c(dataset, condition),
      names_from = shift_type,
      values_from = n_genes,
      values_fill = 0
    ) %>%
    dplyr::arrange(dataset, condition)
  
  # Calculate total unique genes per condition
  # Mixed_shift = genes with any shift (union of Proximal and Distal), so Total_Genes = Mixed_shift
  summary_wide <- summary_wide %>%
    dplyr::mutate(
      Total_Genes = Mixed_shift
    )
  
  # Ensure all shift type columns exist (fill with 0 if missing)
  if (!"Proximal_shift" %in% names(summary_wide)) {
    summary_wide$Proximal_shift <- 0
  }
  if (!"Distal_shift" %in% names(summary_wide)) {
    summary_wide$Distal_shift <- 0
  }
  if (!"Mixed_shift" %in% names(summary_wide)) {
    summary_wide$Mixed_shift <- 0
  }
  
  # Reorder columns
  summary_wide <- summary_wide %>%
    dplyr::select(dataset, condition, Total_Genes, Proximal_shift, Distal_shift, Mixed_shift) %>%
    dplyr::arrange(dataset, condition)
  
  # Save summary table
  summary_tsv <- file.path(summary_dir, paste0("summary_statistics_", current_metric, ".tsv"))
  readr::write_tsv(summary_wide, summary_tsv)
  
  message("Summary statistics saved to: ", summary_tsv)
  
  assign("SUMMARY_STATISTICS", summary_wide, envir = .GlobalEnv)
} else {
  warning("No summary statistics generated - membership files may not exist")
}

message("Step 11 completed")
