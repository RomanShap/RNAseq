# 01_read_filter_3utr.R
#
# Step 1: Read 3'UTR tables, add gene symbols, and filter to reliably expressed genes.

## ----------------------------------------------------------------------
## Zero filtering function (defined before use)
## ----------------------------------------------------------------------

apply_zero_filter <- function(df, cfg, sample_ids, dataset_name) {
  zero_cfg <- cfg$zero_filter
  method <- if (!is.null(zero_cfg$method)) zero_cfg$method else "bimodal"
  max_sd <- if (!is.null(zero_cfg$max_sd)) zero_cfg$max_sd else 5
  apply_to <- if (!is.null(zero_cfg$apply_to)) zero_cfg$apply_to else "both"
  plot_enabled <- isTRUE(zero_cfg$plot)
  
  if (method == "simple") {
    # Simple filter: remove pairs with any zero counts
    keep_rows <- rep(TRUE, nrow(df))
    for (samp in sample_ids) {
      prox_col <- paste0(samp, "_prox")
      dist_col <- paste0(samp, "_dist")
      if (prox_col %in% colnames(df) && dist_col %in% colnames(df)) {
        if (apply_to == "proximal") {
          keep_rows <- keep_rows & (df[[prox_col]] > 0)
        } else if (apply_to == "distal") {
          keep_rows <- keep_rows & (df[[dist_col]] > 0)
        } else {  # both
          keep_rows <- keep_rows & (df[[prox_col]] > 0 & df[[dist_col]] > 0)
        }
      }
    }
    return(df[keep_rows, , drop = FALSE])
  }
  
  # Bimodal filter: fit on non-zero data per sample
  if (!requireNamespace("mclust", quietly = TRUE)) {
    stop("mclust package is required for bimodal filtering. Please install it.")
  }
  
  # Collect all proximal and distal counts
  prox_cols <- paste0(sample_ids, "_prox")
  dist_cols <- paste0(sample_ids, "_dist")
  prox_cols <- intersect(prox_cols, colnames(df))
  dist_cols <- intersect(dist_cols, colnames(df))
  
  if (length(prox_cols) == 0 && length(dist_cols) == 0) {
    warning("No proximal/distal columns found for zero filtering")
    return(df)
  }
  
  # Create count matrices for filtering
  keep_mask <- rep(TRUE, nrow(df))
  
  if (length(prox_cols) > 0 && (apply_to == "proximal" || apply_to == "both")) {
    prox_mat <- as.matrix(df[, prox_cols, drop = FALSE])
    rownames(prox_mat) <- df$gene_symbol
    colnames(prox_mat) <- sub("_prox$", "", prox_cols)
    
    groups <- colnames(prox_mat)
    prox_log <- log2(1 + prox_mat)
    
    # Fit bimodal on non-zero data per sample
    adjusted_thresholds <- numeric(ncol(prox_mat))
    
    for (ix in seq_len(ncol(prox_mat))) {
      sample_name <- colnames(prox_mat)[ix]
      sample_counts <- prox_mat[, ix]
      sample_counts_log <- prox_log[, ix]
      
      # Exclude zeros for fitting
      non_zero_idx <- sample_counts > 0
      non_zero_counts_log <- sample_counts_log[non_zero_idx]
      
      if (sum(non_zero_idx) < 10) {
        # Too few non-zero values, use 1st percentile
        adjusted_thresholds[ix] <- quantile(sample_counts_log, 0.01, na.rm = TRUE)
        next
      }
      
      # Fit bimodal on non-zero data
      tryCatch({
        fit <- mclust::densityMclust(data = non_zero_counts_log, G = 2, plot = FALSE)
        
        # Find lower-mean component (background)
        lower_idx <- which.min(fit$parameters$mean)
        bg_mean <- fit$parameters$mean[lower_idx]
        bg_sd <- sqrt(fit$parameters$variance$sigmasq[lower_idx])
        
        # Clamp extremely large SDs
        if (bg_sd > max_sd) {
          bg_sd <- max_sd
        }
        
        # Calculate threshold
        threshold_calc <- qnorm(0.99, mean = bg_mean, sd = bg_sd)
        
        # Sanity check: threshold should be reasonable
        data_1st <- quantile(non_zero_counts_log, 0.01, na.rm = TRUE)
        data_5th <- quantile(non_zero_counts_log, 0.05, na.rm = TRUE)
        data_10th <- quantile(non_zero_counts_log, 0.10, na.rm = TRUE)
        data_median <- median(non_zero_counts_log, na.rm = TRUE)
        
        if (threshold_calc > data_10th) {
          # Threshold is too high, use 1st percentile
          adjusted_thresholds[ix] <- data_1st
        } else if (threshold_calc > data_5th) {
          # Threshold is a bit high but might be okay
          adjusted_thresholds[ix] <- threshold_calc
        } else {
          # Threshold looks reasonable
          adjusted_thresholds[ix] <- threshold_calc
        }
      }, error = function(e) {
        # Fallback: use 1st percentile
        adjusted_thresholds[ix] <<- quantile(sample_counts_log, 0.01, na.rm = TRUE)
        warning("Bimodal fitting failed for ", sample_name, ": ", e$message)
      })
    }
    
    # Generate plots with adjusted thresholds (if enabled)
    if (plot_enabled) {
      plot_dir <- ensure_dir(PROJECT_ROOT, "output", "01_filtered_tables", "bimodal_plots", dataset_name)
      for (ix in seq_len(ncol(prox_log))) {
        sample_name <- colnames(prox_mat)[ix]
        this_log <- prox_log[, ix]
        thr <- adjusted_thresholds[ix]
        
        file_out <- file.path(plot_dir, paste0("bimodal_", sample_name, "_proximal.png"))
        png(file_out, width = 1200, height = 900, res = 150)
        
        hist(
          this_log,
          breaks = 100,
          main = paste0("Bimodal fit: ", sample_name, " (proximal)"),
          xlab = "log2(1 + counts)",
          ylab = "Frequency"
        )
        abline(v = thr, lwd = 2, lty = 2, col = "red")
        legend(
          "topright",
          legend = sprintf("Threshold = %.2f", thr),
          bty = "n"
        )
        
        dev.off()
      }
    }
    
    # Apply filtering: keep pairs that pass threshold in at least one sample
    prox_expr_samples <- sapply(seq_len(ncol(prox_log)), function(ix) {
      prox_log[, ix] > adjusted_thresholds[ix]
    })
    prox_expr_samples <- as.matrix(prox_expr_samples)
    colnames(prox_expr_samples) <- colnames(prox_mat)
    rownames(prox_expr_samples) <- rownames(prox_mat)
    
    # Per-group expression: must be TRUE in all samples of the group
    prox_expr_groups <- t(apply(prox_expr_samples, 1L, function(z) {
      tapply(z, INDEX = groups, FUN = function(w) sum(w) == length(w))
    }))
    
    # Global mask: expressed in at least one group
    prox_expr_global <- rowSums(prox_expr_groups) >= 1
    
    # For 3'UTR: keep pairs that pass threshold in at least one sample
    keep_mask <- keep_mask & prox_expr_global
  }
  
  if (length(dist_cols) > 0 && (apply_to == "distal" || apply_to == "both")) {
    dist_mat <- as.matrix(df[, dist_cols, drop = FALSE])
    rownames(dist_mat) <- df$gene_symbol
    colnames(dist_mat) <- sub("_dist$", "", dist_cols)
    
    groups <- colnames(dist_mat)
    dist_log <- log2(1 + dist_mat)
    
    # Fit bimodal on non-zero data per sample
    adjusted_thresholds <- numeric(ncol(dist_mat))
    
    for (ix in seq_len(ncol(dist_mat))) {
      sample_name <- colnames(dist_mat)[ix]
      sample_counts <- dist_mat[, ix]
      sample_counts_log <- dist_log[, ix]
      
      # Exclude zeros for fitting
      non_zero_idx <- sample_counts > 0
      non_zero_counts_log <- sample_counts_log[non_zero_idx]
      
      if (sum(non_zero_idx) < 10) {
        # Too few non-zero values, use 1st percentile
        adjusted_thresholds[ix] <- quantile(sample_counts_log, 0.01, na.rm = TRUE)
        next
      }
      
      # Fit bimodal on non-zero data
      tryCatch({
        fit <- mclust::densityMclust(data = non_zero_counts_log, G = 2, plot = FALSE)
        
        # Find lower-mean component (background)
        lower_idx <- which.min(fit$parameters$mean)
        bg_mean <- fit$parameters$mean[lower_idx]
        bg_sd <- sqrt(fit$parameters$variance$sigmasq[lower_idx])
        
        # Clamp extremely large SDs
        if (bg_sd > max_sd) {
          bg_sd <- max_sd
        }
        
        # Calculate threshold
        threshold_calc <- qnorm(0.99, mean = bg_mean, sd = bg_sd)
        
        # Sanity check: threshold should be reasonable
        data_1st <- quantile(non_zero_counts_log, 0.01, na.rm = TRUE)
        data_5th <- quantile(non_zero_counts_log, 0.05, na.rm = TRUE)
        data_10th <- quantile(non_zero_counts_log, 0.10, na.rm = TRUE)
        data_median <- median(non_zero_counts_log, na.rm = TRUE)
        
        if (threshold_calc > data_10th) {
          # Threshold is too high, use 1st percentile
          adjusted_thresholds[ix] <- data_1st
        } else if (threshold_calc > data_5th) {
          # Threshold is a bit high but might be okay
          adjusted_thresholds[ix] <- threshold_calc
        } else {
          # Threshold looks reasonable
          adjusted_thresholds[ix] <- threshold_calc
        }
      }, error = function(e) {
        # Fallback: use 1st percentile
        adjusted_thresholds[ix] <<- quantile(sample_counts_log, 0.01, na.rm = TRUE)
        warning("Bimodal fitting failed for ", sample_name, ": ", e$message)
      })
    }
    
    # Generate plots with adjusted thresholds (if enabled)
    if (plot_enabled) {
      plot_dir <- ensure_dir(PROJECT_ROOT, "output", "01_filtered_tables", "bimodal_plots", dataset_name)
      for (ix in seq_len(ncol(dist_log))) {
        sample_name <- colnames(dist_mat)[ix]
        this_log <- dist_log[, ix]
        thr <- adjusted_thresholds[ix]
        
        file_out <- file.path(plot_dir, paste0("bimodal_", sample_name, "_distal.png"))
        png(file_out, width = 1200, height = 900, res = 150)
        
        hist(
          this_log,
          breaks = 100,
          main = paste0("Bimodal fit: ", sample_name, " (distal)"),
          xlab = "log2(1 + counts)",
          ylab = "Frequency"
        )
        abline(v = thr, lwd = 2, lty = 2, col = "red")
        legend(
          "topright",
          legend = sprintf("Threshold = %.2f", thr),
          bty = "n"
        )
        
        dev.off()
      }
    }
    
    # Apply filtering: keep pairs that pass threshold in at least one sample
    dist_expr_samples <- sapply(seq_len(ncol(dist_log)), function(ix) {
      dist_log[, ix] > adjusted_thresholds[ix]
    })
    dist_expr_samples <- as.matrix(dist_expr_samples)
    colnames(dist_expr_samples) <- colnames(dist_mat)
    rownames(dist_expr_samples) <- rownames(dist_mat)
    
    # Per-group expression: must be TRUE in all samples of the group
    dist_expr_groups <- t(apply(dist_expr_samples, 1L, function(z) {
      tapply(z, INDEX = groups, FUN = function(w) sum(w) == length(w))
    }))
    
    # Global mask: expressed in at least one group
    dist_expr_global <- rowSums(dist_expr_groups) >= 1
    
    # Combine with proximal filter
    if (apply_to == "both") {
      # Keep if both proximal AND distal pass (in at least one sample each)
      keep_mask <- keep_mask & dist_expr_global
    } else {
      # Keep if distal passes
      keep_mask <- keep_mask & dist_expr_global
    }
  }
  
  # IMPORTANT: Explicitly remove pairs with zeros in ANY sample
  # This is critical because even if thresholds are low, zeros create extreme RUD values
  for (samp in sample_ids) {
    prox_col <- paste0(samp, "_prox")
    dist_col <- paste0(samp, "_dist")
    if (prox_col %in% colnames(df) && dist_col %in% colnames(df)) {
      if (apply_to == "proximal") {
        keep_mask <- keep_mask & (df[[prox_col]] > 0)
      } else if (apply_to == "distal") {
        keep_mask <- keep_mask & (df[[dist_col]] > 0)
      } else {  # both
        keep_mask <- keep_mask & (df[[prox_col]] > 0 & df[[dist_col]] > 0)
      }
    }
  }
  
  df[keep_mask, , drop = FALSE]
}

message("Step 01: Reading 3'UTR tables and filtering by expression")

if (is.null(cfg$input_dirs) || !length(cfg$input_dirs)) {
  stop("cfg$input_dirs must define the 3'UTR datasets.")
}

pairs_file_name <- cfg$input_files$pairs_table
if (is.null(pairs_file_name) || !nzchar(pairs_file_name)) {
  pairs_file_name <- "table_of_pairs.csv"
}

expr_genes <- load_expression_genes(cfg$expression_counts_rds, id_type_out = "SYMBOL")
if (is.null(expr_genes) || !length(expr_genes)) {
  message("Expression filter: no genes loaded; proceeding without filtering.")
}

out_dir <- ensure_dir(PROJECT_ROOT, "output", "01_filtered_tables")

pairs_tables <- list()
metric_matrices <- list()

sample_info <- build_sample_info(cfg)
sample_ids <- sample_info$sample

for (dataset_name in names(cfg$input_dirs)) {
  dataset_dir <- cfg$input_dirs[[dataset_name]]
  pairs_path <- file.path(dataset_dir, pairs_file_name)

  message("Reading: ", pairs_path)
  df <- read_pairs_table(pairs_path)
  df <- add_gene_symbol_column(df)
  if (!is.null(expr_genes) && length(expr_genes)) {
    before_n <- nrow(df)
    df <- df[df$gene_symbol %in% expr_genes, , drop = FALSE]
    message(sprintf("Expression filter (%s): %d -> %d rows",
                    dataset_name, before_n, nrow(df)))
  }

  # Zero filtering using bimodal distribution (if enabled)
  zero_filter_enabled <- isTRUE(cfg$zero_filter$enabled)
  if (zero_filter_enabled) {
    before_zero_n <- nrow(df)
    df <- apply_zero_filter(df, cfg, sample_ids, dataset_name)
    message(sprintf("Zero filter (%s): %d -> %d rows",
                    dataset_name, before_zero_n, nrow(df)))
    
    # Filter extreme RUD values (if enabled)
    max_rud <- if (!is.null(cfg$zero_filter$max_rud)) cfg$zero_filter$max_rud else NULL
    if (!is.null(max_rud) && is.finite(max_rud) && max_rud > 0) {
      before_rud_n <- nrow(df)
      
      # Find all RUD columns for all samples (exclude significance columns)
      # Only match actual RUD value columns, not RUD_significance_* columns
      rud_cols <- grep("^RUD_", colnames(df), value = TRUE)
      rud_cols <- rud_cols[!grepl("significance", rud_cols, ignore.case = TRUE)]
      
      if (length(rud_cols) > 0) {
        # Create mask: keep rows where ALL RUD values are within [-max_rud, max_rud]
        keep_mask <- rep(TRUE, nrow(df))
        for (rud_col in rud_cols) {
          rud_vals <- df[[rud_col]]
          
          # Convert to numeric if needed
          if (!is.numeric(rud_vals)) {
            rud_vals <- as.numeric(rud_vals)
          }
          
          # Keep only if RUD is finite and within bounds
          keep_mask <- keep_mask & is.finite(rud_vals) & (abs(rud_vals) <= max_rud)
        }
        df <- df[keep_mask, , drop = FALSE]
        message(sprintf("RUD filter (|RUD| <= %.1f) (%s): %d -> %d rows",
                        max_rud, dataset_name, before_rud_n, nrow(df)))
      }
    }
  }

  pairs_tables[[dataset_name]] <- df

  # Save filtered tables
  out_csv <- file.path(out_dir, paste0("pairs_filtered_", dataset_name, ".csv"))
  out_rds <- file.path(out_dir, paste0("pairs_filtered_", dataset_name, ".rds"))
  readr::write_csv(df, out_csv)
  saveRDS(df, out_rds)

  # Build metric matrices for downstream PCA/SVD
  metric_matrices[[dataset_name]] <- list(
    PUD  = metric_matrix_from_pairs(df, "PUD", sample_ids),
    RUD  = metric_matrix_from_pairs(df, "RUD", sample_ids),
    DUD  = metric_matrix_from_pairs(df, "DUD", sample_ids),
    prox = metric_matrix_from_pairs(df, "prox", sample_ids),
    dist = metric_matrix_from_pairs(df, "dist", sample_ids)
  )
}

assign("PAIRS_TABLES", pairs_tables, envir = .GlobalEnv)
assign("METRIC_MATRICES", metric_matrices, envir = .GlobalEnv)
assign("EXPR_GENES", expr_genes, envir = .GlobalEnv)

message("Step 01 completed")
