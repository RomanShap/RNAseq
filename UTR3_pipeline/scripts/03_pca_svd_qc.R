# 03_pca_svd_qc.R
#
# Step 3: PCA and SVD QC on PUD/RUD/DUD matrices.
# Runs PCA/SVD with and without the first WT sample (WT_1).

message("Step 03: PCA/SVD QC")

if (!exists("METRIC_MATRICES", envir = .GlobalEnv)) {
  stop("METRIC_MATRICES not found; run step 01 first.")
}

metric_matrices <- get("METRIC_MATRICES", envir = .GlobalEnv)
sample_info <- build_sample_info(cfg)

do_pca <- isTRUE(cfg$pca$enabled)
do_svd <- isTRUE(cfg$svd$enabled)

# Use current metric from shift analysis, or fall back to config
current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  if (!is.null(cfg$shift$usage_metric)) cfg$shift$usage_metric else "RUD"
}
pca_metric <- current_metric
svd_metric <- current_metric

# Identify the first WT sample (WT_1)
# Check for common naming patterns: SHSY5Y_WT_1, WT_1, etc.
wt_samples <- sample_info$sample[sample_info$condition == "WT"]
wt1_sample <- NULL

# Try to find WT_1 by pattern matching (case-insensitive)
for (pattern in c("_WT_1$", "^WT_1$", "_WT1$", "^WT1$", "_wt_1$", "^wt_1$", "_wt1$", "^wt1$")) {
  matches <- grep(pattern, wt_samples, value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) {
    wt1_sample <- matches[1]
    break
  }
}

# Also check if cfg has WT samples defined and use the first one
if (is.null(wt1_sample) && !is.null(cfg$conditions$sets$WT) && length(cfg$conditions$sets$WT) > 0) {
  wt1_from_config <- cfg$conditions$sets$WT[1]
  if (wt1_from_config %in% wt_samples) {
    wt1_sample <- wt1_from_config
  }
}

# If still no match, take the first WT sample alphabetically
if (is.null(wt1_sample) && length(wt_samples) > 0) {
  wt1_sample <- sort(wt_samples)[1]
  message("Note: Using first WT sample (alphabetically) as WT_1: ", wt1_sample)
}

if (!is.null(wt1_sample)) {
  message("Identified WT_1 sample: ", wt1_sample)
}

# Organize outputs by metric
out_dir <- ensure_dir(PROJECT_ROOT, "output", "03_pca_svd", current_metric)

# Function to run PCA/SVD analysis
run_pca_svd_analysis <- function(mat, sample_info_subset, dataset_name, suffix = "") {
  ds_dir <- ensure_dir(out_dir, dataset_name)
  
  if (do_pca) {
    pca_res <- pca_from_counts(
      counts        = mat,
      sample_info   = sample_info_subset,
      log_transform = isTRUE(cfg$pca$log_transform),
      pseudocount   = 0,
      n_top_var     = cfg$pca$n_top_var
    )

    ## Normalize condition names for canonical display (FUS, EWS, TAF, WT)
    pca_res$sample_info$condition <- condition_factor(
      pca_res$sample_info$condition, cfg_shared$conditions
    )
    pca_res$scores$group <- pca_res$sample_info[pca_res$scores$sample, "condition"]

    p <- plot_pca_scores(
      pca_result = pca_res,
      title      = paste0("PCA (", pca_metric, ") - ", dataset_name, suffix),
      group_colors = unlist(cfg_shared$colors),
      label_replicates = TRUE
    )

    pca_png <- file.path(ds_dir, paste0("PCA_", pca_metric, suffix, ".png"))
    pca_pdf <- sub("\\.png$", ".pdf", pca_png)
    # Match DE pipeline PCA plot size (6 x 5, dpi 300)
    ggplot2::ggsave(pca_png, p, width = 6, height = 5, dpi = 300)
    ggplot2::ggsave(pca_pdf, p, width = 6, height = 5)

    ## Variance explained heatmap (same style as DE pipeline)
    dataset_label <- paste0("3'UTR ", pca_metric, " - ", dataset_name, suffix)
    p_var <- plot_pca_variance_heatmap(
      pca_results    = list(pca_res),
      dataset_labels = dataset_label,
      n_pc           = 12,
      digits         = 1,
      title          = paste0("PCA variance explained – ", dataset_name, suffix)
    )
    var_png <- file.path(ds_dir, paste0("PCA_", pca_metric, suffix, "_variance_heatmap.png"))
    var_pdf <- sub("\\.png$", ".pdf", var_png)
    ggplot2::ggsave(var_png, p_var, width = 12, height = 1.8, dpi = 300)
    ggplot2::ggsave(var_pdf, p_var, width = 12, height = 1.8)
  }

  if (do_svd) {
    svd_res <- run_svd(
      counts             = mat,
      sample_info        = sample_info_subset,
      log_transform      = isTRUE(cfg$svd$log_transform),
      quantile_normalise = isTRUE(cfg$svd$quantile_normalise),
      subtract_pc1       = isTRUE(cfg$svd$subtract_pc1)
    )

    ## Normalize condition names for canonical display in SVD scores
    svd_res$sample_scores$Condition <- condition_factor(
      svd_res$sample_scores$Condition, cfg_shared$conditions
    )

    scree <- plot_svd_scree(
      variance_df = svd_res$variance_residual,
      title       = paste0("SVD variance (", svd_metric, ") - ", dataset_name, suffix)
    )
    scree_png <- file.path(ds_dir, paste0("SVD_scree_", svd_metric, suffix, ".png"))
    scree_pdf <- sub("\\.png$", ".pdf", scree_png)
    ggplot2::ggsave(scree_png, scree, width = 10, height = 6, dpi = 150)
    ggplot2::ggsave(scree_pdf, scree, width = 10, height = 6)

    max_comp <- cfg$svd$max_components
    if (is.null(max_comp) || !is.finite(max_comp)) {
      max_comp <- 6
    }
    for (pc in seq_len(max_comp)) {
      p <- plot_svd_component_means(
        svd_result = svd_res,
        component  = pc,
        palette    = unlist(cfg_shared$colors),
        title      = paste0("SVD PC", pc, " means - ", dataset_name, suffix)
      )
      out_png <- file.path(ds_dir, paste0("SVD_PC", pc, "_means_", svd_metric, suffix, ".png"))
      out_pdf <- sub("\\.png$", ".pdf", out_png)
      ggplot2::ggsave(out_png, p, width = 10, height = 6, dpi = 150)
      ggplot2::ggsave(out_pdf, p, width = 10, height = 6)
    }
  }
}

# Run analysis for each dataset
for (dataset_name in names(metric_matrices)) {
  mat <- metric_matrices[[dataset_name]][[pca_metric]]
  
  # Ensure sample_info matches matrix columns
  common_samples <- intersect(colnames(mat), sample_info$sample)
  if (length(common_samples) == 0) {
    warning("No common samples between matrix and sample_info for ", dataset_name)
    next
  }
  
  sample_info_matched <- sample_info[sample_info$sample %in% common_samples, , drop = FALSE]
  mat_matched <- mat[, sample_info_matched$sample, drop = FALSE]
  
  # Analysis 1: With all samples (including WT_1)
  message("Running PCA/SVD with all samples (including WT_1) for ", dataset_name)
  run_pca_svd_analysis(
    mat = mat_matched,
    sample_info_subset = sample_info_matched,
    dataset_name = dataset_name,
    suffix = "_with_WT1"
  )
  
  # Analysis 2: Without WT_1 (if WT_1 exists)
  if (!is.null(wt1_sample) && wt1_sample %in% colnames(mat_matched)) {
    message("Running PCA/SVD without WT_1 for ", dataset_name)
    samples_no_wt1 <- setdiff(colnames(mat_matched), wt1_sample)
    sample_info_no_wt1 <- sample_info_matched[sample_info_matched$sample %in% samples_no_wt1, , drop = FALSE]
    mat_no_wt1 <- mat_matched[, samples_no_wt1, drop = FALSE]
    
    # Update condition factor levels if needed
    sample_info_no_wt1$condition <- factor(sample_info_no_wt1$condition, 
                                           levels = levels(sample_info_matched$condition))
    
    run_pca_svd_analysis(
      mat = mat_no_wt1,
      sample_info_subset = sample_info_no_wt1,
      dataset_name = dataset_name,
      suffix = "_no_WT1"
    )
  } else {
    message("WT_1 sample not found in ", dataset_name, ", skipping 'no_WT1' analysis")
  }
}

# Filter out WT_1 (or other configured outlier samples) after PCA analysis.
# This ensures PCA plots can include all samples, while downstream analysis
# (shift tables, overlaps, GO) can optionally exclude selected outliers.
#
# Config (optional, with sensible defaults if missing):
#   pca:
#     outlier_filter:
#       enabled: true        # turn filtering on/off
#       samples: ["wt1"]     # sample IDs to remove (fallback to wt1_sample)

outlier_cfg <- cfg$pca$outlier_filter
filter_enabled <- isTRUE(outlier_cfg$enabled)

if (filter_enabled &&
    exists("sample_info", envir = .GlobalEnv) && 
    exists("METRIC_MATRICES", envir = .GlobalEnv) &&
    exists("PAIRS_TABLES", envir = .GlobalEnv)) {

  # Determine which samples to drop:
  #  - prefer explicit list in cfg$pca$outlier_filter$samples
  #  - otherwise use the detected WT_1 sample (if any)
  if (!is.null(outlier_cfg$samples) && length(outlier_cfg$samples) > 0) {
    outlier_samples <- as.character(outlier_cfg$samples)
  } else if (!is.null(wt1_sample)) {
    outlier_samples <- wt1_sample
  } else {
    outlier_samples <- character(0)
  }

  if (length(outlier_samples) > 0) {
    sample_info_orig <- get("sample_info", envir = .GlobalEnv)
    metric_matrices_orig <- get("METRIC_MATRICES", envir = .GlobalEnv)
    pairs_tables_orig <- get("PAIRS_TABLES", envir = .GlobalEnv)

    # Check if any configured outlier samples actually exist in the data
    if (any(sample_info_orig$sample %in% outlier_samples)) {
      message(
        "Filtering out outlier samples (configured in cfg$pca$outlier_filter): ",
        paste(outlier_samples, collapse = ", ")
      )

      filtered_data <- filter_outlier_samples(
        sample_info     = sample_info_orig,
        metric_matrices = metric_matrices_orig,
        pairs_tables    = pairs_tables_orig,
        outlier_samples = outlier_samples
      )

      # Update global variables with filtered data so that all downstream
      # steps (shift, overlaps, GO) operate on the filtered sample set.
      assign("sample_info", filtered_data$sample_info, envir = .GlobalEnv)
      assign("METRIC_MATRICES", filtered_data$metric_matrices, envir = .GlobalEnv)
      assign("PAIRS_TABLES", filtered_data$pairs_tables, envir = .GlobalEnv)

      message(
        "Filtered sample_info: ", nrow(filtered_data$sample_info),
        " samples (removed ",
        nrow(sample_info_orig) - nrow(filtered_data$sample_info),
        " outlier(s))"
      )
    } else {
      message(
        "Configured outlier samples not found in data (cfg$pca$outlier_filter$samples): ",
        paste(outlier_samples, collapse = ", "),
        ". Skipping filtering."
      )
    }
  } else {
    message(
      "cfg$pca$outlier_filter$enabled is TRUE but no outlier samples were ",
      "determined from config or WT_1 detection; skipping filtering."
    )
  }
}

message("Step 03 completed")