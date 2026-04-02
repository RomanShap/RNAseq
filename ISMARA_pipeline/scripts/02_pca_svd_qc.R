## 02_pca_svd_qc.R
## PCA and SVD QC on ISMARA activity matrix using shared 99_utils helpers.
## The logic is aligned with the DE/3'UTR PCA/SVD steps so that plots
## look and behave the same.

if (!exists("ACTIVITY_MAT")) stop("'ACTIVITY_MAT' not found – run 01_read_ismara_tables.R first.")
if (!exists("SAMPLE_INFO"))  stop("'SAMPLE_INFO' not found – run 01_read_ismara_tables.R first.")
if (!exists("output_dir"))   stop("'output_dir' not found.")

message("Step 02: PCA/SVD QC on ISMARA activity matrix")

out_dir <- ensure_dir(output_dir, "02_pca_svd_qc")

activity_mat <- ACTIVITY_MAT
sample_info  <- SAMPLE_INFO

## N features x samples matrix is expected by pca_from_counts/run_svd (genes x samples).
## Our activity matrix is samples x motifs -> transpose.

if (nrow(activity_mat) < 2L || ncol(activity_mat) < 2L) {
  stop("Need at least 2 samples and 2 features in ACTIVITY_MAT for PCA/SVD.")
}

counts_for_pca <- t(activity_mat)  # features x samples

## ----------------------------------------------------------------------
## PCA using shared helpers
## NOTE: ISMARA activities can be negative, so we DO NOT log-transform
##       here; we work on the raw activity matrix (like the original
##       SVD scripts) to avoid NaNs in prepare_pca_matrix.
## ----------------------------------------------------------------------

do_pca <- if (!is.null(cfg$pca$enabled)) isTRUE(cfg$pca$enabled) else TRUE
do_svd <- if (!is.null(cfg$svd$enabled)) isTRUE(cfg$svd$enabled) else TRUE

log_transform_pca <- FALSE

n_top_var <- if (!is.null(cfg$pca$n_top_var) &&
                 is.finite(cfg$pca$n_top_var) &&
                 cfg$pca$n_top_var > 0) {
  cfg$pca$n_top_var
} else {
  nrow(counts_for_pca)
}

## Normalize condition names for canonical display (FUS, EWS, TAF, WT)
sample_info$condition <- condition_factor(sample_info$condition, cfg_shared$conditions)

if (do_pca) {
  pca_res <- pca_from_counts(
    counts        = counts_for_pca,
    sample_info   = sample_info,
    log_transform = log_transform_pca,
    pseudocount   = 0,
    n_top_var     = n_top_var
  )

  saveRDS(pca_res, file.path(out_dir, "pca_ismara_activity.rds"))

  p <- plot_pca_scores(
    pca_result       = pca_res,
    title            = "PCA_ISMARA_activity_table",
    group_colors     = unlist(cfg_shared$colors),
    label_replicates = TRUE
  )

  pca_png <- file.path(out_dir, "PCA_ISMARA_activity_table.png")
  pca_pdf <- sub("\\.png$", ".pdf", pca_png)
  # Match DE pipeline PCA plot size (6 x 5, dpi 300)
  ggplot2::ggsave(pca_png, p, width = 6, height = 5, dpi = 300)
  ggplot2::ggsave(pca_pdf, p, width = 6, height = 5)

  ## Variance explained heatmap (same style as DE pipeline)
  p_var <- plot_pca_variance_heatmap(
    pca_results     = list(pca_res),
    dataset_labels  = "ISMARA activity",
    n_pc            = 12,
    digits          = 1,
    title           = "PCA variance explained – ISMARA activity"
  )
  var_png <- file.path(out_dir, "PCA_ISMARA_activity_table_variance_heatmap.png")
  var_pdf <- sub("\\.png$", ".pdf", var_png)
  ggplot2::ggsave(var_png, p_var, width = 12, height = 1.8, dpi = 300)
  ggplot2::ggsave(var_pdf, p_var, width = 12, height = 1.8)
}

## ----------------------------------------------------------------------
## SVD using shared helpers
## NOTE: Same reasoning as for PCA – we keep ISMARA activities on their
##       original scale to avoid NaNs from log2 of negative values.
##       To match the R Markdown analysis, we do RAW SVD without
##       quantile normalization or PC1 subtraction.
## ----------------------------------------------------------------------

log_transform_svd <- FALSE

quant_norm_svd <- if (!is.null(cfg$svd$quantile_normalise)) {
  isTRUE(cfg$svd$quantile_normalise)
} else {
  FALSE  # Changed default to FALSE to match R Markdown
}

subtract_pc1 <- if (!is.null(cfg$svd$subtract_pc1)) {
  isTRUE(cfg$svd$subtract_pc1)
} else {
  FALSE  # Changed default to FALSE to match R Markdown (no PC1 removal)
}

if (do_svd) {
  svd_res <- run_svd(
    counts             = counts_for_pca,
    sample_info        = sample_info,
    log_pseudocount    = 1,
    log_transform      = log_transform_svd,
    quantile_normalise = quant_norm_svd,
    subtract_pc1       = subtract_pc1
  )

  saveRDS(svd_res, file.path(out_dir, "svd_ismara_activity.rds"))

  # Use variance_full if PC1 was not subtracted, otherwise use variance_residual
  variance_df_to_plot <- if (subtract_pc1) {
    svd_res$variance_residual
  } else {
    svd_res$variance_full
  }
  
  scree_title <- if (subtract_pc1) {
    "SVD variance – ISMARA activity (after removing PC1)"
  } else {
    "SVD variance – ISMARA activity (full matrix)"
  }
  
  scree <- plot_svd_scree(
    variance_df = variance_df_to_plot,
    title       = scree_title
  )

  scree_png <- file.path(out_dir, "SVD_scree_ISMARA.png")
  scree_pdf <- sub("\\.png$", ".pdf", scree_png)
  ggplot2::ggsave(scree_png, scree, width = 10, height = 6, dpi = 150)
  ggplot2::ggsave(scree_pdf, scree, width = 10, height = 6)

  max_comp <- cfg$svd$max_components
  if (is.null(max_comp) || !is.finite(max_comp) || max_comp <= 0L) {
    max_comp <- 6
  }

  # Use appropriate SVD result based on whether PC1 was subtracted
  svd_to_use <- if (subtract_pc1) svd_res$svd_residual else svd_res$svd_full
  n_comp <- ncol(svd_to_use$v)
  max_comp <- min(max_comp, n_comp)

  for (pc in seq_len(max_comp)) {
    var_pc <- NA_real_
    if (!is.null(variance_df_to_plot) &&
        is.data.frame(variance_df_to_plot) &&
        "ExplainedVariance" %in% names(variance_df_to_plot) &&
        pc <= nrow(variance_df_to_plot)) {
      var_pc <- variance_df_to_plot$ExplainedVariance[pc]
    }
    p_cmp <- plot_svd_component_means(
      svd_result = svd_res,
      component  = pc,
      palette    = unlist(cfg_shared$colors),
      title      = paste0("SVD PC", pc, " means – ISMARA activity",
                         if (subtract_pc1) " (residual)" else " (full)"),
      variance_explained = var_pc
    )

    out_png <- file.path(out_dir, sprintf("SVD_PC%d_means_ISMARA.png", pc))
    out_pdf <- sub("\\.png$", ".pdf", out_png)
    ggplot2::ggsave(out_png, p_cmp, width = 10, height = 6, dpi = 150)
    ggplot2::ggsave(out_pdf, p_cmp, width = 10, height = 6)
  }
}

message("Step 02 completed: PCA/SVD QC for ISMARA activity written to: ", out_dir)
