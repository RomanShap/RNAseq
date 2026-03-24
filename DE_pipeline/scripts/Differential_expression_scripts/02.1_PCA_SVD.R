## scripts/03_pca_filtered_counts.R
## PCA on bimodal-filtered gene-level counts + PC1 vs PC2 plot.

if (!exists("cfg"))        stop("'cfg' not found (configuration list).")
if (!exists("output_dir")) stop("'output_dir' not found.")

out_dir_pca <- ensure_dir(output_dir, "02.1_pca")

## ----------------------------------------------------------------------
## 1) Check whether PCA step is enabled
## ----------------------------------------------------------------------

if (isFALSE(cfg$pca$enabled)) {
  message("PCA on filtered counts is disabled in cfg$pca$enabled.")
} else {

  ## --------------------------------------------------------------------
  ## 2) Load filtered counts matrix
  ## --------------------------------------------------------------------
  
  if (cfg$pca$counts_source == "kallisto_bimodal_filtered") {
    message("PCA will be performed on filtered counts from DESeq2 + bimodal filter.")
    title = "PCA_on_Bimodal-filtered_Kallisto_counts"
    counts_path <- file.path(output_dir, "02_deseq", "filtered_counts_matrix.rds")
    if (!file.exists(counts_path)) {
      stop("Filtered counts file not found: ", counts_path)
    }
    counts <- readRDS(counts_path)
  } else if (cfg$pca$counts_source == "kallisto_raw") {
    message("PCA will be performed on raw Kallisto counts.")
    title = "PCA_on_Raw_Kallisto_counts"
    counts <- as.matrix(COUNT_DATA_GENE)
    
  } else {
    stop("Unsupported cfg$pca$counts_source: ", cfg$pca$counts_source)
  }

  # Keep raw counts BEFORE CPM conversion (SVD uses raw counts, not CPM)
  counts_raw <- counts

  ## Convert raw counts to CPM (for PCA only)
  lib_sizes <- colSums(counts_raw)
  if (any(lib_sizes <= 0)) {
    stop("Some samples have non-positive library sizes; cannot compute CPM.")
  }
  counts <- t(t(counts_raw) / lib_sizes * 1e6)

  ## --------------------------------------------------------------------
  ## 3) Obtain sample information
  ## --------------------------------------------------------------------
  ## Align sample_info to columns of counts
  sample_info <- SAMPLE_INFO  # Use global SAMPLE_INFO
  
  if (!all(colnames(counts) %in% rownames(sample_info))) {
    stop("All count matrix columns must be present in rownames(sample_info).")
  }
  sample_info <- sample_info[colnames(counts), , drop = FALSE]

  ## Normalize condition names and enforce canonical order (FUS, EWS, TAF, WT)
  sample_info$condition <- condition_factor(sample_info$condition, cfg_shared$conditions)

  ## Number of top variable features (if used by pca_from_counts)
  n_top_var <- cfg$pca$n_top_var
  if (is.null(n_top_var) || !is.finite(n_top_var) || n_top_var <= 0) {
    n_top_var <- length(rownames(counts))
  }

  group_colors <- unlist(COLOR_KO)

  # Keep raw counts BEFORE CPM conversion (SVD uses raw counts, not CPM)
  counts_raw <- counts

  ## Convert raw counts to CPM (for PCA only)
  lib_sizes <- colSums(counts_raw)
  if (any(lib_sizes <= 0)) {
    stop("Some samples have non-positive library sizes; cannot compute CPM.")
  }
  counts <- t(t(counts_raw) / lib_sizes * 1e6)

  # Use raw counts for SVD (as intended)
  counts_for_svd <- counts_raw
  counts_for_clust <- counts  # Use CPM for clustering (or counts_raw, depending on preference)

  ## --------------------------------------------------------------------
  ## 4) Run PCA
  ## --------------------------------------------------------------------
  pca_res <- pca_from_counts(
    counts        = counts,
    sample_info   = sample_info,
    log_transform = TRUE,
    pseudocount   = 1,
    n_top_var     = n_top_var
  )

  saveRDS(pca_res, file.path(out_dir_pca, "pca_filtered_counts.rds"))

  ## --------------------------------------------------------------------
  ## 5) Plot PC1 vs PC2
  ## --------------------------------------------------------------------
  # p <- plot_pca_scores(
  #   pca_result = pca_res,
  #   title      = title,
  #   group_colors = group_colors
  # )
  p <- plot_pca_scores(
    pca_result       = pca_res,
    title            = title,
    group_colors     = group_colors,
    label_replicates = TRUE,
    label_mode       = "replicate"          # or "condition_replicate"
  )


  # Save as PDF
  ggplot2::ggsave(
    filename = file.path(out_dir_pca, paste0(title,".pdf")),
    plot     = p,
    width    = 6,
    height   = 5,
    device   = "pdf"
  )
  # Also save as PNG for quick viewing
  ggplot2::ggsave(
    filename = file.path(out_dir_pca, paste0(title,".png")),
    plot     = p,
    width    = 6,
    height   = 5,
    dpi      = 300
  )

    ## --------------------------------------------------------------------
  ## 3) Hierarchical clustering of samples (replicates) from expression
  ## --------------------------------------------------------------------
  
  hc_cfg <- cfg$pca$hclust
  
  if (!is.null(hc_cfg) && isTRUE(hc_cfg$enabled)) {
    message("Sample hierarchical clustering from expression is enabled (cfg$pca$hclust).")
    
    # Use specific n_top_var for clustering if provided;
    # otherwise, reuse the same n_top_var used for PCA.
    n_top_var_hc <- hc_cfg$n_top_var
    if (is.null(n_top_var_hc)) {
      n_top_var_hc <- n_top_var
    }
    
    dist_type     <- if (is.null(hc_cfg$dist_type))     "pearson"   else hc_cfg$dist_type
    dist_method   <- if (is.null(hc_cfg$dist_method))   "euclidean" else hc_cfg$dist_method
    hclust_method <- if (is.null(hc_cfg$hclust_method)) "complete"  else hc_cfg$hclust_method
    
    # Build clustering directly from expression matrix (pre-PCA),
    # using the *aligned* sample_info, not the global SAMPLE_INFO.
    hc <- sample_hclust_from_matrix(
      counts        = counts_for_clust,
      sample_info   = sample_info,
      log_transform = TRUE,
      pseudocount   = 1,
      n_top_var     = n_top_var_hc,
      dist_type     = dist_type,
      dist_method   = dist_method,
      hclust_method = hclust_method
    )
    
    ## ------------------------------------------------------------------
    ## Derive labels (condition + replicate index) in the same order
    ## as hc$order, and pass them explicitly to plot().
    ## ------------------------------------------------------------------
    
    # Sample IDs in the hclust object (these are column names of counts)
    samples <- hc$labels
    
    # Use aligned sample_info (same object as used above)
    cond <- as.character(sample_info[samples, "condition"])
    
    # Extract replicate index from sample name (e.g. "SHSY5Y_WT_1" -> "1")
    rep_lab <- sub(".*_(\\d+)$", "\\1", samples)
    no_match <- rep_lab == samples
    rep_lab[no_match] <- samples  # fall back to full sample name
    
    labs <- paste(cond, rep_lab, sep = "_")
    
    # Reorder labels to match plotting order (hc$order)
    plot_labs <- labs[hc$order]
    
    # Save as PDF
    hc_file_pdf <- file.path(out_dir_pca, "Sample_hclust_from_expression.pdf")
    grDevices::pdf(hc_file_pdf, width = 10, height = 8)
    plot(
      hc,
      labels = plot_labs,
      main   = "Hierarchical clustering of samples\n(log2 expression, Pearson)",
      xlab   = "",
      sub    = ""
    )
    grDevices::dev.off()
    
    # Also save as PNG
    hc_file <- file.path(out_dir_pca, "Sample_hclust_from_expression.png")
    grDevices::png(hc_file, width = 800, height = 600, res = 120)
    plot(
      hc,
      labels = plot_labs,
      main   = "Hierarchical clustering of samples\n(log2 expression, Pearson)",
      xlab   = "",
      sub    = ""
    )
    grDevices::dev.off()
    
    message("Saved sample clustering dendrogram to: ", hc_file_pdf, " and ", hc_file)
  } else {
    message("Sample hierarchical clustering is disabled (cfg$pca$hclust$enabled is FALSE or missing).")
  }




  ## --------------------------------------------------------------------
  ## SVD on the same counts
  ## --------------------------------------------------------------------
  
  svd_cfg <- cfg$pca$svd
  
  if (!is.null(svd_cfg) && isTRUE(svd_cfg$enabled)) {
    message("Running SVD on filtered counts.")
    
    subtract_pc1 <- if (is.null(svd_cfg$subtract_pc1)) {
      TRUE
    } else {
      isTRUE(svd_cfg$subtract_pc1)
    }
    
    # SVD on counts_for_svd using aligned sample_info (consistent with PCA)
    svd_res <- run_svd(
      counts            = counts_for_svd,
      sample_info       = sample_info,  # Use aligned sample_info, not global SAMPLE_INFO
      log_pseudocount   = 1,
      quantile_normalise = TRUE,
      subtract_pc1      = subtract_pc1
    )
    
    # Save full SVD results
    saveRDS(
      svd_res,
      file.path(out_dir_pca, "svd_results.rds")
    )
    message("Saved SVD results to 03_pca/svd_results.rds")
    
    # Scree plot (after removing component 1)
    svd_scree <- plot_svd_scree(
      svd_res$variance_residual,
      title = "SVD (after removing component 1)"
    )
    
    # Save as PDF
    ggplot2::ggsave(
      filename = file.path(out_dir_pca, "SVD_scree.pdf"),
      plot     = svd_scree,
      width    = 6,
      height   = 4,
      device   = "pdf"
    )
    # Also save as PNG
    ggplot2::ggsave(
      filename = file.path(out_dir_pca, "SVD_scree.png"),
      plot     = svd_scree,
      width    = 6,
      height   = 4,
      dpi      = 300
    )
    
    # --------------------------------------------------------------------
    # 6) Variance explained heatmap (tile + % text)
    # --------------------------------------------------------------------

    dataset_label <- if (cfg$pca$counts_source == "kallisto_bimodal_filtered") {
      "Kallisto (bimodal-filtered genes)"
    } else if (cfg$pca$counts_source == "kallisto_raw") {
      "Kallisto (raw genes)"
    } else {
      cfg$pca$counts_source
    }

    p_var <- plot_pca_variance_heatmap(
      pca_results     = list(pca_res),
      dataset_labels  = dataset_label,
      n_pc            = 12,
      digits          = 1,
      title           = "PCA variance explained per dataset"
    )

    # Save as PDF
    ggplot2::ggsave(
      filename = file.path(out_dir_pca, paste0(title, "_variance_heatmap.pdf")),
      plot     = p_var,
      width    = 12,
      height   = 1.8,
      device   = "pdf"
    )
    # Also save as PNG
    ggplot2::ggsave(
      filename = file.path(out_dir_pca, paste0(title, "_variance_heatmap.png")),
      plot     = p_var,
      width    = 12,
      height   = 1.8,
      dpi      = 300
    )



    # Mean ± SD of component scores by condition
    max_comp <- svd_cfg$max_components
    if (is.null(max_comp) || !is.finite(max_comp) || max_comp <= 0L) {
      max_comp <- length(svd_res$svd_residual$d)
    }
    
    # Number of available components from residual SVD
    n_comp <- ncol(svd_res$svd_residual$v)
    max_comp <- min(max_comp, n_comp)
    
    for (j in seq_len(max_comp)) {
      p_cmp <- plot_svd_component_means(
        svd_result = svd_res,
        component  = j,
        palette    = group_colors
      )
      
      # Save as PDF
      ggplot2::ggsave(
        filename = file.path(
          out_dir_pca,
          sprintf("SVD_PC%02d_mean_by_condition.pdf", j)
        ),
        plot     = p_cmp,
        width    = 5,
        height   = 4,
        device   = "pdf"
      )
      # Also save as PNG
      ggplot2::ggsave(
        filename = file.path(
          out_dir_pca,
          sprintf("SVD_PC%02d_mean_by_condition.png", j)
        ),
        plot     = p_cmp,
        width    = 5,
        height   = 4,
        dpi      = 300
      )
    }
  } else {
    message("SVD step is disabled (cfg$pca$svd$enabled is FALSE or missing).")
  }

}