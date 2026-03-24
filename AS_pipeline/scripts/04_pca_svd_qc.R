# 04_pca_svd_qc.R
#
# Step 04: PCA / SVD QC on PSI inclusion matrices (VAST-TOOLS).
#
# Goal:
#   - Use the inclusion matrix produced in step 01
#   - Run PCA (PSI used directly; no log transform)
#   - Run SVD using the shared Raphaëlle-style helper `run_svd()` from 99_utils.R
#   - Produce ONLY utils-styled plots (no step-local plotting helpers)
#
# Inputs:
#   - PSI_MATRIX in .GlobalEnv (preferred), OR
#   - output/01_filter/filtered_psi_matrix.rds (fallback)
#   - cfg, PROJECT_ROOT
#
# Outputs (output/04_pca):
#   - PCA_<ETYPE>_PC1_PC2.png
#   - PCA_scree_<ETYPE>.png
#   - SVD_full_scree_<ETYPE>.png
#   - SVD_residual_scree_<ETYPE>.png
#   - SVD_full_<ETYPE>_PC1_PC2.png
#   - SVD_residual_<ETYPE>_PC1_PC2.png
#   - SVD_full_PC<i>_means_<ETYPE>.png
#   - SVD_residual_PC<i>_means_<ETYPE>.png
#   - PCA_variance_explained_heatmap.png
#   - SVD_full_variance_explained_heatmap.png
#   - SVD_residual_variance_explained_heatmap.png
message("Step 04: PCA / SVD QC (using shared utils only)")

## ----------------------------------------------------------------------
## Guard
## ----------------------------------------------------------------------
if (!exists("cfg", inherits = TRUE) || is.null(cfg)) {
  stop("'cfg' not found (configuration list).")
}
if (!exists("PROJECT_ROOT", inherits = TRUE) || is.null(PROJECT_ROOT)) {
  stop("'PROJECT_ROOT' not found. This is usually defined in AS_main.R.")
}
if (!isTRUE(cfg$pca$enabled)) {
  message("PCA/SVD disabled in cfg$pca$enabled; skipping step 04.")
  return(invisible(NULL))
}

## ----------------------------------------------------------------------
## Require shared helpers from 99_utils.R
## ----------------------------------------------------------------------
.required_fns <- c(
  "pca_from_counts",
  "plot_pca_scores",
  "plot_pca_variance_heatmap",
  "run_svd",
  "plot_svd_scree",
  "plot_svd_component_means",
  "ensure_dir"
)
.missing <- .required_fns[!vapply(.required_fns, exists, logical(1), inherits = TRUE)]
if (length(.missing)) {
  stop(
    "Missing required helper functions: ",
    paste(.missing, collapse = ", "),
    ". Ensure shared 99_utils.R is sourced before step 04."
  )
}

## ----------------------------------------------------------------------
## Output directory
## ----------------------------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "04_pca")

## ----------------------------------------------------------------------
## Load PSI inclusion matrix
## ----------------------------------------------------------------------
psi_mat <- NULL
if (exists("PSI_MATRIX", envir = .GlobalEnv)) {
  psi_mat <- get("PSI_MATRIX", envir = .GlobalEnv)
} else {
  psi_rds_path <- file.path(PROJECT_ROOT, "output", "01_filter", "filtered_psi_matrix.rds")
  if (!file.exists(psi_rds_path)) {
    stop("PSI_MATRIX not found in .GlobalEnv and RDS is missing: ", psi_rds_path)
  }
  psi_mat <- readRDS(psi_rds_path)
}

psi_mat <- as.matrix(psi_mat)
storage.mode(psi_mat) <- "double"

if (is.null(rownames(psi_mat)) || any(!nzchar(rownames(psi_mat)))) {
  stop("PSI matrix must have non-empty rownames (event IDs).")
}
if (is.null(colnames(psi_mat)) || any(!nzchar(colnames(psi_mat)))) {
  stop("PSI matrix must have non-empty colnames (sample IDs).")
}

## ----------------------------------------------------------------------
## Build sample_info from cfg$sets (condition + replicate)
## ----------------------------------------------------------------------
if (is.null(cfg$sets) || !is.list(cfg$sets) || !length(cfg$sets)) {
  stop("cfg$sets must be a non-empty list: condition -> vector of sample IDs.")
}

sample_info <- do.call(
  rbind,
  lapply(names(cfg$sets), function(cond) {
    sids <- cfg$sets[[cond]]
    if (is.null(sids) || !length(sids)) return(NULL)
    data.frame(
      sample    = as.character(sids),
      condition = as.character(cond),
      stringsAsFactors = FALSE
    )
  })
)

if (is.null(sample_info) || !nrow(sample_info)) {
  stop("Failed to build sample_info from cfg$sets (no samples found).")
}

# replicate labels:
#  - prefer trailing "_<digits>" or "-<digits>"
#  - otherwise assign within-condition indices
sample_info$replicate <- sub(".*[_-](\\d+)$", "\\1", sample_info$sample)
no_match <- sample_info$replicate == sample_info$sample
if (any(no_match)) {
  sample_info$replicate[no_match] <- ave(
    sample_info$sample[no_match],
    sample_info$condition[no_match],
    FUN = function(x) as.character(seq_along(x))
  )
}
rownames(sample_info) <- sample_info$sample

## Normalise condition labels and enforce global KO order FUS, EWS, TAF (then WT)
if (exists("cfg_shared", envir = .GlobalEnv)) {
  cfg_shared_local <- get("cfg_shared", envir = .GlobalEnv)
  if (!is.null(cfg_shared_local$conditions)) {
    sample_info$condition <- normalize_condition_names(
      sample_info$condition,
      cfg_shared_local$conditions
    )
    sample_info$condition <- condition_factor(
      sample_info$condition,
      cfg_shared_local$conditions,
      include_wt = TRUE
    )
  } else {
    sample_info$condition <- factor(sample_info$condition)
  }
} else {
  sample_info$condition <- factor(sample_info$condition)
}

# Keep only samples present in PSI matrix (and in cfg$sets)
common_samples <- intersect(colnames(psi_mat), rownames(sample_info))
if (!length(common_samples)) {
  stop("No overlap between PSI matrix columns and samples defined in cfg$sets.")
}

# Reorder PSI columns to follow global KO order FUS, EWS, TAF (WT last)
ordered_samples <- unlist(cfg$sets, use.names = FALSE)
if (exists("cfg_shared", envir = .GlobalEnv)) {
  cfg_shared_local <- get("cfg_shared", envir = .GlobalEnv)
  cond_order <- c(cfg_shared_local$conditions$order, "WT")
  set_names  <- names(cfg$sets)
  set_names  <- intersect(cond_order, set_names)
  if (length(set_names)) {
    ordered_samples <- unlist(cfg$sets[set_names], use.names = FALSE)
  }
}
ordered_samples <- ordered_samples[ordered_samples %in% common_samples]

psi_mat <- psi_mat[, ordered_samples, drop = FALSE]
sample_info <- sample_info[ordered_samples, , drop = FALSE]

## ----------------------------------------------------------------------
## Settings
## ----------------------------------------------------------------------
event_types <- c("EX", "INT", "ALTA", "ALTD")

n_top_var <- cfg$pca$n_top_var
if (is.null(n_top_var) || identical(n_top_var, 0) || identical(n_top_var, "NULL")) {
  n_top_var <- NULL
} else {
  n_top_var <- as.integer(n_top_var)
}

svd_enabled <- isTRUE(cfg$pca$svd$enabled)
svd_subtract_pc1 <- isTRUE(cfg$pca$svd$subtract_pc1)

svd_max_components <- cfg$pca$svd$max_components
if (is.null(svd_max_components) || !is.finite(svd_max_components)) svd_max_components <- 6L
svd_max_components <- as.integer(svd_max_components)

svd_components_to_plot <- cfg$pca$svd$components_to_plot
if (is.null(svd_components_to_plot)) {
  svd_components_to_plot <- NULL
} else {
  svd_components_to_plot <- as.integer(unlist(svd_components_to_plot))
}

## ----------------------------------------------------------------------
## Collect variance explained for heatmaps
## ----------------------------------------------------------------------
pca_results_by_type <- list()
svd_full_var_by_type <- list()
svd_res_var_by_type  <- list()

## ----------------------------------------------------------------------
## Loop per event type
## ----------------------------------------------------------------------
for (etype in event_types) {

  message("Processing event type: ", etype)

  # Select VAST events by prefix (legacy-compatible)
  idx <- grepl(paste0("^Hsa", etype), rownames(psi_mat))
  mat <- psi_mat[idx, , drop = FALSE]

  if (nrow(mat) < 2L || ncol(mat) < 2L) {
    warning("Too few events/samples for ", etype, "; skipping.")
    next
  }

  # Remove events with any non-finite values (na.omit-like on rows)
  keep_rows <- rowSums(!is.finite(mat)) == 0L
  if (!all(keep_rows)) mat <- mat[keep_rows, , drop = FALSE]

  if (nrow(mat) < 2L) {
    warning("After non-finite filtering, too few events for ", etype, "; skipping.")
    next
  }

  # Remove zero-variance events (helps both PCA and SVD)
  rv <- apply(mat, 1L, stats::var)
  keep_var <- is.finite(rv) & rv > 0
  if (!all(keep_var)) mat <- mat[keep_var, , drop = FALSE]

  if (nrow(mat) < 2L) {
    warning("After variance filtering, too few events for ", etype, "; skipping.")
    next
  }

  ## -------------------------
  ## PCA (shared helper)
  ##   - PSI used directly, so log_transform=FALSE, pseudocount=0
  ## -------------------------
  pca_res <- tryCatch(
    pca_from_counts(
      counts        = mat,
      sample_info   = sample_info,
      log_transform = FALSE,
      pseudocount   = 0,
      n_top_var     = n_top_var
    ),
    error = function(e) {
      warning("PCA failed for ", etype, ": ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(pca_res)) {
    pca_results_by_type[[etype]] <- pca_res

    p_pca <- plot_pca_scores(
      pca_result       = pca_res,
      title            = sprintf("PCA (PSI, %s)", etype),
      group_colors     = unlist(cfg$colors),
      label_replicates = TRUE,
      label_mode       = "replicate",
      use_repel        = TRUE
    )

    ggplot2::ggsave(
      filename = file.path(step_output, sprintf("PCA_%s_PC1_PC2.png", etype)),
      plot     = p_pca,
      width    = 6,
      height   = 4,
      dpi      = 300
    )

    # PCA scree using the shared SVD scree plotter (consistent style)
    p_pca_scree <- plot_svd_scree(
      variance_df = data.frame(
        Component = seq_along(pca_res$var_expl),
        ExplainedVariance = as.numeric(pca_res$var_expl),
        CumulativeVariance = cumsum(as.numeric(pca_res$var_expl))
      ),
      title = sprintf("PCA scree (PSI, %s)", etype)
    )

    ggplot2::ggsave(
      filename = file.path(step_output, sprintf("PCA_scree_%s.png", etype)),
      plot     = p_pca_scree,
      width    = 6,
      height   = 4,
      dpi      = 300
    )
  }

  ## -------------------------
  ## SVD (shared Raphaëlle-style helper)
  ##   - For PSI data: skip log transform and quantile normalization
  ##     (PSI values are already on 0-1 scale, these transformations
  ##      can remove biological signal)
  ## -------------------------
  if (isTRUE(svd_enabled)) {

    svd_out <- tryCatch(
      run_svd(
        counts            = mat,
        sample_info       = sample_info,
        log_pseudocount   = 1,
        log_transform     = FALSE,
        quantile_normalise = FALSE,
        subtract_pc1      = svd_subtract_pc1
      ),
      error = function(e) {
        warning("SVD failed for ", etype, ": ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(svd_out)) {

      # Variance vectors for heatmaps
      if (is.data.frame(svd_out$variance_full) &&
          all(c("ExplainedVariance") %in% colnames(svd_out$variance_full))) {
        svd_full_var_by_type[[etype]] <- as.numeric(svd_out$variance_full$ExplainedVariance)
      }
      if (is.data.frame(svd_out$variance_residual) &&
          all(c("ExplainedVariance") %in% colnames(svd_out$variance_residual))) {
        svd_res_var_by_type[[etype]] <- as.numeric(svd_out$variance_residual$ExplainedVariance)
      }

      # Scree (full)
      p_svd_full_scree <- plot_svd_scree(
        variance_df = svd_out$variance_full,
        title       = sprintf("SVD scree (FULL, %s)", etype)
      )
      ggplot2::ggsave(
        filename = file.path(step_output, sprintf("SVD_full_scree_%s.png", etype)),
        plot     = p_svd_full_scree,
        width    = 6,
        height   = 4,
        dpi      = 300
      )

      # Scree (residual; equals full if subtract_pc1 = FALSE)
      p_svd_res_scree <- plot_svd_scree(
        variance_df = svd_out$variance_residual,
        title       = sprintf("SVD scree (RESIDUAL, %s)", etype)
      )
      ggplot2::ggsave(
        filename = file.path(step_output, sprintf("SVD_residual_scree_%s.png", etype)),
        plot     = p_svd_res_scree,
        width    = 6,
        height   = 4,
        dpi      = 300
      )

      # Sample scatter (RESIDUAL) using plot_pca_scores for consistent styling
      if (all(c("PC1", "PC2") %in% colnames(svd_out$sample_scores))) {
        svd_res_like <- list(
          scores = data.frame(
            sample = svd_out$sample_scores$Sample,
            PC1    = svd_out$sample_scores$PC1,
            PC2    = svd_out$sample_scores$PC2,
            group  = factor(svd_out$sample_scores$Condition,
                            levels = unique(sample_info$condition)),
            stringsAsFactors = FALSE
          ),
          var_expl    = as.numeric(svd_out$variance_residual$ExplainedVariance),
          sample_info = sample_info
        )

        p_svd_res_scatter <- plot_pca_scores(
          pca_result       = svd_res_like,
          title            = sprintf("SVD sample scores (RESIDUAL, %s)", etype),
          group_colors     = unlist(cfg$colors),
          label_replicates = TRUE,
          label_mode       = "replicate",
          use_repel        = TRUE
        )

        ggplot2::ggsave(
          filename = file.path(step_output, sprintf("SVD_residual_%s_PC1_PC2.png", etype)),
          plot     = p_svd_res_scatter,
          width    = 6,
          height   = 4,
          dpi      = 300
        )
      }

      # Sample scatter (FULL): derived directly from svd_out$svd_full$v
      # (no new math, just reshaping outputs already produced by run_svd())
      if (!is.null(svd_out$svd_full$v) && nrow(svd_out$svd_full$v) >= 2L && ncol(svd_out$svd_full$v) >= 2L) {
        v_full <- svd_out$svd_full$v
        rownames(v_full) <- colnames(svd_out$mat_norm)
        colnames(v_full) <- paste0("PC", seq_len(ncol(v_full)))

        svd_full_like <- list(
          scores = data.frame(
            sample = rownames(v_full),
            PC1    = v_full[, "PC1"],
            PC2    = v_full[, "PC2"],
            group  = factor(sample_info[rownames(v_full), "condition"],
                            levels = unique(sample_info$condition)),
            stringsAsFactors = FALSE
          ),
          var_expl    = as.numeric(svd_out$variance_full$ExplainedVariance),
          sample_info = sample_info
        )

        p_svd_full_scatter <- plot_pca_scores(
          pca_result       = svd_full_like,
          title            = sprintf("SVD sample scores (FULL, %s)", etype),
          group_colors     = unlist(cfg$colors),
          label_replicates = TRUE,
          label_mode       = "replicate",
          use_repel        = TRUE
        )

        ggplot2::ggsave(
          filename = file.path(step_output, sprintf("SVD_full_%s_PC1_PC2.png", etype)),
          plot     = p_svd_full_scatter,
          width    = 6,
          height   = 4,
          dpi      = 300
        )
      }

      # Mean ± SD plots for selected components:
      #   - residual: use svd_out as-is (its sample_scores reflect svd_residual)
      #   - full: create a minimal svd-like list with a full sample_scores table
      max_pc_res <- sum(grepl("^PC\\d+$", colnames(svd_out$sample_scores)))
      comps <- if (is.null(svd_components_to_plot)) {
        seq_len(min(svd_max_components, max_pc_res))
      } else {
        svd_components_to_plot[svd_components_to_plot >= 1L & svd_components_to_plot <= max_pc_res]
      }

      # Residual means
      for (comp in comps) {
        p_comp <- plot_svd_component_means(
          svd_result = svd_out,
          component  = comp,
          palette    = unlist(cfg$colors),
          title      = sprintf("Mean of PC%d by Condition (SVD RESIDUAL, %s)", comp, etype)
        )
        ggplot2::ggsave(
          filename = file.path(step_output, sprintf("SVD_residual_PC%d_means_%s.png", comp, etype)),
          plot     = p_comp,
          width    = 6,
          height   = 5,
          dpi      = 300
        )
      }

      # Full means (only if we can build a compatible table)
      if (!is.null(svd_out$svd_full$v)) {
        v_full <- svd_out$svd_full$v
        rownames(v_full) <- colnames(svd_out$mat_norm)
        colnames(v_full) <- paste0("PC", seq_len(ncol(v_full)))

        sample_scores_full <- data.frame(
          Sample    = rownames(v_full),
          v_full,
          Condition = factor(sample_info[rownames(v_full), "condition"],
                             levels = unique(sample_info$condition)),
          stringsAsFactors = FALSE
        )

        svd_full_obj <- list(sample_scores = sample_scores_full)

        max_pc_full <- sum(grepl("^PC\\d+$", colnames(sample_scores_full)))
        comps_full <- if (is.null(svd_components_to_plot)) {
          seq_len(min(svd_max_components, max_pc_full))
        } else {
          svd_components_to_plot[svd_components_to_plot >= 1L & svd_components_to_plot <= max_pc_full]
        }

        for (comp in comps_full) {
          p_comp <- plot_svd_component_means(
            svd_result = svd_full_obj,
            component  = comp,
            palette    = unlist(cfg$colors),
            title      = sprintf("Mean of PC%d by Condition (SVD FULL, %s)", comp, etype)
          )
          ggplot2::ggsave(
            filename = file.path(step_output, sprintf("SVD_full_PC%d_means_%s.png", comp, etype)),
            plot     = p_comp,
            width    = 6,
            height   = 5,
            dpi      = 300
          )
        }
      }
    }
  }
}

## ----------------------------------------------------------------------
## Variance explained heatmaps (utils)
## ----------------------------------------------------------------------
if (length(pca_results_by_type)) {
  p_hm <- plot_pca_variance_heatmap(
    pca_results    = pca_results_by_type,
    dataset_labels = names(pca_results_by_type),
    n_pc           = 12,
    title          = "PCA variance explained per event type"
  )
  ggplot2::ggsave(
    filename = file.path(step_output, "PCA_variance_explained_heatmap.png"),
    plot     = p_hm,
    width    = 10,
    height   = 4,
    dpi      = 300
  )
}

if (length(svd_full_var_by_type)) {
  p_hm <- plot_pca_variance_heatmap(
    pca_results    = lapply(svd_full_var_by_type, function(v) list(var_expl = v)),
    dataset_labels = names(svd_full_var_by_type),
    n_pc           = 12,
    title          = "SVD (FULL) variance explained per event type"
  )
  ggplot2::ggsave(
    filename = file.path(step_output, "SVD_full_variance_explained_heatmap.png"),
    plot     = p_hm,
    width    = 10,
    height   = 4,
    dpi      = 300
  )
}

if (length(svd_res_var_by_type)) {
  p_hm <- plot_pca_variance_heatmap(
    pca_results    = lapply(svd_res_var_by_type, function(v) list(var_expl = v)),
    dataset_labels = names(svd_res_var_by_type),
    n_pc           = 12,
    title          = "SVD (RESIDUAL) variance explained per event type"
  )
  ggplot2::ggsave(
    filename = file.path(step_output, "SVD_residual_variance_explained_heatmap.png"),
    plot     = p_hm,
    width    = 10,
    height   = 4,
    dpi      = 300
  )
}

message("Step 04 completed")